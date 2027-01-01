"""Shared helpers for analysis/aged-muscle-coa: parse the ST003188 mwTab and fit age models.

Inputs are read from DATA/aged-muscle-coa/ (see fetch_data.sh); outputs go to analysis/aged-muscle-coa/results/.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "aged-muscle-coa"
DL = DATA / SLUG
RES = HERE / "results"
MWTAB = DL / "ST003188.mwtab.txt"

PANTO, COA = "Pantothenic acid", "Coenzyme A"
ADULT_MIN_AGE = 3          # months; 1-month-old mice are still growing and are left out of every age model
ORGAN_ORDER = ["Muscle (Quad)", "Pancreas", "Thymus", "Tongue", "Kidney", "Spleen", "Brain", "Liver", "Bladder",
               "Heart", "Lung", "Plasma"]
ORGAN_LABEL = {"Muscle (Quad)": "Muscle", "Pancreas": "Pancreas", "Thymus": "Thymus", "Tongue": "Tongue",
               "Kidney": "Kidney", "Spleen": "Spleen", "Brain": "Brain", "Liver": "Liver", "Bladder": "Bladder",
               "Heart": "Heart", "Lung": "Lung", "Plasma": "Plasma"}


def parse_mwtab(path=MWTAB):
    """Parse the single-analysis ST003188 mwTab text.

    Returns (meta, L):
      meta  DataFrame indexed by sample id: subject, source, organ, sex, age (float, NaN for pools and blanks),
            batch, idx (the number in the sample id, e.g. B18 -> 18; the order of mice within an organ's batch)
      L     DataFrame of log2 intensities, metabolites x samples; values <= 0 or "NA" are NaN
    """
    lines = open(path, encoding="utf-8").read().split("\n")
    rows = []
    for ln in lines:
        if not ln.startswith("SUBJECT_SAMPLE_FACTORS"):
            continue
        p = ln.split("\t")
        d = {"sample": p[2].strip(), "subject": p[1].strip()}
        for kv in p[3].split("|"):
            k, _, v = kv.partition(":")
            d[k.strip()] = v.strip()
        m = re.search(r"Batch=(\d+)", p[4] if len(p) > 4 else "")
        d["batch"] = int(m.group(1)) if m else -1
        rows.append(d)
    meta = pd.DataFrame(rows).set_index("sample")
    if meta.index.duplicated().any():
        raise ValueError("duplicated sample ids in SUBJECT_SAMPLE_FACTORS")
    meta = meta.rename(columns={"Sample source": "source", "Organ": "organ", "Sex": "sex"})
    meta["age"] = pd.to_numeric(meta["Age (months)"], errors="coerce")
    meta = meta[["subject", "source", "organ", "sex", "age", "batch"]]

    i0, i1 = lines.index("MS_METABOLITE_DATA_START"), lines.index("MS_METABOLITE_DATA_END")
    cols = [c.strip() for c in lines[i0 + 1].split("\t")[1:]]
    data = {}
    for ln in lines[i0 + 2:i1]:
        p = ln.split("\t")
        if p[0] in ("Factors", "") or not ln.strip():
            continue
        if p[0] in data:
            raise ValueError(f"duplicated metabolite {p[0]}")
        data[p[0]] = p[1:1 + len(cols)]
    X = pd.DataFrame(data, index=cols).T.replace({"NA": np.nan, "": np.nan}).apply(pd.to_numeric, errors="coerce")
    L = np.log2(X.where(X > 0))
    meta = meta.loc[L.columns]
    meta = meta[meta["source"].isin(ORGAN_ORDER)].copy()      # drop pooled QC samples and solvent blanks
    if len(meta) == 0:
        raise ValueError("no animal samples parsed")
    meta["idx"] = [int(re.sub(r"\D", "", s)) for s in meta.index]
    meta["cell"] = meta["sex"].astype(str) + "_" + meta["age"].astype(int).astype(str)
    return meta, L[meta.index]


def median_normalized(L):
    """Subtract each sample's median log2 intensity over all detected metabolites."""
    return L - L.median(axis=0)


def age_fit(y, m):
    """OLS y ~ age (months) + sex on the samples in m (Series y indexed like m). Returns dict slope, t, p, n."""
    d = m.assign(y=y.reindex(m.index)).dropna(subset=["y"]).reset_index(drop=True)
    if len(d) < 10:
        return {"slope": np.nan, "t": np.nan, "p": np.nan, "n": len(d)}
    f = smf.ols("y ~ age + C(sex)", d).fit()
    return {"slope": float(f.params["age"]), "t": float(f.tvalues["age"]), "p": float(f.pvalues["age"]), "n": len(d)}


def drift_fit(y, m):
    """Within-batch order check: OLS y ~ C(sex x age cell) + idx on all mice of one organ (Series y).

    Mice of one sex and age sit next to each other in each organ's run (sample numbers idx), so a slope on idx
    within cells measures a trend with position in the run that age and sex cannot explain."""
    d = m.assign(y=y.reindex(m.index)).dropna(subset=["y"]).reset_index(drop=True)
    f = smf.ols("y ~ C(cell) + idx", d).fit()
    return {"slope": float(f.params["idx"]), "t": float(f.tvalues["idx"]), "p": float(f.pvalues["idx"]), "n": len(d)}


def drift_adjusted_age_fit(y, m_all):
    """Age slope of y in the adult mice of one organ after removing the within-cell trend with sample number.

    The point estimate is the adult OLS slope of y ~ age + sex refitted on y minus the within-cell idx slope times idx
    (the idx slope from y ~ C(cell) + idx on all mice of the organ). Both stages are linear in y, so the estimate is
    h'y for one weight vector h over all mice, and its standard error is sqrt(s2 * h'h), with s2 and the degrees of
    freedom from the all-mice model y ~ 0 + C(cell) + idx. This carries the uncertainty of the estimated trend into
    the test; in a balanced design it equals the linear age contrast of the adult cell intercepts of that model."""
    d = m_all.assign(y=y.reindex(m_all.index)).dropna(subset=["y"]).reset_index(drop=True)
    f = smf.ols("y ~ 0 + C(cell) + idx", d).fit()
    g = np.linalg.pinv(f.model.exog)[f.model.exog_names.index("idx")]      # idx slope = g'y
    ad = (d.age >= ADULT_MIN_AGE).to_numpy()
    Xa = np.column_stack([np.ones(ad.sum()), d.age[ad], (d.sex[ad] == "Male").astype(float)])
    a = np.linalg.pinv(Xa)[1]                                                # adult age slope = a'y_adult
    h = np.zeros(len(d))
    h[ad] = a
    h -= float(a @ d.idx[ad].to_numpy()) * g
    yv = d.y.to_numpy()
    slope = float(h @ yv)
    se = float(np.sqrt(f.scale * (h @ h)))
    tval = slope / se
    return {"slope": slope, "t": tval, "p": float(2 * stats.t.sf(abs(tval), f.df_resid)), "df": float(f.df_resid),
            "n": len(d)}
