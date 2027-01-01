"""Shared helpers for analysis/catheter-arm-fatty-acids: mwTab parsing and group contrasts.

Inputs are read from DATA/catheter-arm-fatty-acids/ (see fetch_data.sh); outputs go to analysis/<slug>/results/.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "catheter-arm-fatty-acids"
DL = DATA / SLUG
RES = HERE / "results"
MWTAB = DL / "ST000763.mwtab.txt"
SUPP_XLSX = DL / "coursen2024_supp.xlsx"
SUPP_DOCX = DL / "coursen2024_supp.docx"

# Group labels exactly as written in the deposit's sample factors
HEALTHY, LOWRISK, NORMAL, BORDER, PAH = "Healthy", "LowRisk", "Normal Pressures", "Borderline Pressures", "PAH"
GROUP_ORDER = [HEALTHY, LOWRISK, NORMAL, BORDER, PAH]
CATH_NO_PAH = (NORMAL, BORDER)
FFA_MAIN = "AN001203::FFA(20:1)"


def parse_mwtab(path=MWTAB):
    """Parse a multi-analysis mwTab text file.

    Returns (meta, L, header):
      meta   DataFrame indexed by sample id with subject, group, exercise, sex, type (factor strings as deposited)
      L      DataFrame of log2 intensities, features x samples; feature index "<analysis id>::<name>"; values <= 0 or
             missing are NaN; a repeated name inside one analysis gets a "#dup<k>" suffix
      header dict analysis id -> {"ion_mode", "instrument", "protocol"} and "study_summary" -> text
    """
    meta, blocks, header = {}, {}, {}
    cur, in_data, cols, rows = None, False, None, None
    summary = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("#METABOLOMICS WORKBENCH"):
                cur = re.search(r"ANALYSIS_ID:(\S+)", line).group(1)
                header[cur] = {}
                continue
            if cur is None:
                continue
            if line.startswith("ST:STUDY_SUMMARY") and cur == "AN001201":
                summary.append(line.split("\t", 1)[1].strip())
            for key, tag in (("MS:ION_MODE", "ion_mode"), ("MS:INSTRUMENT_NAME", "instrument"),
                             ("AN:ANALYSIS_PROTOCOL_FILE", "protocol")):
                if line.startswith(key):
                    header[cur][tag] = line.split("\t", 1)[1].strip()
            if line.startswith("SUBJECT_SAMPLE_FACTORS"):
                p = line.split("\t")
                d = {"subject": p[1].strip()}
                for seg in p[3].split("|"):
                    k, _, v = seg.partition(":")
                    d[k.strip().lower()] = v.strip()
                if p[2].strip() in meta and meta[p[2].strip()] != d:
                    raise ValueError(f"sample factors differ between analyses for {p[2]}")
                meta[p[2].strip()] = d
                continue
            if line == "MS_METABOLITE_DATA_START":
                in_data, cols, rows = True, None, {}
                continue
            if line == "MS_METABOLITE_DATA_END":
                df = pd.DataFrame.from_dict(rows, orient="index", columns=cols)
                blocks[cur] = df.apply(pd.to_numeric, errors="coerce")
                in_data = False
                continue
            if in_data:
                p = line.split("\t")
                if p[0] == "Samples":
                    cols = [c.strip() for c in p[1:]]
                    continue
                if p[0] == "Factors":
                    continue
                vals = (p[1:1 + len(cols)] + [""] * len(cols))[:len(cols)]
                name, k = p[0].strip(), 2
                key = name
                while key in rows:
                    key = f"{name}#dup{k}"
                    k += 1
                rows[key] = vals
    meta = pd.DataFrame(meta).T
    meta.index.name = "sample"
    frames = []
    for a in sorted(blocks):
        df = blocks[a].copy()
        if list(df.columns) != list(blocks[sorted(blocks)[0]].columns):
            raise ValueError(f"sample columns differ in {a}")
        df.index = [f"{a}::{i}" for i in df.index]
        frames.append(df)
    X = pd.concat(frames)
    L = np.log2(X.where(X > 0))
    meta = meta.loc[L.columns]
    header["study_summary"] = " ".join(summary)
    return meta, L, header


def contrast(y, case, ctrl):
    """Compare two groups of log2 values (pd.Series indexed by sample; boolean masks).

    Returns a dict with group sizes, means, the log2 difference, the ratio of geometric means (fold change) with a
    t-based 95% CI, the standardised difference (difference / SD of all compared samples)
    with the same t-based CI rescaled to SD units, and the two-sample t-test p-value (equal variances).
    """
    a = y[case].dropna().values
    b = y[ctrl].dropna().values
    n1, n2 = len(a), len(b)
    diff = a.mean() - b.mean()
    dof = n1 + n2 - 2
    sp = np.sqrt(((n1 - 1) * a.var(ddof=1) + (n2 - 1) * b.var(ddof=1)) / dof)
    se = sp * np.sqrt(1 / n1 + 1 / n2)
    tcrit = stats.t.ppf(0.975, dof)
    st = np.std(np.r_[a, b], ddof=1)
    p = stats.ttest_ind(a, b).pvalue
    return {
        "n_case": n1, "n_ctrl": n2, "mean_case": a.mean(), "mean_ctrl": b.mean(), "log2_diff": diff,
        "fc": 2 ** diff, "fc_lo": 2 ** (diff - tcrit * se), "fc_hi": 2 ** (diff + tcrit * se),
        "smd": diff / st, "smd_lo": (diff - tcrit * se) / st, "smd_hi": (diff + tcrit * se) / st,
        "d_pooled": diff / sp, "p": float(p),
    }


def power_two_sample(n1, n2, d, alpha=0.05):
    """Power of a two-sided two-sample t-test to detect a standardised difference d (pooled SD units)."""
    dof = n1 + n2 - 2
    ncp = d / np.sqrt(1 / n1 + 1 / n2)
    tc = stats.t.ppf(1 - alpha / 2, dof)
    return float(1 - stats.nct.cdf(tc, dof, ncp) + stats.nct.cdf(-tc, dof, ncp))


def ols_group(y, g, covars):
    """OLS of y / SD(y) on an intercept, a 0/1 group indicator g and covariate columns (DataFrame, same index).

    Returns (beta for g in SD units of y, its standard error, two-sided p)."""
    df = pd.DataFrame({"y": y, "g": g}).join(covars).dropna()
    X = np.column_stack([np.ones(len(df)), df["g"].values] + [df[c].values for c in covars.columns])
    yv = df["y"].values / df["y"].std(ddof=1)
    beta, *_ = np.linalg.lstsq(X, yv, rcond=None)
    resid = yv - X @ beta
    n, k = X.shape
    se = np.sqrt(resid @ resid / (n - k) * np.linalg.pinv(X.T @ X)[1, 1])
    p = 2 * stats.t.sf(abs(beta[1] / se), n - k)
    return float(beta[1]), float(se), float(p)


def sample_scale_covariates(L, samples, case, ctrl, min_present=0.6):
    """Per-sample median and IQR of log2 values over features present in >= 60% of both groups (sample-scaling
    normalisation covariates)."""
    sub = L[samples]
    ok = (sub[case].notna().mean(axis=1) >= min_present) & (sub[ctrl].notna().mean(axis=1) >= min_present)
    sub = sub[ok]
    return pd.DataFrame({"s_med": sub.median(axis=0), "s_iqr": sub.quantile(0.75) - sub.quantile(0.25)})
