"""Age associations of ASCL1 in bulk cortex cohorts and within single-nucleus cell classes.

Reads DATA/ascl1-aging-cortex/extract/ (01_extract.py) and writes results/:
  bulk_models.tsv        partial correlation of ASCL1 (and SST, GFAP) with age in each bulk cohort and model
  probe_models.tsv       the two BrainCloud ASCL1 probes separately
  marker_corr.tsv        correlation of bulk ASCL1 with the seven marker panels (adult donors of GSE71620)
  braincloud_points.tsv  age and ASCL1 of every BrainCloud sample (for the lifespan panel)
  jeffries_models.tsv    ASCL1 with age within seven nuclear cell classes (17 donors aged 15 or more)
  jeffries_levels.tsv    median ASCL1 level (counts per 10,000) per class
  frohlich_rows.tsv      published age associations (Frohlich et al. 2024, Tables S6, S9, and S10)
  psychad_rows.tsv       published within-subclass age associations (PsychAD Supplementary Data 4)
  merfish_row.tsv        published MERFISH log2 elderly / adult ratios (Jeffries et al. 2025, Table S11)
Partial correlations come from the t statistic of age in an ordinary least-squares model with the listed
covariates (r = t / sqrt(t^2 + df)); 95% intervals use Fisher's z with standard error 1 / sqrt(n - 3 - k).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
E = DATA / "ascl1-aging-cortex" / "extract"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

MARKERS = dict(ex="SLC17A7 SATB2 CAMK2A", inh="GAD1 GAD2 SLC32A1", astro="SLC1A3 AQP4 ALDH1L1",
               oligo="MOBP MOG PLP1", opc="PDGFRA VCAN CSPG4", micro="C1QA AIF1 TYROBP", vascular="FLT1 VWF EMCN")
GENES = ["ASCL1", "SST", "GFAP"]
rows = []
ages = []


def partial_r(y, a, Z):
    """Partial correlation of y with a given covariates Z (intercept added). Returns a dict."""
    y = np.asarray(y, float)
    a = np.asarray(a, float)
    Zm = np.column_stack([np.ones(len(a))] + ([np.asarray(Z, float)] if Z is not None and np.size(Z) else []))
    ok = np.isfinite(y) & np.isfinite(a) & np.isfinite(Zm).all(1)
    y, a, Zm = y[ok], a[ok], Zm[ok]
    Q, _ = np.linalg.qr(Zm)
    k = np.linalg.matrix_rank(Zm)
    ry = y - Q @ (Q.T @ y)
    ra = a - Q @ (Q.T @ a)
    slope = ra @ ry / (ra @ ra)
    r = ra @ ry / np.sqrt((ra @ ra) * (ry @ ry))
    df = len(y) - k - 1
    t = r * np.sqrt(df / max(1 - r * r, 1e-14))
    se = 1 / np.sqrt(len(y) - 3 - (k - 1))
    z = np.arctanh(r)
    return dict(n=len(y), k=k - 1, slope=slope, r=r, t=t, df=df, p=2 * stats.t.sf(abs(t), df),
                p_one_sided_pos=stats.t.sf(t, df), ci_lo=np.tanh(z - 1.96 * se), ci_hi=np.tanh(z + 1.96 * se))


def rec(dataset, period, model, gene, res, out=rows):
    out.append(dict(dataset=dataset, period=period, model=model, gene=gene, **res))


def panels(d):
    """Mean z-score of each three-gene marker panel within the samples given (two genes where a platform lacks one)."""
    out = {}
    for k, gs in MARKERS.items():
        g = [x for x in gs.split() if x in d.columns]
        if len(g) < 2:
            raise ValueError(f"marker panel {k} has only {g}")
        v = d[g].astype(float)
        out[k] = ((v - v.mean()) / v.std()).mean(axis=1)
    return pd.DataFrame(out, index=d.index)


def run_bulk(ds, y, age, period, base, qual=None, genes=GENES):
    """Fit base, quality, markers, and quality+markers models for each gene present."""
    P = panels(y)
    specs = [("base", base)]
    if qual is not None:
        specs.append(("quality", pd.concat([base, qual], axis=1)))
    specs.append(("markers", pd.concat([base, P], axis=1)))
    if qual is not None:
        specs.append(("quality+markers", pd.concat([base, qual, P], axis=1)))
    for model, Z in specs:
        for g in genes:
            if g in y.columns:
                rec(ds, period, model, g, partial_r(y[g].values, age, Z.values))


def braincloud():
    d = pd.read_csv(E / "braincloud.tsv", sep="\t", index_col=0)
    d["age"] = pd.to_numeric(d["age"])
    d["male"] = (d["sex"] == "M").astype(float)
    d["rin"] = pd.to_numeric(d["rna integrity number (rin)"], errors="coerce")
    d["pmi"] = pd.to_numeric(d["postmortem interval (pmi)"], errors="coerce")
    gcols = [c for c in d.columns if c in set(GENES) | {g for v in MARKERS.values() for g in v.split()}]
    for period, sub in [("development", d[(d.age >= 0.2) & (d.age <= 25)]), ("adult", d[d.age >= 25])]:
        a = np.log2(sub.age.values) if period == "development" else sub.age.values / 10
        q = pd.concat([sub[["rin", "pmi"]], pd.get_dummies(sub["array batch"].astype(str), drop_first=True, dtype=float)], axis=1)
        run_bulk("BrainCloud", sub[gcols], a, period, sub[["male"]], q)
    ages.append(dict(dataset="BrainCloud postnatal", n=int((d.age >= 0.2).sum()), age_min=float(d.age[d.age >= 0.2].min()),
                     age_max=float(d.age.max()), n_under_25=int(((d.age >= 0.2) & (d.age < 25)).sum())))
    pts = d[["age", "ASCL1"]].sort_values(["age", "ASCL1"])
    pts.to_csv(RES / "braincloud_points.tsv", sep="\t", index=False, float_format="%.6g")
    p = pd.read_csv(E / "braincloud_probes.tsv", sep="\t", index_col=0)
    p["male"] = (p["sex"] == "M").astype(float)
    prow = []
    for c in [c for c in p.columns if c.startswith("ASCL1|")]:
        for period, sub in [("development", p[(p.age >= 0.2) & (p.age <= 25)]), ("adult", p[p.age >= 25])]:
            a = np.log2(sub.age.values) if period == "development" else sub.age.values / 10
            rec("BrainCloud probe", period, "base", c.split("|")[1], partial_r(sub[c].values, a, sub[["male"]].values), prow)
    pd.DataFrame(prow).to_csv(RES / "probe_models.tsv", sep="\t", index=False, float_format="%.6g")


def gtex():
    d = pd.read_csv(E / "gtex_brain.tsv", sep="\t", index_col=0)
    for tissue, nm in [("Brain - Cortex", "GTEx cortex"), ("Brain - Frontal Cortex (BA9)", "GTEx BA9")]:
        sub = d[d.SMTSD == tissue].copy()
        gcols = [c for c in sub.columns if c in set(GENES) | {g for v in MARKERS.values() for g in v.split()}]
        y = np.log2(sub[gcols] + 0.5)
        age = (sub.AGE.str[:2].astype(float) + 4.5) / 10
        base = pd.concat([(sub.SEX == 1).astype(float).rename("male"), sub[["SMRIN", "SMTSISCH"]],
                          pd.get_dummies(sub.DTHHRDY, prefix="hardy", drop_first=True, dtype=float)], axis=1)
        run_bulk(nm, y, age.values, "adult", base)


def geo():
    d = pd.read_csv(E / "gse11882.tsv", sep="\t", index_col=0)
    d = d[d["brain region"] == "superior frontal gyrus"]
    gcols = [c for c in d.columns if c in set(GENES) | {g for v in MARKERS.values() for g in v.split()}]
    y = np.log2(d[gcols].astype(float).clip(lower=0.001))
    run_bulk("GSE11882", y, d["age (yrs)"].astype(float).values / 10, "adult",
             (d.gender.str.lower() == "male").astype(float).to_frame("male"))
    d = pd.read_csv(E / "gse53890.tsv", sep="\t", index_col=0)
    gcols = [c for c in d.columns if c in set(GENES) | {g for v in MARKERS.values() for g in v.split()}]
    run_bulk("GSE53890", d[gcols].astype(float), d["age"].str.split().str[0].astype(float).values / 10, "adult",
             (d["sex"].str.lower() == "male").astype(float).to_frame("male"))


def gse71620():
    """Donor average of BA11 and BA47 (one region where only one was profiled), adults aged 25 or more."""
    d = pd.read_csv(E / "gse71620.tsv", sep="\t", index_col=0)
    d["region"] = d.title.str.extract(r"(BA\d+)")[0]
    d["num"] = d.title.str.extract(r"#(\d+)")[0].astype(int)
    for c in ["age", "pmi", "ph", "rin"]:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d["male"] = (d["sex"] == "M").astype(float)
    gcols = [c for c in d.columns if c in set(GENES) | {g for v in MARKERS.values() for g in v.split()}]
    w = {r: d[d.region == r].set_index("num") for r in ["BA11", "BA47"]}
    recs = []
    for k in sorted(set(w["BA11"].index) | set(w["BA47"].index)):
        parts = [w[r].loc[k] for r in w if k in w[r].index]
        if len(parts) == 2 and not all(parts[0][c] == parts[1][c] for c in ["age", "sex", "pmi"]):
            parts = [parts[0]]
        g = np.mean([p[gcols].astype(float).values for p in parts], axis=0)
        recs.append(pd.Series(list(g) + [parts[0]["age"], parts[0]["male"], parts[0]["rin"], parts[0]["pmi"], parts[0]["ph"]],
                              index=gcols + ["age", "male", "rin", "pmi", "ph"], name=k))
    D = pd.DataFrame(recs)
    sub = D[D.age >= 25]
    y = sub[gcols].astype(float)
    a = (sub.age / 10).values
    P = panels(y)
    for model, Z in [("base", sub[["male"]]), ("quality", sub[["male", "rin", "pmi", "ph"]].astype(float)),
                     ("markers", pd.concat([sub[["male"]], P], axis=1))]:
        for g in GENES:
            rec("GSE71620", "adult", model, g, partial_r(y[g].values, a, Z.values))
    mc = [dict(dataset="GSE71620", panel=k, n=len(sub), r=float(np.corrcoef(y["ASCL1"], P[k])[0, 1])) for k in MARKERS]
    pd.DataFrame(mc).to_csv(RES / "marker_corr.tsv", sep="\t", index=False, float_format="%.6g")


def ukbec():
    u = pd.read_csv(E / "ukbec.tsv", sep="\t", index_col=0)
    u["age"] = pd.to_numeric(u["age at death (in years)"], errors="coerce")
    u["male"] = (u["sex"].str.lower() == "male").astype(float)
    u["pmi"] = pd.to_numeric(u["post-mortem interval (in hours)"], errors="coerce")
    u["rin"] = pd.to_numeric(u["rin"], errors="coerce")
    gcols = [c for c in u.columns if c in set(GENES) | {g for v in MARKERS.values() for g in v.split()}]
    for reg, tag in [("frontal cortex", "UKBEC frontal"), ("temporal cortex", "UKBEC temporal"), ("occipital cortex", "UKBEC occipital")]:
        s = u[u["brain region"].str.lower().str.contains(reg)]
        ages.append(dict(dataset=tag, n=len(s), age_min=float(s.age.min()), age_max=float(s.age.max()),
                         n_under_25=int((s.age < 25).sum())))
        y = s[gcols].astype(float)
        a = (s.age / 10).values
        P = panels(y)
        base = s[["male"]]
        rp = s[["male", "rin", "pmi"]]
        bank = pd.get_dummies(s["brain bank"], prefix="bank", drop_first=True, dtype=float)
        for model, Z in [("base", base), ("sex+RIN+PMI", rp), ("quality", pd.concat([rp, bank], axis=1)),
                         ("quality+markers", pd.concat([rp, bank, P], axis=1))]:
            for g in GENES:
                rec(tag, "adult", model, g, partial_r(y[g].values, a, Z.values))


def brainspan():
    d = pd.read_csv(E / "brainspan.tsv", sep="\t", index_col=0)
    neo = "A1C DFC IPC ITC M1C MFC OFC S1C STC V1C VFC".split()

    def agey(s):
        v, u = s.split()
        return float(v) * {"pcw": -1, "mos": 1 / 12, "yrs": 1}[u]
    d["agey"] = d.age.map(agey)
    sub = d[(d.agey > 0) & d.structure_acronym.isin(neo)]
    gcols = [c for c in sub.columns if c in set(GENES) | {g for v in MARKERS.values() for g in v.split()}]
    y = np.log2(sub[gcols] + 0.5).groupby(sub.donor_id).mean()
    m = sub.groupby("donor_id")[["agey", "gender"]].first().loc[y.index]
    for g in GENES:
        rec("BrainSpan", "development", "base", g,
            partial_r(y[g].values, np.log2(m.agey.values), (m.gender == "M").astype(float).values[:, None]))


def jeffries():
    info = pd.read_csv(E / "jeffries_info.tsv", sep="\t", dtype={"donor": str}).set_index("donor")
    info["age"] = info["Age (yrs)"].astype(float)
    info["male"] = (info.Sex == "male").astype(float)
    info["rin"] = pd.to_numeric(info.RIN, errors="coerce")
    keep = sorted(info.index[info.age >= 15], key=lambda s: int(s))
    m = info.loc[keep]
    base = m[["male"]].values
    qual = m[["male", "rin", "PMI (Hrs)", "Years in Storage"]].astype(float).values
    a = (m.age / 10).values
    out, lev = [], []
    for c in ["ext", "inb", "ast", "opc", "oli", "micro", "endo"]:
        x = pd.read_csv(E / f"jeff_{c}.tsv", sep="\t", index_col=0)
        x.columns = x.columns.astype(str)
        tot = x.loc["__column_total", keep]
        if not np.allclose(tot.values, 10000, rtol=1e-6):
            raise ValueError(f"{c}: pseudobulk columns do not sum to 10,000")
        v = x.loc["ASCL1", keep].astype(float)
        L = np.log2(v + 0.01)
        rb = partial_r(L.values, a, base)
        rq = partial_r(L.values, a, qual)
        loo = [partial_r(np.delete(L.values, i), np.delete(a, i), np.delete(base, i, 0))["r"] for i in range(len(L))]
        rho, prho = stats.spearmanr(v.values, m.age.values)
        out.append(dict(cls=c, n=rb["n"], r=rb["r"], t=rb["t"], df=rb["df"], p=rb["p"], slope=rb["slope"], n_quality=rq["n"], r_quality=rq["r"],
                        p_quality=rq["p"], loo_min=min(loo), loo_max=max(loo), spearman=rho, spearman_p=prho))
        lev.append(dict(cls=c, median_cp10k=float(v.median()), mean_cp10k=float(v.mean()), n=len(v),
                        age_min=float(m.age.min()), age_max=float(m.age.max())))
    pd.DataFrame(out).to_csv(RES / "jeffries_models.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(lev).to_csv(RES / "jeffries_levels.tsv", sep="\t", index=False, float_format="%.6g")


def published():
    f = pd.read_csv(E / "frohlich_rows.tsv", sep="\t")
    f.to_csv(RES / "frohlich_rows.tsv", sep="\t", index=False, float_format="%.6g")
    p = pd.read_csv(E / "psychad_data4.tsv", sep="\t")
    tested = pd.read_csv(E / "psychad_data4_tested.tsv", sep="\t")
    p = p[p.ID == "ASCL1"][["group", "assay", "logFC", "AveExpr", "t", "P.Value", "adj.P.Val"]]
    p.sort_values(["group", "assay"]).to_csv(RES / "psychad_rows.tsv", sep="\t", index=False, float_format="%.6g")
    tested.to_csv(RES / "psychad_tested.tsv", sep="\t", index=False)
    j = pd.read_csv(E / "jeffries_S11_rows.tsv", sep="\t", header=None)
    hdr = pd.read_csv(E / "jeffries_S11_header_MERFISH_Genes.tsv", sep="\t", header=None)
    cls = [str(v) for v in hdr.iloc[1].tolist()]
    row = j[j[0] == "MERFISH Genes"].iloc[0].tolist()[2:]
    vals = {cls[i]: float(row[i]) for i in range(2, 11) if cls[i] not in ("nan", "")}
    pd.DataFrame([dict(gene=row[0], **vals)]).to_csv(RES / "merfish_row.tsv", sep="\t", index=False, float_format="%.6g")


if __name__ == "__main__":
    for step in [braincloud, gtex, geo, gse71620, ukbec, brainspan]:
        step()
    pd.DataFrame(rows).sort_values(["dataset", "period", "model", "gene"]).to_csv(
        RES / "bulk_models.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(ages).to_csv(RES / "cohort_ages.tsv", sep="\t", index=False, float_format="%.6g")
    jeffries()
    published()
