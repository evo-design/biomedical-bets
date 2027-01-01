#!/usr/bin/env python3
"""PRISM Repurposing (24Q2 extended primary matrix, 2.5 uM, 5 days) as a test of the bet:
is the activity of E3-dependent compounds lower in cell lines with less of the E3 (3p loss, lower CRBN mRNA/protein)?

Compounds
  CRBN: ARV-825 (CRBN-recruiting BET PROTAC; REP.1M). IMiDs (lenalidomide, pomalidomide, thalidomide, iberdomide,
        avadomide) are reported but are inactive outside lymphoid/myeloid lines.
  Positive controls for the method: indisulam, tasisulam, E7820 (DCAF15 glues) vs DCAF15 mRNA; R-CR8 (DDB1-dependent
        cyclin K glue) vs DDB1 mRNA.
  Warhead control: OTX015 (ARV-825's BET ligand; REP.PRIMARY) and the pan-BET inhibitors screened alongside ARV-825 in
        REP.1M (PLX51107, INCB-057643, mivebresib, BMS-986158, AZD5153, TEN-010); BETi score = mean of their per-compound
        z-scored LFC.
Models (lineage fixed effects, OncotreeLineage; lineages with >= 5 lines):
  LFC ~ z(E3 mRNA) + C(lineage);  LFC ~ loss3p + C(lineage) (loss vs intact lines);  ARV-825 additionally + BETi score.
Unbiased calibration: lineage-adjusted Pearson r between every PRISM treatment and CRBN / DCAF15 / DDB1 / VHL mRNA;
rank of the expected compounds among all treatments.
Outputs to results/: prism_assoc.tsv, prism_rank_<gene>.tsv, numbers_prism.json, prism_arv825_plot.tsv (Fig. 1F, S1F); per-line table prism_arv825_lines.tsv
goes to DATA/degraders-on-3p/intermediate/
"""
import json, os
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO, DATA, PUBLIC, ATLAS  # noqa: E402,F401

HERE = os.path.dirname(os.path.abspath(__file__))
RES = f"{HERE}/results"
DL = DATA / "degraders-on-3p" / "dl"
INT = DATA / "degraders-on-3p" / "intermediate"  # per-sample tables (not in the repository)
os.makedirs(INT, exist_ok=True)

lines = pd.read_csv(f"{INT}/depmap_lines.tsv", sep="\t", index_col=0)
cl = pd.read_csv(f"{DL}/prism24q2/Repurposing_Public_24Q2_Extended_Primary_Compound_List.csv")
M = pd.read_csv(f"{DL}/prism24q2/Repurposing_Public_24Q2_Extended_Primary_Data_Matrix.csv", index_col=0)
cl = cl.drop_duplicates("IDs").set_index("IDs")
print("PRISM matrix", M.shape, flush=True)


def rows_for(name, screen=None):
    m = cl["Drug.Name"].str.upper() == name.upper()
    if screen:
        m &= cl.screen == screen
    ids = [i for i in cl.index[m] if i in M.index]
    if not ids:
        raise KeyError(f"{name} not in PRISM matrix")
    return M.loc[ids].median(axis=0)  # median across duplicate profiles of the same compound


COMP = {"ARV-825": "REP.1M", "OTX015": None, "LENALIDOMIDE": None, "POMALIDOMIDE": None, "THALIDOMIDE": None,
        "IBERDOMIDE": "REP.1M", "AVADOMIDE": "REP.1M", "INDISULAM": None, "TASISULAM": None, "E7820": "REP.1M",
        "CR8-(R)": None, "IDASANUTLIN": None, "VL285": "REP.1M"}
BET1M = ["PLX51107", "INCB-057643", "MIVEBRESIB", "BMS-986158", "AZD5153", "TEN-010"]
lfc = pd.DataFrame({c: rows_for(c, s) for c, s in COMP.items()})
bz = pd.DataFrame({c: rows_for(c, "REP.1M") for c in BET1M})
bz = (bz - bz.mean()) / bz.std()
lfc["BETi_score"] = bz.mean(axis=1, skipna=True)
lfc["BETi_n"] = bz.notna().sum(axis=1)

d = lines.join(lfc, how="inner")
lin_n = d.groupby("lineage").lineage.transform("size")
d = d[lin_n >= 5]
for g in ["CRBN", "VHL", "DCAF15", "DDB1", "DCAF16"]:
    c = f"rna_{g}"
    d[f"z_{g}"] = (d[c] - d[c].mean()) / d[c].std()
d["loss3p"] = np.where(d.status == "loss", 1.0, np.where(d.status == "intact", 0.0, np.nan))


def ols(df, y, terms):
    cols = [y] + [t for t in terms if not t.startswith("C(")] + ["lineage"]
    x = df[cols].dropna().reset_index(drop=True)
    x.index = x.index.astype(object)
    x["lineage"] = x.lineage.astype(object)
    x = x.rename(columns={y: "Y"})
    f = smf.ols("Y ~ " + " + ".join(terms) + " + C(lineage)", data=x).fit()
    return f, len(x)


rows = []
pairs = [("ARV-825", "z_CRBN"), ("ARV-825", "loss3p"), ("OTX015", "z_CRBN"), ("OTX015", "loss3p"),
         ("BETi_score", "z_CRBN"), ("BETi_score", "loss3p"),
         ("LENALIDOMIDE", "z_CRBN"), ("POMALIDOMIDE", "z_CRBN"), ("THALIDOMIDE", "z_CRBN"), ("IBERDOMIDE", "z_CRBN"),
         ("AVADOMIDE", "z_CRBN"), ("INDISULAM", "z_DCAF15"), ("TASISULAM", "z_DCAF15"), ("E7820", "z_DCAF15"),
         ("INDISULAM", "loss3p"), ("CR8-(R)", "z_DDB1"), ("IDASANUTLIN", "z_CRBN"), ("VL285", "z_VHL")]
for y, t in pairs:
    f, n = ols(d, y, [t])
    ci = f.conf_int().loc[t]
    rows.append({"compound": y, "term": t, "covariates": "lineage", "beta": f.params[t], "ci_lo": ci[0], "ci_hi": ci[1],
                 "t": f.tvalues[t], "p": f.pvalues[t], "n": n})
# ARV-825 with warhead adjustment
for t in ["z_CRBN", "loss3p"]:
    for cov in (["BETi_score"], ["OTX015"]):
        f, n = ols(d, "ARV-825", [t] + cov)
        ci = f.conf_int().loc[t]
        rows.append({"compound": "ARV-825", "term": t, "covariates": "lineage+" + cov[0], "beta": f.params[t], "ci_lo": ci[0],
                     "ci_hi": ci[1], "t": f.tvalues[t], "p": f.pvalues[t], "n": n})
# protein
d["z_protCRBN"] = (d.prot_CRBN - d.prot_CRBN.mean()) / d.prot_CRBN.std()
for cov in ([], ["BETi_score"]):
    f, n = ols(d, "ARV-825", ["z_protCRBN"] + cov)
    ci = f.conf_int().loc["z_protCRBN"]
    rows.append({"compound": "ARV-825", "term": "z_protCRBN", "covariates": "lineage" + ("+BETi_score" if cov else ""),
                 "beta": f.params["z_protCRBN"], "ci_lo": ci[0], "ci_hi": ci[1], "t": f.tvalues["z_protCRBN"],
                 "p": f.pvalues["z_protCRBN"], "n": n})
A = pd.DataFrame(rows)
A.to_csv(f"{RES}/prism_assoc.tsv", sep="\t", index=False)
print(A.round(4).to_string(index=False))

# ARV-825 lines table for plotting
keep = ["lineage", "status", "cn3p", "rna_CRBN", "prot_CRBN", "ARV-825", "OTX015", "BETi_score", "BETi_n"]
d[keep].to_csv(f"{INT}/prism_arv825_lines.tsv", sep="\t")
d[["lineage", "status", "prot_CRBN", "ARV-825", "OTX015"]].to_csv(f"{RES}/prism_arv825_plot.tsv", sep="\t")  # Fig. 1F, S1F

# activity summaries
act = {}
for c in ["ARV-825", "OTX015", "LENALIDOMIDE", "POMALIDOMIDE", "IBERDOMIDE", "INDISULAM", "E7820", "CR8-(R)"]:
    s = d[c].dropna()
    act[c] = {"n": int(len(s)), "median_lfc": round(float(s.median()), 3), "frac_lfc_lt_-1": round(float((s < -1).mean()), 3)}
r_arv_bet = d[["ARV-825", "BETi_score"]].dropna().corr().iloc[0, 1]
r_arv_otx = d[["ARV-825", "OTX015"]].dropna().corr().iloc[0, 1]

# unbiased ranking over all PRISM treatments (lineage-demeaned Pearson r)
common = [c for c in M.columns if c in lines.index]
L = lines.loc[common]
ok_lin = L.lineage.map(L.lineage.value_counts()) >= 5
common = [c for c, o in zip(common, ok_lin) if o]
L = lines.loc[common]
Mm = M[common]
Mm = Mm[Mm.notna().sum(axis=1) >= 200]
ranks = {}
for g, expect in [("CRBN", ["ARV-825", "LENALIDOMIDE", "POMALIDOMIDE", "IBERDOMIDE", "AVADOMIDE", "THALIDOMIDE"]),
                  ("DCAF15", ["INDISULAM", "TASISULAM", "E7820"]), ("DDB1", ["CR8-(R)"]), ("VHL", ["VL285"])]:
    e = L[f"rna_{g}"]
    lin = L.lineage
    ed = e - e.groupby(lin).transform("mean")
    out = []
    Y = Mm.T  # lines x treatments
    Yd = Y - Y.groupby(lin.values).transform("mean")
    for tid in Yd.columns:
        y = Yd[tid].values
        ok = ~np.isnan(y) & ~np.isnan(ed.values)
        if ok.sum() < 200:
            continue
        r = np.corrcoef(y[ok], ed.values[ok])[0, 1]
        out.append((tid, cl.loc[tid, "Drug.Name"] if tid in cl.index else tid, cl.loc[tid, "screen"] if tid in cl.index else "", r, int(ok.sum())))
    R = pd.DataFrame(out, columns=["id", "name", "screen", "r", "n"]).sort_values("r", ascending=False).reset_index(drop=True)
    # positive r = more viability (less killing) with more E3? Sensitivity = more negative LFC with more E3 -> negative r
    R = R.sort_values("r").reset_index(drop=True)
    R["rank"] = np.arange(1, len(R) + 1)
    R.to_csv(f"{RES}/prism_rank_{g}.tsv", sep="\t", index=False)
    ranks[g] = {"n_treatments": int(len(R)),
                "top10": [(n, round(float(r), 3)) for n, r in zip(R.name.head(10), R.r.head(10))],
                "expected": {n: [int(R.loc[R.name.str.upper() == n, "rank"].min()), round(float(R.loc[R.name.str.upper() == n, "r"].iloc[0]), 3)]
                             for n in expect if (R.name.str.upper() == n).any()}}
    print(g, json.dumps(ranks[g], indent=0), flush=True)

nums = {"prism_lines_with_cn": int(len(d)), "prism_activity": act, "prism_r_arv825_betiscore": round(float(r_arv_bet), 3),
        "prism_r_arv825_otx015": round(float(r_arv_otx), 3), "prism_ranks": ranks,
        "prism_assoc": {f"{r.compound}|{r.term}|{r.covariates}": {"beta": round(float(r.beta), 3), "ci": [round(float(r.ci_lo), 3), round(float(r.ci_hi), 3)],
                                                                    "t": round(float(r.t), 2), "p": float(f"{r.p:.2e}"), "n": int(r.n)} for r in A.itertuples()}}
json.dump(nums, open(f"{RES}/numbers_prism.json", "w"), indent=1)
print(json.dumps({k: v for k, v in nums.items() if k not in ("prism_ranks", "prism_assoc")}, indent=1))
