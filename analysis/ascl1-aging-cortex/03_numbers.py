"""Collect every number shown on the page into numbers.json (from results/ only)."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
b = pd.read_csv(RES / "bulk_models.tsv", sep="\t")
pr = pd.read_csv(RES / "probe_models.tsv", sep="\t")
mc = pd.read_csv(RES / "marker_corr.tsv", sep="\t").set_index("panel")
jm = pd.read_csv(RES / "jeffries_models.tsv", sep="\t").set_index("cls")
jl = pd.read_csv(RES / "jeffries_levels.tsv", sep="\t").set_index("cls")
fr = pd.read_csv(RES / "frohlich_rows.tsv", sep="\t")
ps = pd.read_csv(RES / "psychad_rows.tsv", sep="\t")
mf = pd.read_csv(RES / "merfish_row.tsv", sep="\t").iloc[0]


def fit(ds, period, model, gene="ASCL1"):
    r = b[(b.dataset == ds) & (b.period == period) & (b.model == model) & (b.gene == gene)]
    if len(r) != 1:
        raise ValueError(f"missing model {ds} {period} {model} {gene}")
    r = r.iloc[0]
    return {k: (int(r[k]) if k in ("n", "k", "df") else float(r[k]))
            for k in ["n", "k", "r", "p", "p_one_sided_pos", "ci_lo", "ci_hi", "t", "df", "slope"]}


N = {}
# bulk cohorts, adult age (per decade)
cohorts = {"gtex_cortex": "GTEx cortex", "gse11882": "GSE11882", "gse53890": "GSE53890",
           "braincloud": "BrainCloud", "gse71620": "GSE71620", "ukbec_frontal": "UKBEC frontal",
           "ukbec_temporal": "UKBEC temporal", "ukbec_occipital": "UKBEC occipital"}
for key, ds in cohorts.items():
    N[key] = {m: fit(ds, "adult", m) for m in sorted(set(b[(b.dataset == ds) & (b.gene == "ASCL1")].model))}
five = [N[k]["base"]["r"] for k in ["gtex_cortex", "gse11882", "gse53890", "braincloud", "gse71620"]]
N["five_cohorts"] = {"n_cohorts": len(five), "r_min": min(five), "r_max": max(five)}
N["development"] = {"braincloud": fit("BrainCloud", "development", "base"), "brainspan": fit("BrainSpan", "development", "base")}
N["probes"] = {g: {f"r_{row.period}": float(row.r) for row in pr[pr.gene == g].itertuples()} for g in sorted(set(pr.gene))}
# calibration genes: SST should fall and GFAP rise with age in each cohort (primary model of each cohort)
prim = {k: ("sex+RIN+PMI" if k.startswith("ukbec") else "base") for k in cohorts}
cal = {}
for key, ds in cohorts.items():
    have = set(b[(b.dataset == ds) & (b.period == "adult")].gene)
    if {"SST", "GFAP"} <= have:
        cal[key] = {g: fit(ds, "adult", prim[key], g)["r"] for g in ["SST", "GFAP"]}
N["calibration"] = cal
N["calibration_summary"] = {
    "n_cohorts": len(cal),
    "n_sst_negative": int(sum(v["SST"] < 0 for v in cal.values())),
    "n_gfap_positive": int(sum(v["GFAP"] > 0 for v in cal.values())),
    "sst_r_max": max(v["SST"] for v in cal.values()), "sst_r_min": min(v["SST"] for v in cal.values()),
    "gfap_r_min": min(v["GFAP"] for v in cal.values()), "gfap_r_max": max(v["GFAP"] for v in cal.values()),
}
N["marker_corr_gse71620"] = {k: float(v) for k, v in mc["r"].items()}
# Jeffries et al. 2025 nuclear pseudobulk
N["jeffries"] = {c: {k: (int(v) if k.startswith("n") else float(v)) for k, v in jm.loc[c].items()} for c in jm.index}
N["jeffries_levels"] = {c: float(jl.loc[c, "median_cp10k"]) for c in jl.index}
N["jeffries_levels_ratio"] = {"opc_over_ext": float(jl.loc["opc", "median_cp10k"] / jl.loc["ext", "median_cp10k"]),
                              "opc_over_inb": float(jl.loc["opc", "median_cp10k"] / jl.loc["inb", "median_cp10k"]),
                              "opc_over_ast": float(jl.loc["opc", "median_cp10k"] / jl.loc["ast", "median_cp10k"])}
N["jeffries_n_donors"] = int(jm.loc["ext", "n"])
N["jeffries_age_range"] = [float(jl.loc["ext", "age_min"]), float(jl.loc["ext", "age_max"])]
ca = pd.read_csv(RES / "cohort_ages.tsv", sep="\t").set_index("dataset")
N["cohort_ages"] = {k: {c: float(v) for c, v in ca.loc[k].items()} for k in ca.index}
N["merfish_log2_elderly_over_adult"] = {k: float(mf[k]) for k in ["ext", "inb", "opc", "ast", "oli"]}
# Frohlich et al. 2024 Tables S9 and S10
fro = {}
for _, row in fr[fr.table.isin(["Table S9", "Table S10"])].iterrows():
    fro[row["assay"]] = {"logFC_per_year": float(row["logFC"]), "t": float(row["t"]), "p": float(row["P.Value"]),
                         "fdr": float(row["adj.P.Val"])}
N["frohlich"] = fro
# PsychAD Supplementary Data 4 (within-subclass age association, by age group)
psy = {}
neuron = ps.assay.str.startswith(("EN_", "IN_"))
for g, sub in ps.groupby("group"):
    nsub = sub[neuron.loc[sub.index]]
    psy[g] = {
        "n_neuronal_subclasses": int(len(nsub)),
        "n_neuronal_negative": int((nsub.t < 0).sum()),
        "n_neuronal_nominal_negative": int(((nsub.t < 0) & (nsub["P.Value"] < 0.05)).sum()),
        "n_neuronal_fdr05": int((nsub["adj.P.Val"] < 0.05).sum()),
        "min_neuronal_fdr": float(nsub["adj.P.Val"].min()),
        "opc_t": float(sub.loc[sub.assay == "OPC", "t"].iloc[0]),
        "opc_p": float(sub.loc[sub.assay == "OPC", "P.Value"].iloc[0]),
        "opc_aveexpr": float(sub.loc[sub.assay == "OPC", "AveExpr"].iloc[0]),
        "max_other_aveexpr": float(sub.loc[sub.assay != "OPC", "AveExpr"].max()),
        "opc_highest_aveexpr": bool(sub.loc[sub.assay == "OPC", "AveExpr"].iloc[0] > sub.loc[sub.assay != "OPC", "AveExpr"].max()),
    }
    if (sub.assay == "Astro").any():
        psy[g]["astro_t"] = float(sub.loc[sub.assay == "Astro", "t"].iloc[0])
        psy[g]["astro_p"] = float(sub.loc[sub.assay == "Astro", "P.Value"].iloc[0])
psy["n_adult_groups_opc_positive"] = int(sum(psy[g]["opc_t"] > 0 for g in ["Young_Adulthood", "Middle_Adulthood", "Late_Adulthood"]))
N["psychad"] = psy
la = ps[(ps.group == "Late_Adulthood") & neuron]
N["psychad_late_neuronal"] = {row["assay"]: {"t": float(row["t"]), "p": float(row["P.Value"])} for _, row in la.iterrows()}

out = HERE / "numbers.json"
out.write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print("wrote", out)
