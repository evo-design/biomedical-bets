#!/usr/bin/env python3
"""CFB after RAS-MAPK pathway inhibitors in Tahoe-100M (50 cancer cell lines, 1,344 wells on 14 plates).

Input: the per-shard reductions written by 01_tahoe_stream.py. They are summed into one pseudobulk table with a row per
(well, cell line): cells, total UMIs, and UMIs of a panel of genes (DATA/cfb-ras-inhibitors/tahoe_pseudobulk.tsv.gz).

Each drug well is compared with the two DMSO wells of the same plate (pooled). For each cell line with at least 25
cells in both arms, the log2 fold change of a gene is log2((CP10k drug + 0.05) / (CP10k DMSO + 0.05)), where CP10k is
UMIs per 10,000 total UMIs. Per-well summaries are medians over lines with one-sample Wilcoxon tests.

Analyses
  headline  plate 8: trametinib 0.5 uM (the DMSO_TF solvate), cobimetinib 0.5 uM, adagrasib 0.5 and 0.05 uM;
            bootstrap interval of the median (10,000 resamples of lines, seed 0); pseudocounts 0.01 and 0.2; each DMSO
            well alone as control; DMSO against DMSO; KRAS-mutant against other lines; pancreatic lines; hTERT-HPNE;
            CD55 and CD59
  class     every RAS-MAPK pathway drug at every dose (MEK, pan-RAS(ON), SOS1, KRAS-G12C, RAF, ERK inhibitors), and
            CDK4/6 inhibitors for comparison
  scan      every drug well: median CFB, DUSP6 (MAPK output) and proliferation-gene (MKI67, TOP2A, CCNB1) changes;
            how many wells raise CFB by at least 1 log2 unit and which drug classes they belong to
  arrest    alternative explanation that CFB rises with any growth arrest: whether the wells with the largest fall in
            proliferation genes (median at or below -0.5) raise CFB; the proliferation change in RAS-MAPK wells; and,
            as descriptive models, OLS of the CFB change on the DUSP6 and proliferation changes across wells and
            across (well, line) pairs with cell-line fixed effects
  output    wells that lower DUSP6 by at least 1 log2 unit against all other wells: share raising CFB by >= 0.5
Writes results/tahoe_*.tsv and results/numbers_tahoe.json.
"""
import ast
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
RES = A / "results"
D = DATA / "cfb-ras-inhibitors"
META = D / "dl" / "tahoe"
NSHARD = 3388
EPS, MINC = 0.05, 25
PROLIF = ["MKI67", "TOP2A", "CCNB1"]
# RAS-RAF-MEK-ERK pathway drugs in Tahoe-100M, by mechanism (targets from the Tahoe drug metadata and drug labels).
MAPK_CLASS = {
    "Trametinib": "MEK", "Trametinib (DMSO_TF solvate)": "MEK", "Cobimetinib": "MEK", "Binimetinib": "MEK",
    "TAK-733": "MEK", "RMC-6236": "pan-RAS(ON)", "BI-3406": "SOS1", "Adagrasib": "KRAS-G12C",
    "Dabrafenib": "RAF", "Encorafenib": "RAF", "Vemurafenib": "RAF", "MK-8353": "ERK", "Temuterkib": "ERK",
}
CDK46 = {"palbociclib", "Abemaciclib", "Ribociclib"}


def aggregate():
    files = sorted((D / "tahoe_reduced").glob("shard_*.tsv.gz"))
    if len(files) != NSHARD:
        raise RuntimeError(f"expected {NSHARD} shard reductions, found {len(files)}; run 01_tahoe_stream.py")
    acc = None
    batch = []
    for i, f in enumerate(files):
        batch.append(pd.read_csv(f, sep="\t"))
        if len(batch) == 100 or i == len(files) - 1:
            part = pd.concat(batch + ([acc] if acc is not None else []), ignore_index=True)
            acc = part.groupby(["sample", "cell_line_id"], sort=True).sum().reset_index()
            batch = []
    acc.to_csv(D / "tahoe_pseudobulk.tsv.gz", sep="\t", index=False, float_format="%.0f")
    return acc


def load_meta():
    s = pd.read_parquet(META / "sample_metadata.parquet")
    s["dose_uM"] = [float(ast.literal_eval(x)[0][1]) for x in s["drugname_drugconc"]]
    s["drug"] = s["drug"].astype(str).str.strip()
    s["plate_n"] = s["plate"].str.replace("plate", "").astype(int)
    c = pd.read_parquet(META / "cell_line_metadata.parquet")
    names = c.drop_duplicates("Cell_ID_Cellosaur").set_index("Cell_ID_Cellosaur")[["cell_name", "Organ"]]
    kras = c[c["Driver_Gene_Symbol"] == "KRAS"]
    kras = kras[kras["Driver_ProtEffect_or_CdnaEffect"].astype(str).str.startswith("p.")]
    names["kras"] = kras.groupby("Cell_ID_Cellosaur")["Driver_ProtEffect_or_CdnaEffect"].first()
    names["kras"] = names["kras"].fillna("")
    return s, names


def cp10k(pb):
    genes = [c for c in pb.columns if c not in ("sample", "cell_line_id", "n_cells", "umi", "CFB_pos")]
    out = pb.copy()
    out[genes] = pb[genes].div(pb["umi"], axis=0) * 1e4
    out["PROLIF"] = pb[PROLIF].sum(axis=1) / pb["umi"] * 1e4
    return out, genes + ["PROLIF"]


def lfc_table(cp, genes, samples, eps=EPS, ctrl=None):
    """Per (sample, line) log2 fold changes against the pooled same-plate DMSO wells."""
    rows = []
    for _, r in samples.iterrows():
        d = cp.loc[cp["sample"] == r["sample"]].set_index("cell_line_id")
        c = ctrl[r["plate"]]
        L = sorted(l for l in d.index.intersection(c.index) if d.loc[l, "n_cells"] >= MINC and c.loc[l, "n_cells"] >= MINC)
        if not L:
            continue
        x = np.log2((d.loc[L, genes] + eps) / (c.loc[L, genes] + eps))
        x.insert(0, "cell_line_id", L)
        x.insert(0, "sample", r["sample"])
        x["n_drug"] = d.loc[L, "n_cells"].to_numpy()
        x["n_dmso"] = c.loc[L, "n_cells"].to_numpy()
        rows.append(x.reset_index(drop=True))
    return pd.concat(rows, ignore_index=True)


def control_profiles(pb, samples, which=None):
    """Pooled DMSO pseudobulk (counts summed over the plate's DMSO wells) per plate, as CP10k."""
    out = {}
    dm = samples[samples["drug"] == "DMSO_TF"]
    for plate, g in dm.groupby("plate"):
        ids = sorted(g["sample"])
        if which is not None:
            ids = [ids[which]]
        sub = pb[pb["sample"].isin(ids)].drop(columns=["sample"]).groupby("cell_line_id").sum()
        sub = sub.reset_index()
        sub.insert(0, "sample", "DMSO")
        cp, _ = cp10k(sub)
        out[plate] = cp.set_index("cell_line_id")
    return out


def summarise(v):
    v = np.asarray(v, dtype=float)
    return {"n": int(len(v)), "median": float(np.median(v)), "n_up02": int((v > 0.2).sum()),
            "share_up02": float((v > 0.2).mean()), "share_up0": float((v > 0).mean()),
            "wilcoxon_p": float(stats.wilcoxon(v).pvalue) if np.any(v != 0) else 1.0}


def boot_ci(v, n=10000, seed=0):
    rng = np.random.default_rng(seed)
    v = np.asarray(v, dtype=float)
    m = np.median(rng.choice(v, size=(n, len(v)), replace=True), axis=1)
    return float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))


def main():
    RES.mkdir(exist_ok=True)
    pb = aggregate()
    s, names = load_meta()
    if set(pb["sample"]) - set(s["sample"]):
        raise RuntimeError("pseudobulk has samples missing from the sample metadata")
    cp, genes = cp10k(pb)
    ctrl = control_profiles(pb, s)
    drugs = s[s["drug"] != "DMSO_TF"].copy()
    N = {}
    N["tahoe_cells"] = int(pb["n_cells"].sum())
    N["tahoe_wells"] = int(s["sample"].nunique())
    N["tahoe_plates"] = int(s["plate"].nunique())
    N["tahoe_lines"] = int(pb["cell_line_id"].nunique())
    N["tahoe_drug_wells"] = int(len(drugs))
    N["tahoe_drug_dose_pairs"] = int(drugs[["drug", "dose_uM"]].drop_duplicates().shape[0])
    N["tahoe_drugs"] = int(drugs["drug"].nunique())

    # ------------------------------------------------------------------ all wells, all lines
    L = lfc_table(cp, genes, drugs, ctrl=ctrl)
    L = L.merge(drugs[["sample", "plate", "drug", "dose_uM"]], on="sample")
    L["mapk_class"] = L["drug"].map(MAPK_CLASS).fillna("")
    L.to_csv(D / "tahoe_lfc_all.tsv.gz", sep="\t", index=False, float_format="%.5g")

    # ------------------------------------------------------------------ plate 8 headline
    P8 = {"trametinib": "smp_2192", "cobimetinib": "smp_2211", "adagrasib_0.5": "smp_2248", "adagrasib_0.05": "smp_2260"}
    # the sample IDs are checked against the metadata: plate, drug, and dose
    P8_EXPECT = {"smp_2192": ("Trametinib (DMSO_TF solvate)", 0.5), "smp_2211": ("Cobimetinib", 0.5),
                 "smp_2248": ("Adagrasib", 0.5), "smp_2260": ("Adagrasib", 0.05)}
    for k, smp in P8.items():
        row = s.loc[s["sample"] == smp].iloc[0]
        if row["plate"] != "plate8":
            raise RuntimeError(f"{smp} is not on plate 8")
        if (row["drug"], row["dose_uM"]) != P8_EXPECT[smp]:
            raise RuntimeError(f"{smp} holds {row['drug']} at {row['dose_uM']} uM, expected {P8_EXPECT[smp]}")
    # the plate-8 DMSO wells, selected from the metadata (the two DMSO_TF wells of plate 8)
    P8_DMSO = sorted(s.loc[(s["plate"] == "plate8") & (s["drug"] == "DMSO_TF"), "sample"])
    if P8_DMSO != ["smp_2261", "smp_2262"]:
        raise RuntimeError(f"unexpected plate-8 DMSO wells: {P8_DMSO}")
    per = []
    for k, smp in P8.items():
        x = L[L["sample"] == smp].set_index("cell_line_id")
        per.append(x[["CFB", "CD55", "CD59", "DUSP6", "PROLIF"]].add_prefix(f"{k}_"))
    per = pd.concat(per, axis=1)
    c8 = ctrl["plate8"]
    per["dmso_cells"] = c8.loc[per.index, "n_cells"]
    per["dmso_CFB_cp10k"] = c8.loc[per.index, "CFB"]
    per["dmso_CFB_detected_share"] = (pb[pb["sample"].isin(P8_DMSO)].groupby("cell_line_id")["CFB_pos"].sum()
                                      / pb[pb["sample"].isin(P8_DMSO)].groupby("cell_line_id")["n_cells"].sum()
                                      ).reindex(per.index)
    per = per.join(names, how="left")
    per.index.name = "cell_line_id"
    per = per.sort_values("trametinib_CFB", ascending=False)
    per.to_csv(RES / "tahoe_plate8_perline.tsv", sep="\t", float_format="%.5g")

    t = per["trametinib_CFB"].dropna()
    for k in ["trametinib", "cobimetinib", "adagrasib_0.5", "adagrasib_0.05"]:
        for kk, vv in summarise(per[f"{k}_CFB"].dropna()).items():
            N[f"p8_{k}_cfb_{kk}"] = vv
    N["p8_trametinib_cfb_ci_lo"], N["p8_trametinib_cfb_ci_hi"] = boot_ci(t)
    N["p8_trametinib_cfb_mean"] = float(t.mean())
    N["p8_trametinib_dusp6_median"] = float(per["trametinib_DUSP6"].median())
    N["p8_trametinib_dusp6_n_down"] = int((per["trametinib_DUSP6"] < 0).sum())
    N["p8_cobimetinib_dusp6_median"] = float(per["cobimetinib_DUSP6"].median())
    N["p8_trametinib_prolif_median"] = float(per["trametinib_PROLIF"].median())
    N["p8_dmso_cfb_cp10k_median"] = float(per.loc[t.index, "dmso_CFB_cp10k"].median())
    N["p8_dmso_cfb_detected_share_median"] = float(per.loc[t.index, "dmso_CFB_detected_share"].median())
    N["p8_cd55_trametinib_median"] = float(per["trametinib_CD55"].median())
    N["p8_cd55_trametinib_p"] = float(stats.wilcoxon(per["trametinib_CD55"].dropna()).pvalue)
    N["p8_cd59_trametinib_median"] = float(per["trametinib_CD59"].median())
    N["p8_cd55_cobimetinib_median"] = float(per["cobimetinib_CD55"].median())
    # pseudocount sensitivity and single-DMSO-well controls
    tram = drugs[drugs["sample"] == "smp_2192"]
    for eps in [0.01, 0.2]:
        v = lfc_table(cp, genes, tram, eps=eps, ctrl=ctrl)["CFB"]
        N[f"p8_trametinib_cfb_median_eps{eps}"] = float(v.median())
    for w in [0, 1]:
        v = lfc_table(cp, genes, tram, ctrl=control_profiles(pb, s, which=w))["CFB"]
        N[f"p8_trametinib_cfb_median_dmso_well{w + 1}"] = float(v.median())
        N[f"p8_trametinib_cfb_n_up02_dmso_well{w + 1}"] = int((v > 0.2).sum())
        N[f"p8_trametinib_cfb_n_dmso_well{w + 1}"] = int(len(v))
    # DMSO against DMSO on every plate (null)
    nulls = []
    for plate, g in s[s["drug"] == "DMSO_TF"].groupby("plate"):
        a, b = sorted(g["sample"])
        ca = control_profiles(pb, s, which=0)[plate]
        cb = control_profiles(pb, s, which=1)[plate]
        Lc = sorted(l for l in ca.index.intersection(cb.index) if ca.loc[l, "n_cells"] >= MINC and cb.loc[l, "n_cells"] >= MINC)
        for gname in ["CFB", "CD55", "CD59"]:
            v = np.log2((ca.loc[Lc, gname] + EPS) / (cb.loc[Lc, gname] + EPS))
            nulls.append({"plate": plate, "gene": gname, "n": len(Lc), "median": float(np.median(v)),
                          "abs_median": float(abs(np.median(v)))})
    nulls = pd.DataFrame(nulls).sort_values(["gene", "plate"])
    nulls.to_csv(RES / "tahoe_dmso_null.tsv", sep="\t", index=False, float_format="%.5g")
    nc = nulls[nulls.gene == "CFB"]
    N["dmso_null_cfb_plate8"] = float(nc.loc[nc.plate == "plate8", "median"].iloc[0])
    N["dmso_null_cfb_max_abs"] = float(nc["abs_median"].max())
    N["dmso_null_cd55_plate8"] = float(nulls[(nulls.gene == "CD55") & (nulls.plate == "plate8")]["median"].iloc[0])
    N["dmso_null_cd59_plate8"] = float(nulls[(nulls.gene == "CD59") & (nulls.plate == "plate8")]["median"].iloc[0])
    # KRAS split, pancreatic lines, hTERT-HPNE, adagrasib in KRAS-G12C lines
    pt = per.loc[t.index]
    km = pt["kras"] != ""
    for lab, m in [("kras_mut", km), ("kras_other", ~km)]:
        for kk, vv in summarise(pt.loc[m, "trametinib_CFB"]).items():
            N[f"p8_trametinib_{lab}_{kk}"] = vv
    N["p8_kras_split_mannwhitney_p"] = float(stats.mannwhitneyu(pt.loc[km, "trametinib_CFB"], pt.loc[~km, "trametinib_CFB"]).pvalue)
    panc = pt[(pt["Organ"] == "Pancreas") & (pt["cell_name"] != "hTERT-HPNE")]
    N["p8_pancreas_n"] = int(len(panc))
    N["p8_pancreas_n_kras"] = int((panc["kras"] != "").sum())
    N["p8_pancreas_min"] = float(panc["trametinib_CFB"].min())
    N["p8_pancreas_max"] = float(panc["trametinib_CFB"].max())
    N["p8_pancreas_median"] = float(panc["trametinib_CFB"].median())
    N["p8_pancreas_n_above_all_median"] = int((panc["trametinib_CFB"] > t.median()).sum())
    N["p8_pancreas_top_line"] = str(panc["trametinib_CFB"].idxmax())
    N["p8_pancreas_top_name"] = str(panc.loc[panc["trametinib_CFB"].idxmax(), "cell_name"])
    N["p8_pancreas_rank_sum_p"] = float(stats.mannwhitneyu(panc["trametinib_CFB"], pt.drop(panc.index)["trametinib_CFB"]).pvalue)
    hp = per[per["cell_name"] == "hTERT-HPNE"].iloc[0]
    N["p8_hpne_trametinib"] = float(hp["trametinib_CFB"])
    N["p8_hpne_cobimetinib"] = float(hp["cobimetinib_CFB"])
    g12c = per[per["kras"] == "p.G12C"].copy()
    g12c = g12c[g12c["adagrasib_0.5_CFB"].notna()]
    N["p8_g12c_n"] = int(len(g12c))
    N["p8_g12c_adagrasib05_n_up02"] = int((g12c["adagrasib_0.5_CFB"] > 0.2).sum())
    N["p8_g12c_adagrasib05_median"] = float(g12c["adagrasib_0.5_CFB"].median())
    other = per[(per["kras"] != "p.G12C") & per["adagrasib_0.5_CFB"].notna()]
    N["p8_nong12c_adagrasib05_median"] = float(other["adagrasib_0.5_CFB"].median())
    N["p8_nong12c_adagrasib05_n"] = int(len(other))
    N["p8_g12c_vs_other_mannwhitney_p"] = float(stats.mannwhitneyu(g12c["adagrasib_0.5_CFB"], other["adagrasib_0.5_CFB"]).pvalue)
    for _, r in g12c.iterrows():
        N["p8_adagrasib05_" + r["cell_name"].replace(" ", "").replace("-", "")] = float(r["adagrasib_0.5_CFB"])
    for _, r in panc.iterrows():
        N["p8_trametinib_" + r["cell_name"].replace(" ", "").replace("-", "").replace(".", "")] = float(r["trametinib_CFB"])
    g12c[["cell_name", "kras", "adagrasib_0.5_CFB", "adagrasib_0.05_CFB", "adagrasib_0.5_DUSP6", "trametinib_CFB"]].to_csv(
        RES / "tahoe_adagrasib_g12c.tsv", sep="\t", float_format="%.5g")

    # ------------------------------------------------------------------ per-well scan
    W = []
    for smp, g in L.groupby("sample"):
        r = drugs.loc[drugs["sample"] == smp].iloc[0]
        rec = {"sample": smp, "plate": r["plate"], "drug": r["drug"], "dose_uM": r["dose_uM"],
               "mapk_class": MAPK_CLASS.get(r["drug"], ""), "cdk46": r["drug"] in CDK46, "n_lines": len(g)}
        for gname in ["CFB", "DUSP6", "PROLIF", "CD55", "C3", "STAT1", "CDKN1A"]:
            rec[f"{gname}_median"] = float(g[gname].median())
        rec["CFB_share_up02"] = float((g["CFB"] > 0.2).mean())
        rec["CFB_wilcoxon_p"] = float(stats.wilcoxon(g["CFB"]).pvalue) if (g["CFB"] != 0).any() else 1.0
        W.append(rec)
    W = pd.DataFrame(W)
    W = W[W["n_lines"] >= 20].sort_values(["CFB_median", "sample"], ascending=[False, True]).reset_index(drop=True)
    W["rank"] = np.arange(1, len(W) + 1)
    W.to_csv(RES / "tahoe_wells.tsv", sep="\t", index=False, float_format="%.5g")
    N["scan_n_wells"] = int(len(W))
    N["scan_min_lines"] = int(W["n_lines"].min())
    up = W[W["CFB_median"] >= 1]
    N["scan_n_up1"] = int(len(up))
    N["scan_n_up1_mapk"] = int((up["mapk_class"] != "").sum())
    N["scan_n_up1_other"] = int((up["mapk_class"] == "").sum())
    N["scan_n_up1_drugs_other"] = int(up.loc[up["mapk_class"] == "", "drug"].nunique())
    N["scan_n_up1_drugs_mapk"] = int(up.loc[up["mapk_class"] != "", "drug"].nunique())
    for drug, lab in [("Trametinib (DMSO_TF solvate)", "tram_solv"), ("Trametinib", "tram")]:
        for dose in [0.05, 0.5, 5.0]:
            x = W[(W["drug"] == drug) & (W["dose_uM"] == dose)]
            if len(x) == 1:
                N[f"scan_rank_{lab}_{dose}"] = int(x["rank"].iloc[0])
    N["scan_rank_p8_trametinib"] = int(W.loc[W["sample"] == "smp_2192", "rank"].iloc[0])
    top = W.head(20)
    N["scan_top20_n_mapk"] = int((top["mapk_class"] != "").sum())
    mapk_w = W[(W["mapk_class"] != "") & ~W["drug"].isin(["Adagrasib", "Dabrafenib", "Encorafenib", "Vemurafenib"])]
    N["scan_mapk_core_n_wells"] = int(len(mapk_w))
    N["scan_mapk_core_n_up05"] = int((mapk_w["CFB_median"] > 0.5).sum())
    N["scan_mapk_core_median"] = float(mapk_w["CFB_median"].median())
    N["scan_other_median"] = float(W.loc[W["mapk_class"] == "", "CFB_median"].median())
    N["scan_other_n"] = int((W["mapk_class"] == "").sum())
    # DUSP6 and CFB across wells
    rho = stats.spearmanr(W["DUSP6_median"], W["CFB_median"])
    N["scan_spearman_dusp6_cfb"] = float(rho.statistic)
    N["scan_spearman_dusp6_cfb_p"] = float(rho.pvalue)
    no = W[W["mapk_class"] == ""]
    rho2 = stats.spearmanr(no["DUSP6_median"], no["CFB_median"])
    N["scan_spearman_dusp6_cfb_nonmapk"] = float(rho2.statistic)
    N["scan_spearman_dusp6_cfb_nonmapk_p"] = float(rho2.pvalue)
    rho3 = stats.spearmanr(W["PROLIF_median"], W["CFB_median"])
    N["scan_spearman_prolif_cfb"] = float(rho3.statistic)
    N["scan_spearman_prolif_cfb_p"] = float(rho3.pvalue)
    # wells with strong MAPK shutdown (DUSP6 median <= -1): share raising CFB by >= 0.5
    strong = W[W["DUSP6_median"] <= -1]
    N["scan_dusp6_down1_n"] = int(len(strong))
    N["scan_dusp6_down1_n_cfb05"] = int((strong["CFB_median"] >= 0.5).sum())
    N["scan_dusp6_down1_n_nonmapk"] = int((strong["mapk_class"] == "").sum())
    rest = W[W["DUSP6_median"] > -1]
    N["scan_dusp6_rest_n"] = int(len(rest))
    N["scan_dusp6_rest_n_cfb05"] = int((rest["CFB_median"] >= 0.5).sum())
    N["scan_dusp6_down1_mapk_n"] = int((strong["mapk_class"] != "").sum())
    N["scan_dusp6_down1_mapk_n_cfb05"] = int(((strong["mapk_class"] != "") & (strong["CFB_median"] >= 0.5)).sum())
    N["scan_dusp6_down1_nonmapk_n_cfb05"] = int(((strong["mapk_class"] == "") & (strong["CFB_median"] >= 0.5)).sum())
    tab = [[N["scan_dusp6_down1_n_cfb05"], N["scan_dusp6_down1_n"] - N["scan_dusp6_down1_n_cfb05"]],
           [N["scan_dusp6_rest_n_cfb05"], N["scan_dusp6_rest_n"] - N["scan_dusp6_rest_n_cfb05"]]]
    N["scan_dusp6_fisher_p"] = float(stats.fisher_exact(tab).pvalue)
    up05 = W[W["CFB_median"] >= 0.5]
    N["scan_n_up05"] = int(len(up05))
    N["scan_n_up05_mapk"] = int((up05["mapk_class"] != "").sum())
    N["scan_n_up05_other"] = int((up05["mapk_class"] == "").sum())
    # growth arrest: wells with the largest fall in proliferation genes, and whether they raise CFB
    arrest = W[W["PROLIF_median"] <= -0.5]
    N["arrest_n_wells"] = int(len(arrest))
    N["arrest_n_cfb05"] = int((arrest["CFB_median"] >= 0.5).sum())
    N["arrest_max_cfb"] = float(arrest["CFB_median"].max())
    mapk_prolif = W.loc[W["mapk_class"].isin(["MEK", "pan-RAS(ON)", "SOS1"]), "PROLIF_median"]
    N["mapk_prolif_min"] = float(mapk_prolif.min())
    N["mapk_prolif_max"] = float(mapk_prolif.max())
    wm = W.copy()
    wm["is_mapk"] = (wm["mapk_class"] != "").astype(int)
    wm = wm.reset_index(drop=True)
    wm.index = wm.index.astype(object)
    fit_w = smf.ols("CFB_median ~ PROLIF_median + DUSP6_median", data=wm).fit()
    N["well_ols_dusp6_beta"] = float(fit_w.params["DUSP6_median"])
    N["well_ols_dusp6_p"] = float(fit_w.pvalues["DUSP6_median"])
    N["well_ols_prolif_beta"] = float(fit_w.params["PROLIF_median"])
    N["well_ols_prolif_p"] = float(fit_w.pvalues["PROLIF_median"])
    # (well, line)-level model with cell-line fixed effects
    pair = L[["cell_line_id", "CFB", "DUSP6", "PROLIF"]].copy().reset_index(drop=True)
    pair["cell_line_id"] = pair["cell_line_id"].astype(object)
    pair.index = pair.index.astype(object)
    fit = smf.ols("CFB ~ DUSP6 + PROLIF + C(cell_line_id)", data=pair).fit()
    N["pair_ols_n"] = int(fit.nobs)
    N["pair_ols_dusp6_beta"] = float(fit.params["DUSP6"])
    N["pair_ols_dusp6_p"] = float(fit.pvalues["DUSP6"])
    N["pair_ols_prolif_beta"] = float(fit.params["PROLIF"])
    N["pair_ols_prolif_p"] = float(fit.pvalues["PROLIF"])

    # ------------------------------------------------------------------ class-wide dose table
    foc = W[(W["mapk_class"] != "") | W["cdk46"]].copy()
    foc = foc.sort_values(["mapk_class", "drug", "dose_uM", "plate"])
    foc.to_csv(RES / "tahoe_focus_drugs.tsv", sep="\t", index=False, float_format="%.5g")
    for _, r in foc.iterrows():
        k = r["drug"].split(" (")[0].replace("-", "").replace(" ", "").lower()
        if r["drug"].startswith("Trametinib (DMSO_TF"):
            k = "trametinibsolv"
        if r["drug"] == "Adagrasib":
            continue
        key = f"class_{k}_{r['dose_uM']}_{r['plate']}"
        N[f"{key}_cfb"] = float(r["CFB_median"])
        N[f"{key}_share"] = float(r["CFB_share_up02"])
        N[f"{key}_dusp6"] = float(r["DUSP6_median"])
        N[f"{key}_prolif"] = float(r["PROLIF_median"])
        N[f"{key}_n"] = int(r["n_lines"])
    tr = foc[foc["drug"].str.startswith("Trametinib")]
    N["class_trametinib_all_n_wells"] = int(len(tr))
    N["class_trametinib_all_min"] = float(tr["CFB_median"].min())
    N["class_trametinib_all_max"] = float(tr["CFB_median"].max())
    raf = foc[foc["mapk_class"] == "RAF"]
    N["class_raf_n_wells"] = int(len(raf))
    N["class_raf_min"] = float(raf["CFB_median"].min())
    N["class_raf_max"] = float(raf["CFB_median"].max())
    N["class_raf_min_dusp6"] = float(raf["DUSP6_median"].min())
    erk = foc[foc["mapk_class"] == "ERK"]
    N["class_erk_min_dusp6"] = float(erk["DUSP6_median"].min())
    N["class_erk_max_cfb"] = float(erk["CFB_median"].max())
    cdk = foc[foc["cdk46"].astype(bool) & (foc["drug"] != "palbociclib")]
    N["class_abema_ribo_max_cfb"] = float(cdk["CFB_median"].max())
    for drug, k in [("RMC-6236", "rmc6236"), ("BI-3406", "bi3406"), ("Binimetinib", "binimetinib"),
                    ("Cobimetinib", "cobimetinib"), ("palbociclib", "palbociclib")]:
        x = foc[foc["drug"] == drug]
        N[f"class_{k}_max_cfb"] = float(x["CFB_median"].max())
    (RES / "numbers_tahoe.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
    pd.set_option("display.width", 250)
    pd.set_option("display.max_rows", 200)
    print(per[["cell_name", "Organ", "kras", "dmso_CFB_cp10k", "trametinib_CFB", "cobimetinib_CFB", "adagrasib_0.5_CFB"]].round(2).to_string())
    print(W.head(45)[["rank", "plate", "drug", "dose_uM", "mapk_class", "n_lines", "CFB_median", "DUSP6_median", "PROLIF_median"]].round(2).to_string(index=False))
    print(foc[["plate", "drug", "dose_uM", "mapk_class", "n_lines", "CFB_median", "CFB_share_up02", "DUSP6_median", "PROLIF_median", "rank"]].round(2).to_string(index=False))
    print(json.dumps(N, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
