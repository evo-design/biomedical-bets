#!/usr/bin/env python3
"""Score every sample and compare tumours with normal tissue and normal cell states.

Reads derived/expr.parquet and derived/samples.parquet (01_expression.py), results/gene_map.tsv and
normal_panel_studies.tsv. A score is the mean log2(TPM + 1) of a gene set, each gene counted once.

Writes to results/:
  paired_pairs.tsv        one row per tumour / adjacent-normal pair: differences for every score
  paired_by_type.tsv      per score and tumour type with >= 10 pairs: median difference, fold, Wilcoxon P
  paired_summary.tsv      per score: number of types at >= 2-fold, > 1, < 1, median fold across types
  offset_sensitivity.tsv  the paired ATF4-target result with log2(TPM + offset) for offsets 1, 0.1, and 0.01
  paired_pergene.tsv      per tumour type and ATF4-target gene: median paired log2 fold change
  references.tsv          tumour median over unpaired normal references (TCGA adjacent, Human Protein Atlas surgical
                          tissue, GTEx lowest-ischaemia quartile, all GTEx), per tumour type
  reference_summary.tsv   per reference: types at >= 2-fold, median fold
  tumour_medians.tsv      median score of all primary tumours in each of 22 carcinoma types
  states.tsv              85 normal states: median score and the fraction of tumour types whose median it reaches
  ischaemia.tsv           Spearman correlation of the score with GTEx ischaemic time within tissue sites (SMTSD)
  hpa_tissue_states.tsv   the Human Protein Atlas surgical runs scored tissue by tissue with the normal-state rules
  sample_counts.tsv       samples used at each stage
"""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, wilcoxon

from common import (CARC, DERIVED, GENESETS, GTEX_MAP, HERE, HPA_MAP, MIN_GTEX_STATE, MIN_ISCH_N, MIN_PAIRS, MIN_READS,
                    MIN_SRA_STATE, RESULTS)

# display names and kinds of the normal states that the figures label
STATE_LABELS = {
    "SRA: crypt_organoid": "Intestinal crypt organoids", "SRA: hepatocyte_culture": "Hepatocytes, long-term culture",
    "GTEx: Cells - Cultured fibroblasts": "Cultured fibroblasts", "SRA: activated_T": "Activated T cells",
    "SRA: senescence": "Senescent cells", "SRA: lung_alveolar": "Alveolar epithelial cells, sorted or cultured",
    "SRA: benign_tumour": "Parathyroid adenoma cells", "GTEx: Cells - EBV-transformed lymphocytes":
    "EBV-transformed lymphocytes", "SRA: cardiomyocyte": "iPSC-derived cardiomyocytes",
    "SRA: ifn": "Interferon-stimulated cells", "SRA: fetal_lung": "Fetal lung and lung organoids",
    "GTEx: Thyroid": "Thyroid", "GTEx: Skin - Not Sun Exposed (Suprapubic)": "Skin, suprapubic",
    "GTEx: Lung": "Lung", "GTEx: Skin - Sun Exposed (Lower leg)": "Skin, lower leg", "GTEx: Adipose - Visceral (Omentum)": "Visceral adipose",
    "SRA: wound": "Wounds", "GTEx: Liver": "Liver", "SRA: immune_stimulated": "Stimulated immune cells",
    "SRA: hspc": "Haematopoietic progenitors", "SRA: activated_B": "Activated B cells",
}


def score_table(expr, gm):
    sets = {k: sorted(set(v["gene_id"])) for k, v in gm[gm["gene_id"] != ""].groupby("set")}
    atf3 = gm.loc[(gm["set"] == "ISR10") & (gm["symbol"] == "ATF3"), "gene_id"].iloc[0]
    sets["ISR10_noATF3"] = [g for g in sets["ISR10"] if g != atf3]
    lg = np.log2(expr[sorted(set(g for v in sets.values() for g in v))] + 1.0)
    sc = expr[["source", "project", "external_id"]].copy()
    for k, ids in sets.items():
        sc[k] = lg[ids].mean(axis=1)
    return sc, sets


def tcga_samples(md):
    t = md[md["source"] == "tcga"].copy()
    t["kind"] = np.where(t["sample_type"] == "Primary Tumor", "tumour",
                         np.where(t["sample_type"] == "Solid Tissue Normal", "normal", "other"))
    t = t[t["kind"] != "other"]
    t["vial"] = t["barcode"].str[15]
    t["case"] = t["barcode"].str[:12]
    # one sample per case and kind: vial A first, then the deepest library
    t = t.sort_values(["case_id", "kind", "vial", "n_input_reads", "external_id"],
                      ascending=[True, True, True, False, True])
    return t.drop_duplicates(["case_id", "kind"], keep="first")


def normal_states(md, panel):
    g = md[md["source"] == "gtex"].copy()
    g["state"] = "GTEx: " + g["SMTSD"]
    g["excluded"] = np.where(g["SMTSD"].str.contains("Leukemia cell line", case=False), "cancer cell line (K562)", "")
    s = md[md["source"] == "sra"].merge(panel.rename(columns={"study": "project"}), on="project", how="left")
    if s["subclass"].isna().any():
        raise RuntimeError("SRA samples outside the panel study list")
    s["state"] = "SRA: " + s["subclass"]
    txt = s["sample_attributes"].fillna("") + " " + s["sample_title"].fillna("")
    s["excluded"] = ""
    s.loc[s["project"] == "SRP061639", "excluded"] = "cancer cell line (Jurkat)"
    s.loc[txt.str.contains(r"\ba549\b", case=False, regex=True), "excluded"] = "cancer cell line (A549)"
    s.loc[s["project"] == "SRP134192", "excluded"] = "immortalised line (hTERT)"
    n = pd.concat([g, s], ignore_index=True)
    n.loc[(n["excluded"] == "") & (n["n_input_reads"] < MIN_READS), "excluded"] = "< 2 M input reads"
    return n


def wilcoxon_p(d):
    return float(wilcoxon(d).pvalue)


def main():
    expr = pd.read_parquet(DERIVED / "expr.parquet")
    md = pd.read_parquet(DERIVED / "samples.parquet")
    gm = pd.read_csv(RESULTS / "gene_map.tsv", sep="\t", keep_default_na=False)
    panel = pd.read_csv(HERE / "normal_panel_studies.tsv", sep="\t")
    sc, sets = score_table(expr, gm)
    scores = ["ISR10", "ISR10_noATF3"] + list(GENESETS) + ["PROLIF"]
    counts = []

    # ---------------- TCGA: one tumour and one normal per case, carcinoma projects only
    t = tcga_samples(md)
    t = t[t["project"].isin(CARC)].merge(sc, on=["source", "project", "external_id"], how="inner")
    tum, nor = t[t["kind"] == "tumour"], t[t["kind"] == "normal"]
    counts += [("TCGA primary carcinomas (one per case)", len(tum)), ("TCGA adjacent normal (one per case)", len(nor))]
    pairs = tum.merge(nor, on=["project", "case"], suffixes=("_t", "_n"))
    pp = pairs[["project", "case", "external_id_t", "external_id_n"]].copy()
    for k in scores:
        pp["d_" + k] = pairs[k + "_t"] - pairs[k + "_n"]
    npair = pp.groupby("project").size()
    keep_types = sorted(npair[npair >= MIN_PAIRS].index)
    pp = pp[pp["project"].isin(keep_types)].sort_values(["project", "case"]).reset_index(drop=True)
    pp.to_csv(RESULTS / "paired_pairs.tsv", sep="\t", index=False, float_format="%.6g")
    counts += [("tumour types with >= 10 pairs", len(keep_types)), ("pairs in those types", len(pp))]

    rows = []
    for k in scores:
        for P, d in pp.groupby("project"):
            x = d["d_" + k].to_numpy()
            rows.append((k, P, len(x), float(np.median(x)), float(2 ** np.median(x)), float(np.mean(x > 0)),
                         float(np.mean(x >= 1)), float(np.quantile(x, 0.25)), float(np.quantile(x, 0.75)), wilcoxon_p(x)))
    bt = pd.DataFrame(rows, columns=["score", "project", "n_pairs", "median_d", "fold", "frac_tumour_higher",
                                     "frac_ge2fold", "q25_d", "q75_d", "wilcoxon_p"])
    bt.sort_values(["score", "project"]).to_csv(RESULTS / "paired_by_type.tsv", sep="\t", index=False, float_format="%.6g")

    srows = []
    for k in scores:
        b = bt[bt["score"] == k]
        imin, imax = b["fold"].idxmin(), b["fold"].idxmax()
        srows.append(dict(score=k, n_types=len(b), n_ge2=int((b["fold"] >= 2).sum()), n_ge1_5=int((b["fold"] >= 1.5).sum()),
                          n_gt1=int((b["fold"] > 1).sum()), n_lt1=int((b["fold"] < 1).sum()),
                          n_median_d_ge1=int((b["median_d"] >= 1).sum()),
                          n_up_p05=int(((b["fold"] > 1) & (b["wilcoxon_p"] < 0.05)).sum()),
                          n_down_p05=int(((b["fold"] < 1) & (b["wilcoxon_p"] < 0.05)).sum()),
                          median_fold=float(b["fold"].median()), min_fold=float(b.at[imin, "fold"]),
                          min_type=b.at[imin, "project"], max_fold=float(b.at[imax, "fold"]), max_type=b.at[imax, "project"],
                          n_genes=len(sets[k])))
    pd.DataFrame(srows).to_csv(RESULTS / "paired_summary.tsv", sep="\t", index=False, float_format="%.6g")

    # sensitivity of the paired ATF4-target result to the pseudocount: the score recomputed as the mean
    # log2(TPM + offset) for offsets 1 (the main analysis), 0.1, and 0.01, with the same pairs and types
    isr_ids = sets["ISR10"]
    et = expr[expr["source"] == "tcga"].set_index("external_id")[isr_ids]
    pk = pairs[pairs["project"].isin(keep_types)]
    orows = []
    for off in (1.0, 0.1, 0.01):
        so = np.log2(et + off).mean(axis=1)
        d = so.loc[pk["external_id_t"]].to_numpy() - so.loc[pk["external_id_n"]].to_numpy()
        f = 2 ** pd.Series(d).groupby(pk["project"].to_numpy()).median()
        orows.append(dict(offset=off, n_types=len(f), median_fold=float(f.median()), n_ge2=int((f >= 2).sum()),
                          n_lt1=int((f < 1).sum()), types_ge2=",".join(sorted(f.index[f >= 2])),
                          types_lt1=",".join(sorted(f.index[f < 1]))))
    pd.DataFrame(orows).to_csv(RESULTS / "offset_sensitivity.tsv", sep="\t", index=False, float_format="%.6g")

    # per-gene paired log2 fold changes for the ten ATF4 targets
    isr = gm[gm["set"] == "ISR10"][["symbol", "gene_id"]]
    lt = np.log2(expr[expr["source"] == "tcga"].set_index("external_id")[isr["gene_id"].tolist()] + 1.0)
    pg = []
    for P, d in pairs[pairs["project"].isin(keep_types)].groupby("project"):
        diff = lt.loc[d["external_id_t"]].to_numpy() - lt.loc[d["external_id_n"]].to_numpy()
        for j, sym in enumerate(isr["symbol"]):
            pg.append((P, sym, float(np.median(diff[:, j]))))
    pd.DataFrame(pg, columns=["project", "gene", "median_log2fc"]).sort_values(["project", "gene"]).to_csv(
        RESULTS / "paired_pergene.tsv", sep="\t", index=False, float_format="%.6g")

    # ---------------- tumour medians and normal states
    tmed = tum.groupby("project").agg(n=("ISR10", "size"), tumour_median=("ISR10", "median"),
                                      tumour_median_noATF3=("ISR10_noATF3", "median")).reset_index()
    tmed.to_csv(RESULTS / "tumour_medians.tsv", sep="\t", index=False, float_format="%.6g")
    nst = normal_states(md, panel).merge(sc, on=["source", "project", "external_id"], how="inner")
    counts += [("GTEx samples", int((nst["source"] == "gtex").sum())), ("SRA samples", int((nst["source"] == "sra").sum())),
               ("SRA studies", int(nst.loc[nst["source"] == "sra", "project"].nunique()))]
    counts += [("normal-panel samples (GTEx + SRA)", len(nst)), ("excluded (lines, < 2 M reads)", int((nst["excluded"] != "").sum()))]
    nst = nst[nst["excluded"] == ""]
    nn = nst.groupby("state").size()
    ok = [s for s, n in nn.items() if n >= (MIN_GTEX_STATE if s.startswith("GTEx") else MIN_SRA_STATE)]
    nst = nst[nst["state"].isin(ok)]
    tv = tmed["tumour_median"].to_numpy()
    st = nst.groupby("state").agg(n=("ISR10", "size"), median=("ISR10", "median")).reset_index()
    st["frac_types_reached"] = [float(np.mean(m >= tv)) for m in st["median"]]
    st["n_types_reached"] = [int(np.sum(m >= tv)) for m in st["median"]]
    st["source"] = np.where(st["state"].str.startswith("GTEx"), "GTEx", "SRA")
    st["kind"] = np.where(st["state"].str.startswith("GTEx: Cells -"), "GTEx cultured cells",
                          np.where(st["source"] == "GTEx", "GTEx tissue", "SRA panel"))
    note = panel.groupby("subclass")["note"].apply(lambda x: "; ".join(x)).to_dict()
    st["studies"] = [note.get(s.replace("SRA: ", ""), "") for s in st["state"]]
    st["label"] = [STATE_LABELS.get(s, s.split(": ", 1)[1]) for s in st["state"]]
    st = st.sort_values(["frac_types_reached", "median"], ascending=False).reset_index(drop=True)
    st.to_csv(RESULTS / "states.tsv", sep="\t", index=False, float_format="%.6g")
    # Human Protein Atlas surgical tissues (ERP003613) enter the panel as one pooled state; the same runs scored tissue
    # by tissue, with the state rules (run medians, at least MIN_SRA_STATE runs), for comparison with the GTEx tissues
    hpa = nst[nst["project"] == "ERP003613"].copy()
    hpa["tissue"] = hpa["sample_title"].str.replace("E-MTAB-1733:", "", regex=False).str.split("_").str[0]
    ht = hpa.groupby("tissue").agg(n=("ISR10", "size"), median=("ISR10", "median")).reset_index()
    ht = ht[ht["n"] >= MIN_SRA_STATE].copy()
    ht["n_types_reached"] = [int(np.sum(m >= tv)) for m in ht["median"]]
    ht["frac_types_reached"] = [float(np.mean(m >= tv)) for m in ht["median"]]
    ht.sort_values(["frac_types_reached", "median"], ascending=False).to_csv(
        RESULTS / "hpa_tissue_states.tsv", sep="\t", index=False, float_format="%.6g")
    counts += [("normal states", len(st)), ("normal samples in those states", int(st["n"].sum())),
               ("SRA studies in those states", int(nst.loc[nst["source"] == "sra", "project"].nunique())),
               ("SRA runs in those states", int((nst["source"] == "sra").sum()))]

    # ---------------- unpaired references
    ref = []
    for k in ("ISR10", "ISR10_noATF3"):
        tm = tum.groupby("project")[k].median()
        adj = nor.groupby("project")[k].agg(["median", "size"])
        for P, r in adj.iterrows():
            ref.append((k, "TCGA adjacent (unpaired)", P, P, int(r["size"]), tm[P], r["median"]))
        hp = nst[nst["project"] == "ERP003613"].copy()
        hp["tissue"] = hp["sample_title"].str.replace("E-MTAB-1733:", "", regex=False).str.split("_").str[0]
        hs = hp.groupby(["tissue", "sample_acc"])[k].mean().groupby("tissue").agg(["median", "size"])
        for tis, r in hs.iterrows():
            for P in HPA_MAP.get(tis, []):
                ref.append((k, "Human Protein Atlas surgical", tis, P, int(r["size"]), tm[P], r["median"]))
        gg = nst[nst["source"] == "gtex"].copy()
        gg["isch"] = pd.to_numeric(gg["SMTSISCH"], errors="coerce")
        gg = gg.dropna(subset=["isch"])
        for tis, Ps in GTEX_MAP.items():
            d = gg[gg["SMTSD"] == tis]
            q = float(np.quantile(d["isch"], 0.25))
            lo = d[d["isch"] <= q]
            for P in Ps:
                ref.append((k, "GTEx lowest-ischaemia quartile", tis, P, len(lo), tm[P], float(lo[k].median())))
                ref.append((k, "GTEx all", tis, P, len(d), tm[P], float(d[k].median())))
    ref = pd.DataFrame(ref, columns=["score", "reference", "ref_tissue", "project", "n_ref", "tumour_median", "ref_median"])
    ref["fold"] = 2 ** (ref["tumour_median"] - ref["ref_median"])
    ref.sort_values(["score", "reference", "project"]).to_csv(RESULTS / "references.tsv", sep="\t", index=False,
                                                                float_format="%.6g")
    rs = ref.groupby(["score", "reference"]).agg(n_types=("fold", "size"), n_ge2=("fold", lambda x: int((x >= 2).sum())),
                                                 n_gt1=("fold", lambda x: int((x > 1).sum())),
                                                 n_lt1=("fold", lambda x: int((x < 1).sum())),
                                                 median_fold=("fold", "median"), min_fold=("fold", "min"),
                                                 max_fold=("fold", "max")).reset_index()
    rs.to_csv(RESULTS / "reference_summary.tsv", sep="\t", index=False, float_format="%.6g")

    # ---------------- ischaemic time (GTEx), within tissue sites (SMTSD), with and without the cultured-cell sites
    gg = nst[nst["source"] == "gtex"].copy()
    gg["isch"] = pd.to_numeric(gg["SMTSISCH"], errors="coerce")
    gg = gg.dropna(subset=["isch"])
    irows = []
    for incl, d0 in (("with cultured cells", gg), ("tissue only", gg[~gg["SMTSD"].str.startswith("Cells -")])):
        for tis, d in d0.groupby("SMTSD"):
            if len(d) < MIN_ISCH_N:
                continue
            irows.append((incl, tis, len(d), float(spearmanr(d["isch"], d["ISR10"]).statistic)))
    pd.DataFrame(irows, columns=["samples", "tissue", "n", "rho"]).sort_values(["samples", "tissue"]).to_csv(
        RESULTS / "ischaemia.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(counts, columns=["stage", "n"]).to_csv(RESULTS / "sample_counts.tsv", sep="\t", index=False)
    for c in counts:
        print(c)
    print(pd.DataFrame(srows)[["score", "n_types", "n_ge2", "n_lt1", "median_fold", "min_fold", "max_fold"]])
    print(rs)


if __name__ == "__main__":
    main()
