#!/usr/bin/env python3
"""CPTAC pan-cancer data freeze v1.2 (LinkedOmicsKB release; 10 cohorts): does 3p copy number set CRBN and VHL protein in tumours?

For each cohort: 3p arm CN = median WES log2 copy ratio over 3p protein-coding genes; per-gene protein (log2 reference
intensity, TMT) and RNA (RSEM UQ log2). Within-cohort OLS slopes of protein (and RNA) on 3p arm CN for every 3p gene with
protein measured in >= 50% of tumours, then CRBN and VHL placed in that distribution. Pooled model: protein ~ 3p CN + cohort.
Binary 3p loss for display: arm log2 ratio < -0.15 (loss) vs > -0.05 (neutral or gain); tumours in between are excluded.
ccRCC is reported separately for VHL (biallelic VHL inactivation is the rule there).
Outputs: results/cptac_gene_slopes.tsv, results/numbers_cptac.json, results/cptac_crbn_points.tsv (Fig. S1B); per-tumour tables cptac_3p_status.tsv and
cptac_e3_long.tsv go to DATA/degraders-on-3p/intermediate/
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
os.makedirs(RES, exist_ok=True)
INT = DATA / "degraders-on-3p" / "intermediate"  # per-sample tables (not in the repository)
os.makedirs(INT, exist_ok=True)
DL = DATA / "degraders-on-3p" / "dl" / "cptac"
MAP = DATA / "degraders-on-3p" / "ensg_map.tsv"  # from 01c_ensg_map.py
COH = ["BRCA", "CCRCC", "COAD", "GBM", "HNSCC", "LSCC", "LUAD", "OV", "PDAC", "UCEC"]
SEL = ["CRBN", "VHL", "DCAF1", "DCAF15", "DCAF16", "DCAF11", "KEAP1", "KLHDC2", "FEM1B", "RNF114", "MDM2", "DDB1", "CUL4A",
       "CUL4B", "CUL2", "RBX1", "ELOB", "ELOC", "GSPT1", "BRD4"]
LOSS, NEUT = -0.15, -0.05

m = pd.read_csv(MAP, sep="\t", header=None, names=["ensg", "symbol", "chrom", "start", "end", "type"])
m = m[m.type == "protein_coding"]
CEN3 = 90_900_000
m["arm3p"] = (m.chrom == "chr3") & (m.end < CEN3)
ens2sym = dict(zip(m.ensg, m.symbol))
p3 = set(m.loc[m.arm3p, "symbol"])


def load(path):
    d = pd.read_csv(path, sep="\t", index_col=0)
    d.index = d.index.str.replace(r"\.\d+$", "", regex=True).map(lambda e: ens2sym.get(e))
    d = d[d.index.notna()]
    d = d[~d.index.duplicated()]
    return d


status, long, slopes = [], [], []
for c in COH:
    cnv = load(f"{DL}/{c}/{c}_WES_CNV_gene_ratio_log2.txt")
    prot = load(f"{DL}/{c}/{c}_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt")
    rna = load(f"{DL}/{c}/{c}_RNAseq_gene_RSEM_coding_UQ_1500_log2_Tumor.txt")
    samples = sorted(set(cnv.columns) & set(prot.columns))
    if len(samples) < 20:
        raise RuntimeError(f"{c}: only {len(samples)} samples with CNV and proteomics")
    g3 = [g for g in cnv.index if g in p3]
    arm = cnv.loc[g3, samples].median(axis=0)
    st = pd.DataFrame({"cohort": c, "sample": samples, "cn3p": arm.values})
    st["status"] = np.where(st.cn3p < LOSS, "loss", np.where(st.cn3p > NEUT, "intact", "between"))
    status.append(st)
    for g in SEL:
        if g in prot.index:
            pv = prot.loc[g, samples]
            rv = rna.loc[g].reindex(samples) if g in rna.index else pd.Series(np.nan, index=samples)
            gc = cnv.loc[g, samples] if g in cnv.index else pd.Series(np.nan, index=samples)
            long.append(pd.DataFrame({"cohort": c, "sample": samples, "gene": g, "protein": pv.values,
                                      "rna": rv.values, "gene_cn": gc.values, "cn3p": arm.values}))
    # slopes for every 3p gene with protein in >= 50% of tumours
    P = prot.reindex(index=[g for g in prot.index if g in p3], columns=samples)
    R = rna.reindex(index=P.index, columns=samples)
    x = arm.values
    for g in P.index:
        y = P.loc[g].values.astype(float)
        ok = ~np.isnan(y)
        if ok.sum() < 0.5 * len(samples):
            continue
        b = np.polyfit(x[ok], y[ok], 1)[0]
        yr = R.loc[g].values.astype(float)
        okr = ~np.isnan(yr)
        br = np.polyfit(x[okr], yr[okr], 1)[0] if okr.sum() >= 0.5 * len(samples) else np.nan
        slopes.append({"cohort": c, "gene": g, "n": int(ok.sum()), "slope_protein": b, "slope_rna": br})
    print(c, "samples", len(samples), "3p genes", len(g3), "loss", int((st.status == "loss").sum()),
          "intact", int((st.status == "intact").sum()), flush=True)

status = pd.concat(status)
long = pd.concat(long)
slopes = pd.DataFrame(slopes)
status.to_csv(f"{INT}/cptac_3p_status.tsv", sep="\t", index=False)
long.to_csv(f"{INT}/cptac_e3_long.tsv", sep="\t", index=False)
# CRBN protein and 3p copy ratio per tumor, for Fig. S1B
long.loc[long.gene == "CRBN", ["cohort", "gene", "cn3p", "protein"]].dropna(subset=["protein"]) \
    .to_csv(f"{RES}/cptac_crbn_points.tsv", sep="\t", index=False)
slopes.to_csv(f"{RES}/cptac_gene_slopes.tsv", sep="\t", index=False)

nums = {"cptac_cohorts": COH, "cptac_n_tumours": int(len(status)),
        "cptac_3p_loss_n": int((status.status == "loss").sum()), "cptac_3p_intact_n": int((status.status == "intact").sum()),
        "cptac_loss_threshold_log2": LOSS, "cptac_neutral_threshold_log2": NEUT,
        "cptac_3p_loss_frac_by_cohort": {c: round(float((d.status == "loss").mean()), 3) for c, d in status.groupby("cohort")}}

# pooled within-cohort models
for g in ["CRBN", "VHL", "DCAF1", "DCAF15", "DCAF16", "KEAP1", "KLHDC2", "DDB1"]:
    for excl in ([], ["CCRCC"]):
        d = long[(long.gene == g) & (~long.cohort.isin(excl))].dropna(subset=["protein"]).reset_index(drop=True)
        d.index = d.index.astype(object)
        d["cohort"] = d.cohort.astype(object)
        tag = g + ("_noCCRCC" if excl else "")
        if len(d) < 50:
            continue
        f = smf.ols("protein ~ cn3p + C(cohort)", data=d).fit()
        dd = d.merge(status[["cohort", "sample", "status"]], on=["cohort", "sample"])
        dd = dd[dd.status != "between"].reset_index(drop=True)
        dd.index = dd.index.astype(object)
        dd["loss"] = (dd.status == "loss").astype(float)
        fb = smf.ols("protein ~ loss + C(cohort)", data=dd).fit()
        nums[f"cptac_{tag}_protein_slope_per_log2"] = round(float(f.params["cn3p"]), 3)
        nums[f"cptac_{tag}_protein_slope_p"] = float(f"{f.pvalues['cn3p']:.2e}")
        nums[f"cptac_{tag}_protein_loss_effect_log2"] = round(float(fb.params["loss"]), 3)
        nums[f"cptac_{tag}_protein_loss_effect_ci"] = [round(float(v), 3) for v in fb.conf_int().loc["loss"]]
        nums[f"cptac_{tag}_protein_loss_effect_p"] = float(f"{fb.pvalues['loss']:.2e}")
        nums[f"cptac_{tag}_n"] = int(len(d))
        nums[f"cptac_{tag}_n_binary"] = int(len(dd))
        d2 = d.dropna(subset=["rna"])
        if len(d2) > 50:
            fr = smf.ols("rna ~ cn3p + C(cohort)", data=d2).fit()
            nums[f"cptac_{tag}_rna_slope_per_log2"] = round(float(fr.params["cn3p"]), 3)
            nums[f"cptac_{tag}_rna_slope_p"] = float(f"{fr.pvalues['cn3p']:.2e}")

# percentile of CRBN / VHL protein slope among 3p genes, per cohort (median across cohorts)
pct = {}
for g in ["CRBN", "VHL", "DCAF1"]:
    v = []
    for c, d in slopes.groupby("cohort"):
        if g in set(d.gene):
            s = d.set_index("gene").slope_protein
            v.append(float((s < s[g]).mean()))
    pct[g] = {"median_percentile": round(float(np.median(v)), 3), "n_cohorts": len(v)}
nums["cptac_slope_percentile_among_3p_genes"] = pct
nums["cptac_3p_genes_median_protein_slope"] = round(float(slopes.groupby("cohort").slope_protein.median().median()), 3)
nums["cptac_3p_genes_median_rna_slope"] = round(float(slopes.groupby("cohort").slope_rna.median().median()), 3)
json.dump(nums, open(f"{RES}/numbers_cptac.json", "w"), indent=1)
print(json.dumps(nums, indent=1))
