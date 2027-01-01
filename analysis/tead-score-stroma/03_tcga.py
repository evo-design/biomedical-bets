"""Step 3. TCGA PanCanAtlas: the bulk four-gene score against tumour purity, and the mesothelioma Hippo-alteration test.

Inputs (GDC PanCanAtlas publication files, see fetch_data.sh)
  EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv   batch-corrected RSEM gene expression (genes x aliquots)
  TCGA_mastercalls.abs_tables_JSedit.fixed.txt               ABSOLUTE purity (samples with call status "called")
  merged_sample_quality_annotations.tsv                      cancer type of each patient
  mc3.v0.2.8.PUBLIC.maf.gz                                   somatic mutations (MC3)
  all_thresholded.by_genes_whitelisted.tsv                   GISTIC2 thresholded copy number (-2 = deep deletion)

Rules
  Primary tumours only (sample type 01). Expression is clipped at 0 and transformed to log2(1 + x); aliquots of the
  same sample are averaged. The four-gene score is the mean of log2(1 + x) over CCN1 (CYR61), CCN2 (CTGF), ANKRD1 and
  AMOTL2. Spearman correlations with purity are computed per cancer type with at least 30 tumours that have purity.
  In mesothelioma, a tumour is NF2/LATS-altered if MC3 lists a protein-altering mutation in NF2, LATS1 or LATS2 that
  passes all MC3 filters (FILTER = PASS) or GISTIC2 calls a deep deletion (-2) of any of them. Tumours with no MC3
  call at all (unknown mutation status) count as unaltered unless deleted; a sensitivity test leaves them out.

Outputs (results/)
  tcga_purity_by_type.tsv     per cancer type: n and Spearman rho with purity for the score, its genes and controls
  tcga_brca_samples.tsv       BRCA primary tumours: purity, four-gene score, stromal mean
  tcga_meso_samples.tsv       MESO primary tumours: purity, four-gene score, alteration status and events
  tcga_meso_test.tsv          MESO medians, Mann-Whitney P and the purity-adjusted rank regression
"""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from statsmodels.regression.linear_model import OLS
from statsmodels.tools.tools import add_constant
from scipy.stats import mannwhitneyu, spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "tead-score-stroma"
DL = DATA / SLUG / "dl" / "tcga"
RES = Path(__file__).resolve().parent / "results"
RES.mkdir(exist_ok=True)

FOUR = ["CCN1", "CCN2", "ANKRD1", "AMOTL2"]
STROMA = ["COL1A1", "COL1A2", "DCN", "LUM"]
ENTREZ = {"CYR61|3491": "CCN1", "CTGF|1490": "CCN2", "ANKRD1|27063": "ANKRD1", "AMOTL2|51421": "AMOTL2",
          "ITGA3|3675": "ITGA3", "EPCAM|4072": "EPCAM", "COL1A1|1277": "COL1A1", "COL1A2|1278": "COL1A2",
          "DCN|1634": "DCN", "LUM|4060": "LUM"}
HIPPO = ["NF2", "LATS1", "LATS2"]
PROTEIN_ALTERING = {"Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del",
                    "In_Frame_Ins", "Splice_Site", "Nonstop_Mutation", "Translation_Start_Site"}

# ------------------------------------------------------------------ expression rows for the genes above
rows = {}
with open(DL / "EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv") as fh:
    header = [h.strip('"') for h in fh.readline().rstrip("\n").split("\t")]
    for line in fh:
        key = line[:line.index("\t")].strip('"')
        if key in ENTREZ:
            vals = line.rstrip("\n").split("\t")[1:]
            rows[ENTREZ[key]] = pd.to_numeric(pd.Series(vals), errors="coerce").values
missing = set(ENTREZ.values()) - set(rows)
if missing:
    raise KeyError(f"genes not found in the EB++ matrix: {sorted(missing)}")
ex = pd.DataFrame(rows, index=header[1:])
ex = np.log2(1 + ex.clip(lower=0))
# Cancer type of each RNA-seq aliquot, from the aliquot's own row in the PanCanAtlas sample annotation. Aliquots of the
# FFPE pilot project (label FPPP) and aliquots without a row are dropped.
qa = pd.read_csv(DL / "merged_sample_quality_annotations.tsv", sep="\t",
                 usecols=["aliquot_barcode", "cancer type", "platform"])
qa = qa[qa.platform.str.contains("RNASeqV2", na=False)][["aliquot_barcode", "cancer type"]].drop_duplicates()
if qa.aliquot_barcode.duplicated().any():
    raise ValueError("RNA-seq aliquots with more than one cancer type label")
ex["cancer_type"] = ex.index.map(qa.set_index("aliquot_barcode")["cancer type"])
ex["sample"] = ex.index.str[:15]
ex = ex[ex["sample"].str[13:15] == "01"]
n_no_type = int(ex.cancer_type.isna().sum())
n_fppp = int((ex.cancer_type == "FPPP").sum())
print(f"primary-tumour aliquots {len(ex)}: without an annotation row {n_no_type}, FFPE pilot {n_fppp} (dropped)",
      flush=True)
ex = ex[ex.cancer_type.notna() & (ex.cancer_type != "FPPP")]
if ex.groupby("sample").cancer_type.nunique().max() > 1:
    raise ValueError("aliquots of one sample carry different cancer types")
n_aliquots = len(ex)
ex = ex.groupby(["sample", "cancer_type"]).mean().reset_index(level="cancer_type")
print(f"primary-tumour aliquots kept {n_aliquots}, samples {len(ex)}", flush=True)
ex["four"] = ex[FOUR].mean(axis=1)
ex["stroma"] = ex[STROMA].mean(axis=1)
ex["no_ccn"] = ex[["ANKRD1", "AMOTL2"]].mean(axis=1)

# ------------------------------------------------------------------ purity
ab = pd.read_csv(DL / "TCGA_mastercalls.abs_tables_JSedit.fixed.txt", sep="\t")
ab = ab[ab["call status"] == "called"]
pur = ab.groupby(ab["array"].str[:15])["purity"].mean()
ex["purity"] = ex.index.map(pur)

# ------------------------------------------------------------------ per-type correlations with purity
cols = ["four"] + FOUR + ["no_ccn", "ITGA3", "EPCAM", "COL1A1", "stroma"]
out = []
for t, g in ex.dropna(subset=["purity"]).groupby("cancer_type"):
    if len(g) < 30:
        continue
    row = {"cancer_type": t, "n": len(g)}
    for c in cols:
        row[f"rho_{c}"] = spearmanr(g[c], g.purity).statistic
    row["rho_four_vs_stroma"] = spearmanr(g["four"], g["stroma"]).statistic
    out.append(row)
by = pd.DataFrame(out).sort_values("rho_four").reset_index(drop=True)
by.to_csv(RES / "tcga_purity_by_type.tsv", sep="\t", index=False, float_format="%.6f")
print(by[["cancer_type", "n", "rho_four", "rho_COL1A1", "rho_stroma"]].to_string(), flush=True)

brca = ex[(ex.cancer_type == "BRCA")].dropna(subset=["purity"])
brca[["purity", "four", "stroma"] + FOUR].sort_index().to_csv(RES / "tcga_brca_samples.tsv", sep="\t",
                                                              float_format="%.6f")

# ------------------------------------------------------------------ mesothelioma: NF2/LATS1/LATS2 alterations
meso = ex[ex.cancer_type == "MESO"].copy()
events = []
mc3_samples = set()   # tumours with any MC3 call; tumours absent from MC3 have unknown mutation status
usecols = ["Hugo_Symbol", "Variant_Classification", "Tumor_Sample_Barcode", "FILTER"]
with gzip.open(DL / "mc3.v0.2.8.PUBLIC.maf.gz", "rt") as fh:
    for ch in pd.read_csv(fh, sep="\t", usecols=usecols, chunksize=500_000, dtype=str):
        mc3_samples.update(ch.Tumor_Sample_Barcode.str[:15])
        ch = ch[ch.Hugo_Symbol.isin(HIPPO) & ch.Variant_Classification.isin(PROTEIN_ALTERING) & (ch.FILTER == "PASS")]
        for _, r in ch.iterrows():
            events.append((r.Tumor_Sample_Barcode[:15], r.Hugo_Symbol, "mutation"))
with open(DL / "all_thresholded.by_genes_whitelisted.tsv") as fh:
    cn_header = fh.readline().rstrip("\n").split("\t")
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if f[0] in HIPPO:
            for bc, v in zip(cn_header[3:], f[3:]):
                if v.strip() == "-2":
                    events.append((bc[:15], f[0], "deep deletion"))
ev = pd.DataFrame(events, columns=["sample", "gene", "event"]).drop_duplicates().sort_values(["sample", "gene", "event"])
ev_meso = ev[ev["sample"].isin(meso.index)]
meso["altered"] = meso.index.isin(ev_meso["sample"]).astype(int)
meso["events"] = meso.index.map(ev_meso.assign(e=ev_meso.gene + " " + ev_meso.event).groupby("sample").e
                                .apply(lambda s: "; ".join(s))).fillna("")
meso[["purity", "four", "altered", "events"] + FOUR].sort_index().to_csv(RES / "tcga_meso_samples.tsv", sep="\t",
                                                                         float_format="%.6f")
alt, wt = meso[meso.altered == 1], meso[meso.altered == 0]
mw = mannwhitneyu(alt.four, wt.four)
k = meso.dropna(subset=["purity"]).copy()
k = k.reset_index(drop=True)
X = add_constant(pd.DataFrame({"altered": k.altered.astype(float), "purity_rank": k.purity.rank()}))
fit = OLS(k.four.rank(), X).fit(cov_type="HC3")
# sensitivity: tumours without any MC3 call count as unaltered above unless deleted; leave them out here
in_mc3 = meso.index.isin(mc3_samples)
m3 = meso[in_mc3]
mw3 = mannwhitneyu(m3[m3.altered == 1].four, m3[m3.altered == 0].four)
test = pd.DataFrame([
    ["n_tumours", len(meso)], ["n_altered", int(meso.altered.sum())],
    ["n_with_purity", len(k)], ["n_altered_with_purity", int(k.altered.sum())],
    ["median_four_altered", alt.four.median()], ["median_four_other", wt.four.median()],
    ["mannwhitney_p", mw.pvalue],
    ["median_purity_altered", k[k.altered == 1].purity.median()], ["median_purity_other", k[k.altered == 0].purity.median()],
    ["rank_coef_altered", fit.params["altered"]], ["rank_coef_altered_lo", fit.conf_int().loc["altered", 0]],
    ["rank_coef_altered_hi", fit.conf_int().loc["altered", 1]], ["rank_coef_altered_p", fit.pvalues["altered"]],
    ["rank_coef_purity", fit.params["purity_rank"]], ["rank_coef_purity_p", fit.pvalues["purity_rank"]],
    ["rho_four_purity_meso", spearmanr(k.four, k.purity).statistic],
    ["n_mutation_only", int(meso.events.str.contains("mutation").sum())],
    ["n_deep_deletion", int(meso.events.str.contains("deep deletion").sum())],
    ["n_without_mc3_calls", int((~in_mc3).sum())],
    ["n_without_mc3_calls_with_purity", int((~in_mc3 & meso.purity.notna().values).sum())],
    ["n_with_mc3_calls_altered", int(m3.altered.sum())],
    ["mannwhitney_p_with_mc3_calls", mw3.pvalue],
], columns=["quantity", "value"])
test.to_csv(RES / "tcga_meso_test.tsv", sep="\t", index=False, float_format="%.6g")
print(test.to_string(), flush=True)
