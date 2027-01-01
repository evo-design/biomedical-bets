"""Step 2. Matched bulk and single-cell comparison in the Wu et al. 2021 breast tumours (GEO GSE176078).

For each tumour, single-cell counts are summed over malignant cells (author label "Cancer Epithelial") and over all
other cells (nonmalignant: fibroblasts, endothelium, perivascular-like cells, immune cells and normal epithelium).
A score is the mean over its genes of log2(1 + counts per million), where the denominator is the summed count of all
genes in that compartment (single cell) or sample (bulk). Tumours with at least 30 malignant and 30 nonmalignant
cells and a bulk RNA-seq sample are compared. For each score, the Spearman correlation of the bulk score with the
malignant-cell score and with the nonmalignant-cell score is computed, and the difference (nonmalignant minus
malignant) gets a 95% percentile interval from 6,000 bootstrap resamples of tumours.

Outputs (results/)
  wu_celltype_totals.tsv      atlas-wide counts per author cell type (all 100,064 cells), with counts per million
  wu_pseudobulk.tsv           per tumour and compartment: cells and summed counts
  wu_tumour_scores.tsv        per matched tumour: bulk, malignant and nonmalignant scores, cell fractions, shares
  wu_correlations.tsv         per score (four-gene, leave-outs, control genes): correlations, difference, interval
  wu_split_half.tsv           split-half reliability of the malignant and nonmalignant four-gene scores
"""
import gzip
import io
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "tead-score-stroma"
INT = DATA / SLUG / "intermediate"
BULK = DATA / SLUG / "dl" / "geo" / "GSE176078_Wu_etal_2021_bulkRNAseq_raw_counts.txt.gz"
RES = Path(__file__).resolve().parent / "results"
RES.mkdir(exist_ok=True)

FOUR = ["CCN1", "CCN2", "ANKRD1", "AMOTL2"]
CONTROLS = ["ITGA3", "ERBB2", "ESR1", "COL1A1", "DCN"]
GENES = FOUR + CONTROLS
MIN_CELLS = 30
N_BOOT = 6000
N_SPLIT = 1000
SEED = 20261224
SCORES = ([("four", FOUR)] + [(f"without_{g}", [x for x in FOUR if x != g]) for g in FOUR]
          + [("ANKRD1_AMOTL2", ["ANKRD1", "AMOTL2"]), ("CCN1_CCN2", ["CCN1", "CCN2"])]
          + [(g, [g]) for g in CONTROLS])


def score(cpm, genes):
    return np.log2(1 + cpm[genes]).mean(axis=1)


def rowwise_spearman(x, y):
    """Spearman correlation of each row of x with the same row of y (average ranks for ties; NaN if a row is constant)."""
    rx = rankdata(x, axis=1)
    ry = rankdata(y, axis=1)
    rx = rx - rx.mean(axis=1, keepdims=True)
    ry = ry - ry.mean(axis=1, keepdims=True)
    den = np.sqrt((rx ** 2).sum(axis=1) * (ry ** 2).sum(axis=1))
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(den > 0, (rx * ry).sum(axis=1) / den, np.nan)


cell = pd.read_csv(INT / "wu_cells.tsv.gz", sep="\t", index_col=0)
cell["malignant"] = cell.celltype_major.eq("Cancer Epithelial")

# ------------------------------------------------------------------ atlas-wide totals per cell type
bytype = cell.groupby("celltype_major")[GENES + ["total"]].sum()
bytype.insert(0, "n_cells", cell.groupby("celltype_major").size())
for g in GENES:
    bytype[f"cpm_{g}"] = 1e6 * bytype[g] / bytype["total"]
    bytype[f"share_{g}"] = bytype[g] / bytype[g].sum()
bytype["share_cells"] = bytype.n_cells / bytype.n_cells.sum()
bytype["share_total"] = bytype.total / bytype.total.sum()
bytype.sort_index().to_csv(RES / "wu_celltype_totals.tsv", sep="\t", float_format="%.6g")

# ------------------------------------------------------------------ per-tumour pseudobulks
pb = cell.groupby(["patient", "malignant"])[GENES + ["total"]].sum()
pb.insert(0, "n_cells", cell.groupby(["patient", "malignant"]).size())
pb.reset_index().assign(compartment=lambda d: np.where(d.malignant, "malignant", "nonmalignant")) \
  .drop(columns="malignant").sort_values(["patient", "compartment"]) \
  .to_csv(RES / "wu_pseudobulk.tsv", sep="\t", index=False)
mal = pb.xs(True, level="malignant")
rest = pb.xs(False, level="malignant")
both = sorted(set(mal.index) & set(rest.index))
eligible = [p for p in both if mal.loc[p, "n_cells"] >= MIN_CELLS and rest.loc[p, "n_cells"] >= MIN_CELLS]
print("tumours in atlas", cell.patient.nunique(), "with >=30 malignant and >=30 other cells", len(eligible), flush=True)

# ------------------------------------------------------------------ bulk RNA-seq raw counts
raw = BULK.read_bytes()
try:
    with tarfile.open(fileobj=io.BytesIO(raw)) as t:
        members = [m for m in t.getmembers() if m.isfile()]
        if len(members) != 1:
            raise ValueError(f"expected one file in {BULK.name}, found {len(members)}")
        bulk = pd.read_table(t.extractfile(members[0]), index_col=0)
except tarfile.ReadError:
    bulk = pd.read_table(io.BytesIO(gzip.decompress(raw)), index_col=0)
bulk = bulk.rename(index={"CYR61": "CCN1", "CTGF": "CCN2"})
if bulk.index.duplicated().any():
    raise ValueError("duplicated gene symbols in the bulk matrix")
print("bulk matrix", bulk.shape, "samples", list(bulk.columns), flush=True)
bulk_cpm = 1e6 * bulk / bulk.sum()
# Bulk samples are named by tumour (for example CID3586 or CID4290A); match exactly.
matched = [p for p in eligible if p in bulk.columns]
unmatched = [p for p in eligible if p not in bulk.columns]
print("matched to bulk", len(matched), "eligible without bulk", unmatched, flush=True)
P = matched

mc = 1e6 * mal.loc[P, GENES].div(mal.loc[P, "total"], axis=0)
rc = 1e6 * rest.loc[P, GENES].div(rest.loc[P, "total"], axis=0)
bc = bulk_cpm.loc[GENES, P].T

# ------------------------------------------------------------------ correlations and bootstrap intervals
rng = np.random.default_rng(SEED)
boot_idx = rng.integers(0, len(P), size=(N_BOOT, len(P)))
rows = []
for name, genes in SCORES:
    b, m, r = score(bc, genes).values, score(mc, genes).values, score(rc, genes).values
    rm, pm = spearmanr(b, m)
    rr, pr = spearmanr(b, r)
    if abs(rowwise_spearman(b[None], m[None])[0] - rm) > 1e-9 or abs(rowwise_spearman(b[None], r[None])[0] - rr) > 1e-9:
        raise AssertionError("vectorized Spearman differs from scipy")
    diffs = rowwise_spearman(b[boot_idx], r[boot_idx]) - rowwise_spearman(b[boot_idx], m[boot_idx])
    diffs = diffs[np.isfinite(diffs)]
    rows.append({"score": name, "genes": "+".join(genes), "n": len(P), "rho_bulk_malignant": rm, "p_bulk_malignant": pm,
                 "rho_bulk_nonmalignant": rr, "p_bulk_nonmalignant": pr, "diff": rr - rm,
                 "boot_lo": np.quantile(diffs, 0.025), "boot_hi": np.quantile(diffs, 0.975), "boot_valid": len(diffs),
                 "rho_malignant_nonmalignant": spearmanr(m, r).statistic})
cor = pd.DataFrame(rows)
cor.to_csv(RES / "wu_correlations.tsv", sep="\t", index=False, float_format="%.6g")
print(cor[["score", "rho_bulk_malignant", "rho_bulk_nonmalignant", "diff", "boot_lo", "boot_hi"]].to_string(), flush=True)

# ------------------------------------------------------------------ per-tumour table
cm = cell[cell.patient.isin(P)]
frac = cm.groupby("patient").celltype_major.value_counts(normalize=True).unstack(fill_value=0)
ccn2 = cm.groupby(["patient", "celltype_major"])["CCN2"].sum().unstack(fill_value=0)
four_umi = cm.assign(f=cm[FOUR].sum(axis=1)).groupby(["patient", "celltype_major"])["f"].sum().unstack(fill_value=0)
tum = pd.DataFrame({
    "subtype": cm.groupby("patient").subtype.first(),
    "n_malignant": mal.loc[P, "n_cells"], "n_nonmalignant": rest.loc[P, "n_cells"],
    "bulk_four": score(bc, FOUR), "malignant_four": score(mc, FOUR), "nonmalignant_four": score(rc, FOUR),
    "frac_cells_cancer_epithelial": frac["Cancer Epithelial"], "frac_cells_caf": frac["CAFs"],
    "share_ccn2_caf": ccn2["CAFs"] / ccn2.sum(axis=1),
    "share_ccn2_cancer_epithelial": ccn2["Cancer Epithelial"] / ccn2.sum(axis=1),
    "share_four_umi_cancer_epithelial": four_umi["Cancer Epithelial"] / four_umi.sum(axis=1),
    "share_four_umi_caf": four_umi["CAFs"] / four_umi.sum(axis=1),
    "share_total_umi_cancer_epithelial": cm[cm.malignant].groupby("patient").total.sum() / cm.groupby("patient").total.sum(),
}).loc[P].sort_index()
tum.index.name = "patient"
tum.to_csv(RES / "wu_tumour_scores.tsv", sep="\t", float_format="%.6g")
extra = {"rho_bulk_four_caf_fraction": spearmanr(tum.bulk_four, tum.frac_cells_caf).statistic,
         "p_bulk_four_caf_fraction": spearmanr(tum.bulk_four, tum.frac_cells_caf).pvalue,
         "rho_bulk_four_cancer_fraction": spearmanr(tum.bulk_four, tum.frac_cells_cancer_epithelial).statistic}
print(extra, flush=True)
pd.Series(extra).to_csv(RES / "wu_extra.tsv", sep="\t", header=["value"], float_format="%.6g")

# ------------------------------------------------------------------ split-half reliability
# Cells of each compartment are split at random into two halves within each tumour; the four-gene score of one half
# is correlated (Spearman, across tumours) with the score of the other half. Repeated N_SPLIT times.
rng = np.random.default_rng(SEED + 1)
sub = cell[cell.patient.isin(P)].sort_index()
res = []
for comp, flag in (("malignant", True), ("nonmalignant", False)):
    s = sub[sub.malignant == flag]
    pats = s.patient.values
    X = s[FOUR + ["total"]].values.astype(float)
    order = np.argsort(pats, kind="stable")
    pats, X = pats[order], X[order]
    bounds = np.flatnonzero(np.r_[True, pats[1:] != pats[:-1], True])
    rhos = []
    for _ in range(N_SPLIT):
        h1, h2 = [], []
        for a, z in zip(bounds[:-1], bounds[1:]):
            idx = rng.permutation(z - a) + a
            half = (z - a) // 2
            for h, sel in ((h1, idx[:half]), (h2, idx[half:])):
                tot = X[sel].sum(axis=0)
                h.append(np.log2(1 + 1e6 * tot[:4] / tot[4]).mean())
        rhos.append(spearmanr(h1, h2).statistic)
    rhos = np.array(rhos)
    res.append({"compartment": comp, "n_tumours": len(bounds) - 1, "repeats": N_SPLIT, "median_rho": np.median(rhos),
                "q025": np.quantile(rhos, 0.025), "q975": np.quantile(rhos, 0.975)})
sh = pd.DataFrame(res)
sh.to_csv(RES / "wu_split_half.tsv", sep="\t", index=False, float_format="%.6g")
print(sh.to_string())
