"""Copy-level LTR10F and LTR10A accessibility, bulk marks at the open copies, and copy-number checks (step 07).

Pooled per population (all donors' cells summed), each copy gets an insertion density relative to the genome background
(raw E) and relative to the population's promoter density (normalised). A copy is open in a population if raw E >= 4
and it has >= 20 insertions. Shuffled matched intervals get the same values.

Writes results/:
  copy_table.tsv        one row per LTR10A/F copy: position, length, divergence, mappability, AP-1 motifs, nearest
                        gene, pooled counts, raw and normalised E per population, open flags, Roadmap and H3K27ac marks
  copy_summary.tsv      counts of open, colonocyte-biased and tumour-biased copies, with shuffled-interval rates
  marks_by_class.tsv    Roadmap active-state and H3K27ac summaries for copies by accessibility class and for shuffles
  named_copies.tsv      the copies nearest to ATG12 and XRCC4
  cnv_bins.tsv          per tumour donor: 1-Mb coverage log2 ratio (tumour epithelium over colonocytes) at bins holding
                        LTR10F copies, against all bins
  numbers_07.json
and DATA/ltr10f-colonocytes/shuffle_access.tsv.gz (the same accessibility values for every shuffled interval).
"""
import json

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from ltrlib import (AGG, BASE, POPS, REG, RES, by_donor, effective_genome, in_pop, lg_with_totals, load_cells,
                    nearest_gene, set_bp)
from paths import PUBLIC  # noqa: E402  (shared/ is on sys.path after importing ltrlib)

cells = load_cells()
G = effective_genome()
BP = set_bp()
lg = pd.read_csv(AGG / "lg.tsv", sep="\t")
lgt = lg_with_totals(cells, lg)
mats = np.load(AGG / "lg_mats.npz", allow_pickle=False)
copies = pd.read_csv(REG / "ltr_copies.tsv.gz", sep="\t")
copy_ids = mats["copy_ids"].astype(str)
ct = copies.set_index("copy_id").loc[copy_ids].reset_index()
genes = pd.read_csv(REG / "promoters_gene.tsv.gz", sep="\t")
marks = pd.read_csv(RES / "copy_marks.tsv", sep="\t").set_index("copy_id")
mshuf = pd.read_csv(BASE / "marks_shuffles.tsv.gz", sep="\t")
shuf = pd.read_csv(REG / "shuffles.tsv.gz", sep="\t")
ps = np.load(AGG / "pooled_shuf.npz", allow_pickle=False)
n05 = json.load(open(RES / "numbers_05.json"))
POPS["G184_col"] = POPS[n05["G184_col_group"]]
NUM = {}
PO = ["N_col", "N_stem", "N_TA", "T", "T_strict", "P_epi", "TCGA_mal", "G273_col", "G273_stem", "G184_col"]
CP, FL = mats["copy"], mats["flank"]
flank_bp = pd.read_csv(REG / "flank_windows.tsv.gz", sep="\t").assign(
    bp=lambda d: d.end - d.start).groupby("copy_id").bp.sum().reindex(copy_ids).fillna(0).to_numpy()


ct["nearest_gene"], ct["nearest_gene_dist"] = nearest_gene(ct, genes)

# ---------------------------------------------------------------- pooled per-copy values
tot = {}
for p in PO:
    m = in_pop(lgt, p)
    prom, bg = lgt.prom[m].sum(), lgt.bg[m].sum()
    tot[p] = (prom, bg)
    n = CP[m].sum(0)
    ct[f"n_{p}"] = n
    ct[f"rawE_{p}"] = (n / ct.length) / (bg / G)
    ct[f"norm_{p}"] = (n / ct.length) / (prom / BP["prom"])
    ct[f"local_{p}"] = (n / ct.length) / ((FL[m].sum(0) + 0.5) / np.maximum(flank_bp, 1))
    ct[f"open_{p}"] = (ct[f"rawE_{p}"] >= 4) & (n >= 20)
ps_keys = pd.DataFrame([k.split("|") for k in ps["keys"].astype(str)], columns=["dataset", "sample_class", "group"])
ps_keys["sample"] = ""
shuf_open = {}
for p in ["N_col", "T", "TCGA_mal", "G273_col"]:
    m = in_pop(ps_keys, p)
    n = ps["counts"][m].sum(0)
    ln = (shuf.end - shuf.start).to_numpy()
    prom, bg = tot[p]
    shuf[f"n_{p}"] = n
    shuf[f"norm_{p}"] = (n / ln) / (prom / BP["prom"])
    shuf[f"open_{p}"] = ((n / ln) / (bg / G) >= 4) & (n >= 20)
shuf["subfamily"] = shuf.copy_id.str.split("|").str[0]


def lbias(na, nb, tot_a, tot_b):
    """log2 ratio of promoter-normalised densities with 0.5 pseudo-insertions."""
    return np.log2(((na + 0.5) / (tot_a / BP["prom"])) / ((nb + 0.5) / (tot_b / BP["prom"])))


ct["bias_T_vs_Ncol"] = lbias(ct.n_T, ct.n_N_col, tot["T"][0], tot["N_col"][0])
ct["bias_TCGA_vs_G273col"] = lbias(ct.n_TCGA_mal, ct.n_G273_col, tot["TCGA_mal"][0], tot["G273_col"][0])
ct["bias_Ncol_vs_Nstem"] = lbias(ct.n_N_col, ct.n_N_stem, tot["N_col"][0], tot["N_stem"][0])
shuf["bias_T_vs_Ncol"] = lbias(shuf.n_T, shuf.n_N_col, tot["T"][0], tot["N_col"][0])
shuf["bias_TCGA_vs_G273col"] = lbias(shuf.n_TCGA_mal, shuf.n_G273_col, tot["TCGA_mal"][0],
                                     tot["G273_col"][0])
shuf["nearest_gene"], shuf["nearest_gene_dist"] = nearest_gene(shuf, genes)
shuf.sort_values(["copy_id", "rep"]).to_csv(BASE / "shuffle_access.tsv.gz", sep="\t", index=False, float_format="%.5g")
ct = ct.join(marks[[c for c in marks.columns if c.startswith(("n_active", "state_", "h3k27ac_"))]], on="copy_id")
H3 = {"ENCFF004SRJ": "colon", "ENCFF650EZM": "colon", "ENCFF220ZKF": "colon", "ENCFF705FGY": "rectum",
      "ENCFF907XXC": "rectum", "ENCFF417BKP": "HCT116"}
mucosa = [f"h3k27ac_{a}" for a, t in H3.items() if t != "HCT116"]
ct["h3k27ac_mucosa_mean"] = ct[mucosa].mean(axis=1)
mshuf["h3k27ac_mucosa_mean"] = mshuf[mucosa].mean(axis=1)
# a copy (or shuffle) is H3K27ac-marked in mucosa if its mean fold change exceeds the 95th percentile of shuffles
thr = float(np.nanpercentile(mshuf.h3k27ac_mucosa_mean, 95))
thr_hct = float(np.nanpercentile(mshuf["h3k27ac_ENCFF417BKP"], 95))
ct["h3k27ac_mucosa_marked"] = ct.h3k27ac_mucosa_mean > thr
ct["h3k27ac_hct116_marked"] = ct["h3k27ac_ENCFF417BKP"] > thr_hct
NUM["h3k27ac_mucosa_shuffle_p95"] = thr
NUM["h3k27ac_hct116_shuffle_p95"] = thr_hct
ct = ct.sort_values("copy_id").reset_index(drop=True)
keep = ["copy_id", "subfamily", "chrom", "start", "end", "strand", "length", "milliDiv", "umap_frac", "gc", "n_ap1",
        "nearest_gene", "nearest_gene_dist"] + [c for c in ct.columns if c.startswith(
            ("n_", "rawE_", "norm_", "local_", "open_", "bias_", "state_", "h3k27ac_"))]
keep = list(dict.fromkeys(keep))
ct[keep].to_csv(RES / "copy_table.tsv", sep="\t", index=False, float_format="%.5g")

# ---------------------------------------------------------------- summaries
rows = []
for s in ["LTR10F", "LTR10A"]:
    c = ct[ct.subfamily == s]
    sh = shuf[shuf.subfamily == s]
    r = dict(subfamily=s, n_copies=len(c))
    for p in PO:
        r[f"open_{p}"] = int(c[f"open_{p}"].sum())
    for p in ["N_col", "T", "TCGA_mal", "G273_col"]:
        r[f"shuffle_open_rate_{p}"] = float(sh[f"open_{p}"].mean())
    # tumour-open copies more open in colonocytes (same study and cross-laboratory)
    to = c[c.open_T]
    r["T_open_more_in_Ncol"] = int((to.bias_T_vs_Ncol < 0).sum())
    r["T_open"] = len(to)
    r["tumour_biased_2x_T"] = int((c.open_T & (c.bias_T_vs_Ncol >= 1)).sum())
    r["colonocyte_biased_2x_T"] = int((c.open_N_col & (c.bias_T_vs_Ncol <= -1)).sum())
    to2 = c[c.open_TCGA_mal]
    r["TCGA_open"] = len(to2)
    r["TCGA_open_more_in_G273col"] = int((to2.bias_TCGA_vs_G273col < 0).sum())
    r["tumour_biased_2x_TCGA"] = int((c.open_TCGA_mal & (c.bias_TCGA_vs_G273col >= 1)).sum())
    r["colonocyte_biased_2x_TCGA"] = int((c.open_G273_col & (c.bias_TCGA_vs_G273col <= -1)).sum())
    either = c[c.open_T | c.open_N_col]
    r["spearman_norm_Ncol_T_open_either"] = float(spearmanr(either.norm_N_col, either.norm_T)[0])
    r["spearman_bias_same_vs_cross_lab"] = float(spearmanr(c.bias_T_vs_Ncol, c.bias_TCGA_vs_G273col)[0])
    r["spearman_ap1_normNcol"] = float(spearmanr(c.n_ap1, c.norm_N_col)[0])
    r["spearman_ap1_normT"] = float(spearmanr(c.n_ap1, c.norm_T)[0])
    r["open_Ncol_with_ap1"] = int((c.open_N_col & (c.n_ap1 > 0)).sum())
    r["closed_Ncol_with_ap1_frac"] = float((c[~c.open_N_col].n_ap1 > 0).mean())
    r["open_Ncol_with_ap1_frac"] = float((c[c.open_N_col].n_ap1 > 0).mean()) if c.open_N_col.any() else np.nan
    # share of all copy insertions in the top 5 colonocyte copies
    srt = np.sort(c.n_N_col.to_numpy())[::-1]
    r["top5_share_Ncol"] = float(srt[:5].sum() / max(srt.sum(), 1))
    srt = np.sort(c.n_T.to_numpy())[::-1]
    r["top5_share_T"] = float(srt[:5].sum() / max(srt.sum(), 1))
    rows.append(r)
summ = pd.DataFrame(rows)
summ.to_csv(RES / "copy_summary.tsv", sep="\t", index=False, float_format="%.5g")

# ---------------------------------------------------------------- leave the top colonocyte copies out (subfamily level)
isF = (ct.subfamily == "LTR10F").to_numpy()
order = np.argsort(-ct.n_N_col.to_numpy() * isF, kind="stable")
loo_top = {}
for k in (0, 5, 10, 20):
    drop = set(order[:k])
    sel = np.array([isF[i] and i not in drop for i in range(len(ct))])
    ids = ct.copy_id[sel]
    colidx = pd.Index(copy_ids).get_indexer(ids)
    lens = ct.length.to_numpy(float)[sel].sum()
    v = {}
    for p in ("T", "N_col", "TCGA_mal", "G273_col"):
        donors, M, prom, bg = by_donor(lgt, CP[:, colidx], p)
        v[p] = np.log2((M.sum(1) / lens) / (prom / BP["prom"]))
    loo_top[k] = (float(v["T"].mean() - v["N_col"].mean()), float(v["TCGA_mal"].mean() - v["G273_col"].mean()))
    NUM[f"drop_top{k}_T_vs_Ncol"], NUM[f"drop_top{k}_TCGA_vs_G273col"] = loo_top[k]
    print("drop top", k, loo_top[k], flush=True)

# ---------------------------------------------------------------- bulk marks by accessibility class
ctF = ct[ct.subfamily == "LTR10F"].copy()
ctF["cls"] = np.select([ctF.open_N_col & ~ctF.open_T, ctF.open_N_col & ctF.open_T, ~ctF.open_N_col & ctF.open_T],
                       ["colonocyte_only", "both", "tumour_only"], "neither")
mshufF = mshuf[mshuf.copy_id.str.startswith("LTR10F|")]
mrows = []
for cls, g in list(ctF.groupby("cls")) + [("shuffled", mshufF), ("all_LTR10F", ctF)]:
    mrows.append(dict(cls=cls, n=len(g), frac_active_any_adult=float((g.n_active_adult_tissue > 0).mean()),
                      frac_active_colon=float((g.n_active_colon > 0).mean()),
                      median_h3k27ac_mucosa=float(np.nanmedian(g.h3k27ac_mucosa_mean)),
                      frac_h3k27ac_mucosa_marked=float((g.h3k27ac_mucosa_mean > thr).mean()),
                      median_h3k27ac_hct116=float(np.nanmedian(g["h3k27ac_ENCFF417BKP"])),
                      frac_h3k27ac_hct116_marked=float((g["h3k27ac_ENCFF417BKP"] > thr_hct).mean())))
mbc = pd.DataFrame(mrows)
mbc.to_csv(RES / "marks_by_class.tsv", sep="\t", index=False, float_format="%.5g")
openN = ctF[ctF.open_N_col]
NUM["open_Ncol_outside_adult_active"] = int((openN.n_active_adult_tissue == 0).sum())
NUM["open_Ncol_outside_colon_active"] = int((openN.n_active_colon == 0).sum())
NUM["open_Ncol_n"] = int(len(openN))
NUM["open_Ncol_h3k27ac_marked"] = int(openN.h3k27ac_mucosa_marked.sum())
NUM["open_Ncol_h3k27ac_hct116_marked"] = int(openN.h3k27ac_hct116_marked.sum())
openT = ctF[ctF.open_T]
NUM["open_T_h3k27ac_hct116_marked"] = int(openT.h3k27ac_hct116_marked.sum())
NUM["open_T_h3k27ac_mucosa_marked"] = int(openT.h3k27ac_mucosa_marked.sum())
NUM["open_T_n"] = int(len(openT))
NUM["shuffle_h3k27ac_mucosa_marked_frac"] = float((mshufF.h3k27ac_mucosa_mean > thr).mean())
NUM["spearman_h3k27ac_mucosa_normNcol_LTR10F"] = float(spearmanr(ctF.h3k27ac_mucosa_mean, ctF.norm_N_col,
                                                                 nan_policy="omit")[0])
NUM["spearman_h3k27ac_mucosa_normT_LTR10F"] = float(spearmanr(ctF.h3k27ac_mucosa_mean, ctF.norm_T,
                                                              nan_policy="omit")[0])
NUM["spearman_h3k27ac_hct116_normT_LTR10F"] = float(spearmanr(ctF["h3k27ac_ENCFF417BKP"], ctF.norm_T,
                                                              nan_policy="omit")[0])

# ---------------------------------------------------------------- named elements (nearest copies to ATG12 and XRCC4)
named = []
for gname in ["ATG12", "XRCC4"]:
    gg = genes[genes.gene == gname].iloc[0]
    c = ct[ct.chrom == gg.chrom].copy()
    c["dist_tss"] = (((c.start + c.end) // 2) - gg.tss).abs()
    c = c.sort_values("dist_tss").head(2)
    for r in c.itertuples():
        named.append(dict(gene=gname, copy_id=r.copy_id, subfamily=r.subfamily, dist_tss=int(r.dist_tss),
                          n_T=int(r.n_T), n_N_col=int(r.n_N_col), n_TCGA=int(r.n_TCGA_mal),
                          n_G273col=int(r.n_G273_col), open_T=bool(r.open_T), open_N_col=bool(r.open_N_col),
                          open_TCGA=bool(r.open_TCGA_mal), open_G273col=bool(r.open_G273_col),
                          bias_T_vs_Ncol=float(r.bias_T_vs_Ncol), bias_TCGA_vs_G273col=float(r.bias_TCGA_vs_G273col),
                          h3k27ac_hct116=float(r.h3k27ac_ENCFF417BKP), h3k27ac_mucosa=float(r.h3k27ac_mucosa_mean)))
named = pd.DataFrame(named)
named.to_csv(RES / "named_copies.tsv", sep="\t", index=False, float_format="%.5g")
# the two copies nearest each gene pooled (insertions summed over both, divided by their summed length)
for gname, d in named.groupby("gene"):
    c = ct[ct.copy_id.isin(d.copy_id)]
    for a, b, tag in (("T", "N_col", "T_vs_Ncol"), ("TCGA_mal", "G273_col", "TCGA_vs_G273col")):
        for stat in ("rawE", "norm"):
            va = float((c[f"{stat}_{a}"] * c.length).sum() / c.length.sum())
            vb = float((c[f"{stat}_{b}"] * c.length).sum() / c.length.sum())
            NUM[f"named_{gname}_pooled_{stat}_{a}"] = va
            NUM[f"named_{gname}_pooled_{stat}_{b}"] = vb
            NUM[f"named_{gname}_pooled_{stat}_fold_{tag}"] = va / vb
        NUM[f"named_{gname}_pooled_n_{a}"] = int(c[f"n_{a}"].sum())
        NUM[f"named_{gname}_pooled_n_{b}"] = int(c[f"n_{b}"].sum())

# ---------------------------------------------------------------- copy number: 1-Mb coverage, tumour over colonocytes
BINS = mats["bins"]
chroms = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
nb = BINS.shape[1]
mN = in_pop(lgt, "N_col")
ref = BINS[mN].sum(0).astype(float)
FAI = pd.read_csv(PUBLIC / "hg38/hg38.fa.fai", sep="\t", header=None, index_col=0)
NB = {c: int(FAI.loc[c, 1] // 1_000_000 + 1) for c in chroms}
BOFF = dict(zip(chroms, np.concatenate([[0], np.cumsum([NB[c] for c in chroms])[:-1]])))
if sum(NB.values()) != nb:
    raise SystemExit("bin layout mismatch")
fb = np.array([BOFF[r.chrom] + ((r.start + r.end) // 2) // 1_000_000 for r in ctF.itertuples()])
ok = ref >= 200
cn_rows = []
donors, M, prom, bg = by_donor(lgt, BINS, "T")
for i, d in enumerate(donors):
    lr = np.log2((M[i] / M[i][ok].sum()) / (ref / ref[ok].sum()))
    lr_ok = lr[ok & (M[i] > 0)]
    at = lr[fb[ok[fb] & (M[i][fb] > 0)]]
    cn_rows.append(dict(donor=d, median_all_bins=float(np.median(lr_ok)), mean_ltr10f_bins=float(np.mean(at)),
                        median_ltr10f_bins=float(np.median(at)), n_ltr10f_bins=int(len(np.unique(fb)))))
cn = pd.DataFrame(cn_rows)
cn.to_csv(RES / "cnv_bins.tsv", sep="\t", index=False, float_format="%.5g")
NUM["cnv_ltr10f_minus_all_median_mean"] = float((cn.median_ltr10f_bins - cn.median_all_bins).mean())
NUM["cnv_ltr10f_minus_all_median_min"] = float((cn.median_ltr10f_bins - cn.median_all_bins).min())

for r in summ.itertuples():
    for k, v in r._asdict().items():
        if k in ("Index", "subfamily"):
            continue
        NUM[f"copies_{r.subfamily}_{k}"] = float(v) if isinstance(v, float) else int(v)
for r in mbc.itertuples():
    for k in ("n", "frac_active_any_adult", "frac_active_colon", "median_h3k27ac_mucosa", "frac_h3k27ac_mucosa_marked",
              "median_h3k27ac_hct116", "frac_h3k27ac_hct116_marked"):
        v = getattr(r, k)
        NUM[f"marks_{r.cls}_{k}"] = float(v) if isinstance(v, float) else int(v)
for r in named.itertuples():
    NUM[f"named_{r.gene}_{r.subfamily}_dist{r.dist_tss}_bias_T_vs_Ncol"] = float(r.bias_T_vs_Ncol)
json.dump(NUM, open(RES / "numbers_07.json", "w"), indent=1, sort_keys=True)
print("done", flush=True)
