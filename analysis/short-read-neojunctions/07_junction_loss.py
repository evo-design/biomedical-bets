#!/usr/bin/env python3
"""Junction-level short-read loss in TCGA and its relation to exact genomic copies of junction-spanning reads.

For every junction in results/junction_set.tsv, reads are pooled over primary tumours in two within-centre contrasts:
  - UNC colon, rectal and endometrial tumours (COAD, READ, UCEC) sequenced 1x76 nt (single-end) vs 2x48 nt;
  - BCGSC stomach tumours (STAD, centre 13) sequenced 2x75 vs 2x50 nt.
Rate = junction reads per million junction reads of the sample group (pooled). Fold = rate(long) / rate(short). The
relative loss divides each fold by the median fold of the junctions whose 48-nt (or 50-nt) spanning reads have no
exact genomic copy, which absorbs any global difference between the two library types.
Inputs: results/junction_set.tsv, results/kmer_fraction.tsv, Snaptron responses, intermediate/tcga_per_sample.parquet.
Outputs (results/): junction_loss.tsv, junction_loss_summary.json"""
import numpy as np
import polars as pl
from scipy.stats import mannwhitneyu, spearmanr

from srn import INTER, RES, SNAP, read_path, raw_file, write_json, write_tsv

MIN_READS = 100   # junctions need >= 100 pooled reads in the short-read group of a contrast to be scored

T = pl.read_csv(RES / "junction_set.tsv", separator="\t")
F = pl.read_csv(RES / "kmer_fraction.tsv", separator="\t")
meta = pl.read_parquet(INTER / "tcga_per_sample.parquet").filter(pl.col("kind") == "primary_tumour")
cru = meta.filter(pl.col("project").is_in(["COAD", "READ", "UCEC"]))
groups = {
    "unc_long": cru.filter(pl.col("read_length") == 76), "unc_short": cru.filter(pl.col("read_length") == 96),
    "stad_long": meta.filter((pl.col("project") == "STAD") & (pl.col("centre") == "13") & (pl.col("read_length") == 150)),
    "stad_short": meta.filter((pl.col("project") == "STAD") & (pl.col("centre") == "13") & (pl.col("read_length") == 100)),
}
gid = pl.concat([g.select("rail_id", pl.lit(k).alias("grp")) for k, g in groups.items()])
cov = {k: float(g["junction_coverage"].sum()) for k, g in groups.items()}

# reads per junction and group
parts = []
for gene, st in T.select("gene", "strand").unique().sort("gene").iter_rows():
    want = set(T.filter(pl.col("gene") == gene).select("start", "end").iter_rows())
    keep = lambda s, e, a: (s, e) in want
    if gene in ("RPL22", "RPL7"):
        lg = read_path(raw_file("tcgav2", gene), "-", keep)
    else:
        lg = read_path(SNAP / "genes" / f"{gene}_tcgav2.tsv.gz", st, keep)
    x = lg.join(gid, on="rail_id", how="inner").group_by(["start", "end", "grp"]).agg(pl.col("n").sum())
    parts.append(x.with_columns(pl.lit(gene).alias("gene")))
R = pl.concat(parts).pivot(index=["gene", "start", "end"], columns="grp", values="n", aggregate_function="sum")
for k in groups:
    if k not in R.columns:
        R = R.with_columns(pl.lit(0).alias(k))
R = R.select(["gene", "start", "end"] + list(groups))   # fixed column order (pivot order follows the data)
R = T.select("gene", "set", "junction", "chrom", "start", "end").join(R, on=["gene", "start", "end"], how="left")
R = R.with_columns([pl.col(k).fill_null(0) for k in groups])
for k in groups:
    R = R.with_columns((pl.col(k) / cov[k] * 1e6).alias(f"rate_{k}"))
R = R.with_columns((pl.col("rate_unc_long") / pl.col("rate_unc_short")).alias("fold_unc"),
                   (pl.col("rate_stad_long") / pl.col("rate_stad_short")).alias("fold_stad"))
fr = F.filter(pl.col("L").is_in([48, 50, 75, 76])).pivot(index=["gene", "start", "end"], columns="L", values="frac")
fr = fr.rename({"48": "f48", "50": "f50", "75": "f75", "76": "f76"}).select("gene", "start", "end", "f48", "f50", "f75", "f76")
R = R.join(fr, on=["gene", "start", "end"], how="left")

# relative loss: fold divided by the median fold of copy-free junctions (scored ones only)
ok_unc = (pl.col("unc_short") >= MIN_READS) & (pl.col("unc_long") >= 1)
ok_stad = (pl.col("stad_short") >= MIN_READS) & (pl.col("stad_long") >= 1)
base_unc = float(R.filter(ok_unc & (pl.col("f48") == 0))["fold_unc"].median())
base_stad = float(R.filter(ok_stad & (pl.col("f50") == 0))["fold_stad"].median())
R = R.with_columns((pl.col("fold_unc") / base_unc).alias("rel_unc"), (pl.col("fold_stad") / base_stad).alias("rel_stad"),
                   ok_unc.alias("scored_unc"), ok_stad.alias("scored_stad"))
R = R.sort("set", "gene", "start")
write_tsv(R, "junction_loss.tsv")

out = dict(baseline_fold_unc=base_unc, baseline_fold_stad=base_stad, min_reads=MIN_READS,
           n_samples={k: g.height for k, g in groups.items()})
for tag, fcol, rcol, okc in [("unc", "f48", "rel_unc", "scored_unc"), ("stad", "f50", "rel_stad", "scored_stad")]:
    d = R.filter(pl.col(okc) & pl.col(fcol).is_not_null())
    rho, p = spearmanr(d[fcol].to_numpy(), d[rcol].to_numpy())
    zero = d.filter(pl.col(fcol) == 0)[rcol].to_numpy()
    some = d.filter(pl.col(fcol) > 0)[rcol].to_numpy()
    high = d.filter(pl.col(fcol) >= 0.5)[rcol].to_numpy()
    pz = mannwhitneyu(some, zero, alternative="greater").pvalue if len(some) and len(zero) else None
    out[tag] = dict(n=d.height, n_zero=len(zero), n_some=len(some), n_high=len(high), rho=float(rho), p_rho=float(p),
                    median_rel_zero=float(np.median(zero)), median_rel_some=float(np.median(some)) if len(some) else None,
                    median_rel_high=float(np.median(high)) if len(high) else None,
                    p_some_vs_zero=float(pz) if pz is not None else None,
                    n_some_ge3=int((some >= 3).sum()), n_zero_ge3=int((zero >= 3).sum()),
                    n_genes_some=int(d.filter(pl.col(fcol) > 0)["gene"].n_unique()),
                    n_genes=int(d["gene"].n_unique()))
    for st in ("ribosomal", "top_expressed"):
        e = d.filter(pl.col("set") == st)
        out[tag][f"n_{st}"] = e.height
        out[tag][f"n_some_{st}"] = e.filter(pl.col(fcol) > 0).height
        out[tag][f"genes_some_{st}"] = e.filter(pl.col(fcol) > 0)["gene"].n_unique()
    # junctions of one gene share their genomic copies, so they are not independent: the same correlation with one
    # value per gene (mean copied fraction, median relative loss)
    gl = d.group_by("gene").agg(pl.col(fcol).mean().alias("f"), pl.col(rcol).median().alias("r"))
    rho_g, p_g = spearmanr(gl["f"].to_numpy(), gl["r"].to_numpy())
    out[tag]["gene_level"] = dict(n_genes=gl.height, rho=float(rho_g), p_rho=float(p_g))
# within-gene comparison: genes with at least one scored junction with copies and one without
from scipy.stats import wilcoxon  # noqa: E402
wg = []
d = R.filter(pl.col("scored_unc") & pl.col("f48").is_not_null() & (pl.col("set") != "core") | 
             pl.col("scored_unc") & pl.col("f48").is_not_null() & (pl.col("set") == "core") & ~pl.col("junction").is_in(["RPL22_NJ", "RPL7_novel"]))
for g, sub in d.group_by("gene"):
    a = sub.filter(pl.col("f48") > 0)["rel_unc"]
    b = sub.filter(pl.col("f48") == 0)["rel_unc"]
    if len(a) and len(b):
        wg.append(dict(gene=g if isinstance(g, str) else g[0], n_copy=len(a), n_free=len(b),
                       log2_diff=float(np.log2(a.median() / b.median()))))
WG = pl.DataFrame(wg).sort("gene")
write_tsv(WG, "junction_loss_within_gene.tsv")
out["within_gene"] = dict(n_genes=WG.height, n_pos=int((WG["log2_diff"] > 0).sum()),
                          median_fold=float(2 ** WG["log2_diff"].median()),
                          p=float(wilcoxon(WG["log2_diff"].to_numpy(), alternative="greater").pvalue))
write_json(RES / "junction_loss_summary.json", out)
with pl.Config(tbl_rows=30, tbl_width_chars=220):
    print(R.filter(pl.col("set") == "core").select("junction", "unc_long", "unc_short", "fold_unc", "rel_unc", "rel_stad",
                                                   "f48", "f50", "f76"))
    print(R.filter(pl.col("scored_unc")).sort("rel_unc", descending=True).head(25)
           .select("junction", "set", "unc_short", "rel_unc", "rel_stad", "f48", "f76"))
print(out)
