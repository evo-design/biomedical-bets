"""Re-count the same reads with and without readthrough transcripts.

featureCounts 2.0.3, strand-specific (-s 1), default ambiguity rule (a read overlapping more than one gene is not
counted), on the re-aligned reads of GSE161045 control 1 (against GENCODE v27, the version of its feature list) and
GSE293075 putamen 1 (against GENCODE v32). Annotation A keeps every transcript; annotation B drops transcripts tagged
readthrough_transcript. Span mode counts reads over whole transcript spans (pre-mRNA counting); exon mode over exons.
Unique (cell barcode, UMI) pairs are counted per gene among the sample's deposited barcodes.
Outputs: results/recount_<tag>_genes.tsv, results/recount_summary.tsv
"""
import collections
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
W = DATA / "readthrough-undercount" / "work"
DL = DATA / "readthrough-undercount" / "dl"
ALN = DATA / "readthrough-undercount" / "aln"
THREADS = os.environ.get("SLURM_CPUS_PER_TASK", "8")
NAMED = ["ADORA2A", "MTAP", "SSTR2", "CRHR1", "BDKRB2", "GPR6", "PPP1R1B", "GAPDH", "ACTB"]


def fc_umis(bam, saf, wl, tmp):
    tmp.mkdir(parents=True, exist_ok=True)
    cmd = ["featureCounts", "-F", "SAF", "-a", str(saf), "-s", "1", "-T", THREADS, "-R", "CORE", "--Rpath", str(tmp),
           "-o", str(tmp / "fc.txt"), str(bam)]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
    core = tmp / (bam.name + ".featureCounts")
    umis = collections.defaultdict(set)
    nassigned = 0
    with open(core) as f:
        for line in f:
            name, st, _, tgt = line.rstrip("\n").split("\t")[:4]
            if st != "Assigned":
                continue
            nassigned += 1
            _, cb, umi = name.rsplit("_", 2)
            if cb in wl:
                umis[tgt].add((cb, umi))
    core.unlink()
    if nassigned == 0:
        raise SystemExit(f"no reads assigned for {bam} {saf}")
    return pd.Series({g: len(v) for g, v in umis.items()}, dtype=float)


def compare(tag, d):
    """d: indexed by gene name, columns dep, A_span, B_span, A_exon, B_exon."""
    n2 = pd.read_csv(R / "n2_genes.tsv", sep="\t").set_index("gene")[["cls", "low_both"]]
    d = d.join(n2, how="left")
    d["cls"] = d.cls.fillna("unclassified")
    d["low_both"] = d.low_both.fillna(False).astype(bool)
    rows = []
    for mode in ["span", "exon"]:
        a, b = d[f"A_{mode}"], d[f"B_{mode}"]
        mk = d.dep >= 10
        r = dict(tag=tag, mode=mode, n_genes_dep10=int(mk.sum()),
                 rho_A_vs_dep=round(float(spearmanr(a[mk], d.dep[mk]).correlation), 4),
                 rho_B_vs_dep=round(float(spearmanr(b[mk], d.dep[mk]).correlation), 4))
        s = d[(d.cls == "same") & d.low_both]
        r["same_low_n"] = len(s)
        r["same_low_median_A_over_dep"] = round(float(((s[f"A_{mode}"] + 1) / (s.dep + 1)).median()), 3)
        ev = s[s[f"B_{mode}"] >= 5]
        rat = (ev[f"B_{mode}"] + 1) / (ev[f"A_{mode}"] + 1)
        r["same_low_evaluable"] = len(ev)
        r["same_low_B_over_A_ge10"] = int((rat >= 10).sum())
        r["same_low_median_B_over_A"] = round(float(rat.median()), 2)
        o = d[d.cls == "opposite"]
        r["opposite_n"] = len(o)
        r["opposite_median_B_over_A"] = round(float(((o[f"B_{mode}"] + 1) / (o[f"A_{mode}"] + 1)).median()), 4)
        for g in NAMED:
            if g in d.index:
                r[f"{g}_dep"] = int(d.loc[g, "dep"])
                r[f"{g}_A"] = int(d.loc[g, f"A_{mode}"])
                r[f"{g}_B"] = int(d.loc[g, f"B_{mode}"])
        rows.append(r)
    d.sort_index().to_csv(R / f"recount_{tag}_genes.tsv", sep="\t", float_format="%.6g")
    return rows


rows = []
# ---- GSE161045 control 1, GENCODE v27 (deposited features are GENCODE v27 gene IDs)
dep = pd.read_csv(W / "dep_CTRL1.tsv", sep="\t")
wl = set(x.strip() for x in open(W / "wl_CTRL1.txt") if x.strip())
d = pd.DataFrame({"dep": dep.set_index("gene_id").umis.astype(float)})
for ref in "AB":
    for mode in ["span", "exon"]:
        cnt = fc_umis(ALN / "SRR13005783.bam", W / "ref" / f"v27_{ref}_{mode}.saf", wl, W / f"fc_CTRL1_{ref}_{mode}")
        d[f"{ref}_{mode}"] = cnt.reindex(d.index).fillna(0)
d["name"] = dep.set_index("gene_id").gene
d = d[~d.name.duplicated(keep=False)].reset_index().set_index("name")
rows += compare("CTRL1", d)

# ---- GSE293075 putamen 1, GENCODE v32 (deposited features are gene names)
m = pd.read_csv(R / "raw_sample_match.tsv", sep="\t").set_index("tag")
sample = m.loc["PUT1", "sample"]
meta = pd.read_csv(DL / "geo" / "GSE293075_human_caudate_putamen_metadata.tsv.gz", sep="\t", index_col=0)
wl = set(b.split("-")[0] for b in meta.index[meta["orig.ident"] == sample])
st = pd.read_csv(W / "gse293075_sample_totals.tsv", sep="\t", index_col=0)[sample]
st = st[~st.index.duplicated(keep=False)]
g = pd.read_csv(W / "ref" / "v32_genes.tsv", sep="\t").set_index("gene_id")
d = pd.DataFrame(index=g.index)
d["name"] = g.gene_name
for ref in "AB":
    for mode in ["span", "exon"]:
        cnt = fc_umis(ALN / "SRR32883897.bam", W / "ref" / f"v32_{ref}_{mode}.saf", wl, W / f"fc_PUT1_{ref}_{mode}")
        d[f"{ref}_{mode}"] = cnt.reindex(d.index).fillna(0)
d = d[~d.name.duplicated(keep=False)].reset_index().set_index("name")
d["dep"] = st.reindex(d.index)
d = d[d.dep.notna()]
rows += compare("PUT1", d)
out = pd.DataFrame(rows)
out.to_csv(R / "recount_summary.tsv", sep="\t", index=False)
print(out.T.to_string())
