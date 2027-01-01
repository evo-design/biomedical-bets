"""Counting annotations with and without readthrough transcripts, and which reference builds carry the covering genes.

(1) featureCounts SAF files from GENCODE v27 and v32 (DATA/readthrough-undercount/work/ref):
    <v>_A_span.saf  one row per transcript span (pre-mRNA counting, as the 10x pre-mRNA recipe turns each transcript
                    into a single exon), all transcripts; GeneID = gene_id
    <v>_B_span.saf  the same without transcripts tagged readthrough_transcript (genes left with none are dropped)
    <v>_A_exon.saf, <v>_B_exon.saf  exon rows, same transcript sets
    <v>_genes.tsv   gene_id, gene_name, gene_type, chrom, strand, start, end, n_tx, n_tx_readthrough
(2) results/reference_featurelists.tsv: for the feature lists of 10x GRCh38 builds (read from 10x example datasets)
    and of GENCODE v27 and v32, whether SPECC1L-ADORA2A is present and how many of the covering features of the
    same-strand nested genes (results/n2_genes.tsv, column same_name, mapped to GENCODE v32 gene IDs) are present.
"""
import gzip
import io
import re
import sys
import tarfile
from collections import defaultdict
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
DL = DATA / "readthrough-undercount" / "dl"
REF = DATA / "readthrough-undercount" / "work" / "ref"
REF.mkdir(parents=True, exist_ok=True)
att = re.compile(r'(\S+) "([^"]*)"')


def make_saf(gtf, tag):
    genes, ntx, nrt = {}, defaultdict(int), defaultdict(int)
    rows = {k: [] for k in ["A_span", "B_span", "A_exon", "B_exon"]}
    with gzip.open(gtf, "rt") as f:
        for line in f:
            if line[0] == "#":
                continue
            p = line.rstrip("\n").split("\t")
            if p[2] not in ("gene", "transcript", "exon"):
                continue
            a = att.findall(p[8])
            d = dict(a)
            g = d["gene_id"]
            if p[2] == "gene":
                genes[g] = (d["gene_name"], d["gene_type"], p[0], p[6], p[3], p[4])
                continue
            is_rt = "readthrough_transcript" in {v for k, v in a if k == "tag"}
            r = (g, p[0], p[3], p[4], p[6])
            kind = "span" if p[2] == "transcript" else "exon"
            if p[2] == "transcript":
                ntx[g] += 1
                nrt[g] += is_rt
            rows[f"A_{kind}"].append(r)
            if not is_rt:
                rows[f"B_{kind}"].append(r)
    for k, v in rows.items():
        with open(REF / f"{tag}_{k}.saf", "w") as fh:
            fh.write("GeneID\tChr\tStart\tEnd\tStrand\n")
            for r in v:
                fh.write("\t".join(r) + "\n")
        print(tag, k, "rows", len(v), "genes", len({r[0] for r in v}), flush=True)
    with open(REF / f"{tag}_genes.tsv", "w") as fh:
        fh.write("gene_id\tgene_name\tgene_type\tchrom\tstrand\tstart\tend\tn_tx\tn_tx_readthrough\n")
        for g, (n, t, c, s, st, en) in genes.items():
            fh.write(f"{g}\t{n}\t{t}\t{c}\t{s}\t{st}\t{en}\t{ntx[g]}\t{nrt[g]}\n")


make_saf(DL / "gencode" / "gencode.v27.annotation.gtf.gz", "v27")
make_saf(DL / "gencode" / "gencode.v32.annotation.gtf.gz", "v32")

# ---------------------------------------------------------------- reference feature lists
n2 = pd.read_csv(A / "results" / "n2_genes.tsv", sep="\t")
v32 = pd.read_csv(REF / "v32_genes.tsv", sep="\t")
v32["base"] = v32.gene_id.str.split(".").str[0]
v27 = pd.read_csv(REF / "v27_genes.tsv", sep="\t")
v27["base"] = v27.gene_id.str.split(".").str[0]
comp_names = sorted(set(n2.loc[n2.cls == "same", "same_name"]))
uniq = v32[~v32.gene_name.duplicated(keep=False)].set_index("gene_name")
comp = uniq.loc[[c for c in comp_names if c in uniq.index]]
comp_ids = set(comp.base)
rt_all = set(v32.base[(v32.n_tx > 0) & (v32.n_tx == v32.n_tx_readthrough)])
print("covering feature names", len(comp_names), "mapped to v32 IDs", len(comp_ids),
      "of which all transcripts readthrough-tagged", len(comp_ids & rt_all), flush=True)
SPECC1L_ADORA2A = "ENSG00000258555"


def feats_from_tar(path):
    with tarfile.open(path) as t:
        n = [x for x in t.getnames() if x.endswith(("features.tsv.gz", "genes.tsv"))][0]
        b = t.extractfile(n).read()
        if n.endswith(".gz"):
            b = gzip.decompress(b)
    return pd.read_csv(io.BytesIO(b), sep="\t", header=None)


sets = [
    ("10x GRCh38-1.2.0", "pbmc4k_filtered_gene_bc_matrices.tar.gz"),
    ("10x GRCh38-3.0.0", "pbmc_1k_v3_filtered_feature_bc_matrix.tar.gz"),
    ("10x GRCh38-2020-A (Cell Ranger 4.0 example)", "SC3_v3_NextGem_DI_PBMC_10K_filtered_feature_bc_matrix.tar.gz"),
    ("10x GRCh38-2020-A (Cell Ranger 6.1 example)", "10k_PBMC_3p_nextgem_Chromium_X_filtered_feature_bc_matrix.tar.gz"),
]
rows = []
for label, fn in sets:
    f = feats_from_tar(DL / "tenx" / fn)
    ids = {i for i in f[0].astype(str).str.split(".").str[0] if i.startswith("ENSG")}
    rows.append([label, len(f), SPECC1L_ADORA2A in ids, len(comp_ids & ids), len(comp_ids), len(rt_all & ids), len(rt_all)])
for label, v in [("GENCODE v27 (GSE161045 feature list)", v27), ("GENCODE v32", v32)]:
    ids = set(v.base)
    rows.append([label, len(v), SPECC1L_ADORA2A in ids, len(comp_ids & ids), len(comp_ids), len(rt_all & ids), len(rt_all)])
o = pd.DataFrame(rows, columns=["feature_list", "n_features", "SPECC1L_ADORA2A", "covering_present", "covering_total",
                                "all_readthrough_genes_present", "all_readthrough_genes_total"])
o.to_csv(A / "results" / "reference_featurelists.tsv", sep="\t", index=False)
print(o.to_string())
comp.reset_index()[["gene_name", "gene_id", "gene_type", "n_tx", "n_tx_readthrough"]].sort_values("gene_name").to_csv(
    A / "results" / "covering_features_v32.tsv", sep="\t", index=False)
