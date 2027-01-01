"""Step 01. Coding exon set: GENCODE v46 primary assembly, protein-coding genes, one transcript per gene (MANE Select,
else Ensembl canonical), CDS segments of at least 30 bp on chr1-22, X, and Y, unique coordinates. For each exon: the
0-based genomic positions of codon positions 1 and 2, GC content, length, the gene's highest GTEx nTPM (Human Protein
Atlas v26), and whether a GENCODE pseudogene is named after the gene (SYMBOL + 'P' + digits).
Writes DATA/primate-phylop-paralogs/exons.tsv.gz and pos12.npz."""
import gzip, io, re, zipfile
from collections import defaultdict
import numpy as np, pandas as pd, pysam
from common import OWN, REF, HG38

GTF = REF / "gencode.v46.primary_assembly.annotation.gtf.gz"
HPA = REF / "hpa_v26_rna_tissue_gtex.tsv.zip"
CHR = {f"chr{i}" for i in list(range(1, 23)) + ["X", "Y"]}
ra = re.compile(r'(\S+) "([^"]*)"')

tx, cds, pseudo_names = {}, defaultdict(list), set()
with gzip.open(GTF, "rt") as fh:
    for line in fh:
        if line[0] == "#":
            continue
        f = line.rstrip("\n").split("\t")
        feat = f[2]
        if feat not in ("gene", "transcript", "CDS"):
            continue
        attrs, tags = {}, []
        for k, v in ra.findall(f[8]):
            if k == "tag":
                tags.append(v)
            else:
                attrs[k] = v
        if feat == "gene":
            if "pseudogene" in attrs.get("gene_type", ""):
                pseudo_names.add(attrs.get("gene_name", ""))
            continue
        if attrs.get("gene_type") != "protein_coding" or f[0] not in CHR:
            continue
        tid = attrs["transcript_id"]
        if feat == "transcript":
            tx[tid] = dict(gene_id=attrs["gene_id"].split(".")[0], gene_name=attrs.get("gene_name"), chrom=f[0],
                           strand=f[6], mane="MANE_Select" in tags, canon="Ensembl_canonical" in tags)
        else:
            cds[tid].append((int(f[3]), int(f[4]), int(f[7])))

by_gene = defaultdict(list)
for tid, t in tx.items():
    if tid in cds and (t["mane"] or t["canon"]):
        by_gene[t["gene_id"]].append(tid)
chosen = {}
for g, tids in by_gene.items():
    m = [t for t in tids if tx[t]["mane"]]
    c = [t for t in tids if tx[t]["canon"]]
    chosen[g] = (m or c)[0]

fa = pysam.FastaFile(str(HG38))
rows, seen, pos12 = [], set(), {}
for g, tid in chosen.items():
    t = tx[tid]
    segs = sorted(cds[tid], key=lambda x: x[0], reverse=(t["strand"] == "-"))
    for (s, e, ph) in segs:
        L = e - s + 1
        coords = np.arange(s, e + 1) if t["strand"] == "+" else np.arange(e, s - 1, -1)
        cp = (np.arange(L) - ph) % 3          # 0 = codon position 1, 1 = position 2, 2 = position 3
        key = (t["chrom"], s, e, t["strand"])
        if L < 30 or key in seen:
            continue
        seen.add(key)
        p12 = np.sort(coords[cp != 2]) - 1   # 0-based
        seq = fa.fetch(t["chrom"], s - 1, e).upper()
        gc = (seq.count("G") + seq.count("C")) / max(1, len(seq) - seq.count("N"))
        eid = f"{t['chrom']}:{s}-{e}:{t['strand']}"
        pos12[eid] = p12
        rows.append(dict(exon_id=eid, chrom=t["chrom"], start=s, end=e, strand=t["strand"], length=L, gene_id=g,
                         gene_name=t["gene_name"], transcript_id=tid, mane=t["mane"], gc=gc, n_pos12=len(p12)))
ex = pd.DataFrame(rows)
pat = re.compile(r"^(.+?)P\d+$")
parents = {m.group(1) for n in pseudo_names for m in [pat.match(n)] if m}
ex["named_pseudogene_parent"] = ex.gene_name.isin(parents)
with zipfile.ZipFile(HPA) as z:
    h = pd.read_csv(io.BytesIO(z.read("rna_tissue_gtex.tsv")), sep="\t", usecols=["Gene", "nTPM"])
ex["expr_max_ntpm"] = ex.gene_id.map(h.groupby("Gene").nTPM.max())
ex.to_csv(OWN / "exons.tsv.gz", sep="\t", index=False)
np.savez_compressed(OWN / "pos12.npz", **pos12)
print("01_exons: genes", len(chosen), "exons", len(ex), "genes with exons", ex.gene_id.nunique())
