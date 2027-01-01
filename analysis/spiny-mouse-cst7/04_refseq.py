"""The two RefSeq cystatin F models of A. russatus and A. minous.

Reads the RefSeq GFF3 annotation and protein FASTA of each assembly, finds the genes NCBI named "cystatin-F" and
"cystatin-F-like", and records for each its coordinates, the coding exons and length of the isoform closest in
length to mouse Cst7 (144 amino acids), and the RNA-seq support NCBI lists in model_evidence. The two proteins of each
species are aligned globally (BLOSUM62, gap open 10, extend 0.5); identity is identical positions over aligned
(ungapped) positions.

Writes results/refseq_cst7.tsv (one row per gene) and results/refseq_pairs.tsv (one row per species).
"""
import csv
import gzip
import re
import sys
from pathlib import Path
from urllib.parse import unquote

from Bio import Align
from Bio.Align import substitution_matrices

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "spiny-mouse-cst7" / "dl" / "refseq"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
# length of mouse cystatin F (UniProt O89098, the miniprot query); used to pick the matching RefSeq isoform
MOUSE_LEN = len("".join(l.strip() for l in open(DATA / "spiny-mouse-cst7" / "dl" / "uniprot" / "O89098.fasta")
                        if not l.startswith(">")))


def attrs(s):
    return {k: unquote(v) for k, v in (x.split("=", 1) for x in s.split(";") if "=" in x)}


def proteins(path):
    seqs, k = {}, None
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                k = line[1:].split()[0]
                seqs[k] = []
            else:
                seqs[k].append(line.strip())
    return {k: "".join(v) for k, v in seqs.items()}


aligner = Align.PairwiseAligner(mode="global", substitution_matrix=substitution_matrices.load("BLOSUM62"),
                                open_gap_score=-10, extend_gap_score=-0.5)
gene_rows, pair_rows = [], []
for sp in ("Aco_russatus", "Aco_minous"):
    genes, mrna, cds = {}, {}, {}
    with gzip.open(DL / f"{sp}.gff.gz", "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            a = attrs(p[8])
            if p[2] == "gene" and a.get("description") in ("cystatin-F", "cystatin-F-like"):
                genes[a["ID"]] = dict(contig=p[0], start=int(p[3]), end=int(p[4]), strand=p[6], name=a.get("Name"),
                                      description=a["description"])
            elif p[2] == "mRNA" and a.get("Parent") in genes:
                mrna[a["ID"]] = dict(gene=a["Parent"], evidence=a.get("model_evidence", ""))
            elif p[2] == "CDS" and a.get("Parent") in mrna:
                cds.setdefault(a["protein_id"], dict(mrna=a["Parent"], n=0))["n"] += 1
    if len(genes) != 2:
        raise SystemExit(f"{sp}: expected two cystatin F genes, found {len(genes)}: {genes}")
    prot = proteins(DL / f"{sp}.protein.faa.gz")
    chosen = {}
    for pid, c in cds.items():
        g = mrna[c["mrna"]]["gene"]
        L = len(prot[pid])
        if g not in chosen or (abs(L - MOUSE_LEN), pid) < (abs(len(prot[chosen[g]]) - MOUSE_LEN), chosen[g]):
            chosen[g] = pid
    for gid, g in sorted(genes.items(), key=lambda x: x[1]["start"]):
        pid = chosen[gid]
        ev = mrna[cds[pid]["mrna"]]["evidence"]
        m = re.search(r"including (\d+) samples", ev)
        gene_rows.append(dict(species=sp, gene=g["name"], description=g["description"], contig=g["contig"],
                              start=g["start"], end=g["end"], strand=g["strand"], protein=pid,
                              length_aa=len(prot[pid]), coding_exons=cds[pid]["n"],
                              rnaseq_samples=int(m.group(1)) if m else 0, model_evidence=ev))
    a_row, b_row = [r for r in gene_rows if r["species"] == sp]
    if a_row["contig"] != b_row["contig"]:
        raise SystemExit(f"{sp}: the two genes lie on different contigs")
    aln = aligner.align(prot[a_row["protein"]], prot[b_row["protein"]])[0]
    s1, s2 = aln[0], aln[1]
    aligned = sum(1 for x, y in zip(s1, s2) if x != "-" and y != "-")
    ident = sum(1 for x, y in zip(s1, s2) if x != "-" and x == y)
    pair_rows.append(dict(species=sp, protein_1=a_row["protein"], protein_2=b_row["protein"],
                          length_1=a_row["length_aa"], length_2=b_row["length_aa"], identical=ident, aligned=aligned,
                          identity_pct=round(100 * ident / aligned, 2), distance_bp=b_row["start"] - a_row["end"]))
    print(pair_rows[-1], flush=True)

for path, rows in ((RES / "refseq_cst7.tsv", gene_rows), (RES / "refseq_pairs.tsv", pair_rows)):
    with open(path, "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
