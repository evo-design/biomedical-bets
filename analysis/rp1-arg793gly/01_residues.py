"""Residue aligned to human RP1 position 793 in every mammal with an NCBI RefSeq RP1 ortholog, plus the bowhead
whale (2015 proteome and raw genome scaffolds).

For each species, every annotated protein isoform is aligned locally to human RP1 residues 643-943 (BLOSUM62, gap
open -10, extend -0.5); the isoform with the highest score is kept (ties: longer, then accession). The residue at
793 is called with the validity rule in common.window_call, and the window alignment must score at least 200 (an
isoform without the region aligns elsewhere with a score near 50). The bowhead RP1 model is the best blastp hit of human RP1
in the bowhead proteome; its residue is checked against the raw scaffolds with tblastn.

Outputs: results/residues_793.tsv (one row per species), results/bowhead_raw_check.tsv.
"""
import io
import json
import subprocess
import zipfile

import pandas as pd
from Bio.Align import PairwiseAligner, substitution_matrices

from common import DL, HUMAN_REF, RES, SITE, WORK, read_fasta, window_call

RES.mkdir(exist_ok=True)
WORK.mkdir(parents=True, exist_ok=True)
FLANK = 150
MIN_SCORE = 200   # alignment score of the 301-residue human window; isoforms lacking the region score about 50-60

orth = json.load(open(DL / "ncbi" / "rp1_orthologs_mammalia.json"))["reports"]
gene2sp = {r["gene"]["gene_id"]: (r["gene"]["taxname"], int(r["gene"]["tax_id"])) for r in orth}
tax = {}
for r in json.load(open(DL / "ncbi" / "taxonomy_dataset_report.json"))["reports"]:
    t = r["taxonomy"]
    c = t.get("classification", {})
    tax[int(t["tax_id"])] = dict(order=c.get("order", {}).get("name", ""), family=c.get("family", {}).get("name", ""),
                                 genus=c.get("genus", {}).get("name", ""), name=t["current_scientific_name"]["name"])

with zipfile.ZipFile(DL / "ncbi" / "rp1_orthologs_protein.zip") as z:
    prots = read_fasta(z.read("ncbi_dataset/data/protein.faa").decode())
by_gene = {}
for head, seq in prots:
    acc = head.split()[0]
    gid = head.split("[GeneID=")[1].split("]")[0]
    by_gene.setdefault(gid, []).append((acc, seq.rstrip("*"), head))
assert len(by_gene) == len(gene2sp), (len(by_gene), len(gene2sp))
human = dict((a, s) for a, s, _ in by_gene["6101"])[HUMAN_REF]
assert len(human) == 2156 and human[SITE - 1] == "R", human[SITE - 8:SITE + 7]
w0, w1 = SITE - 1 - FLANK, SITE - 1 + FLANK + 1
hwin = human[w0:w1]

al = PairwiseAligner()
al.mode = "local"
al.substitution_matrix = substitution_matrices.load("BLOSUM62")
al.open_gap_score = -10
al.extend_gap_score = -0.5


def call(seq):
    a = al.align(hwin, seq)[0]
    m = {}
    for (h0, h1), (t0, t1) in zip(*a.aligned):
        for k in range(h1 - h0):
            m[w0 + h0 + k] = t0 + k
    res, ctx, ident, nongap, valid = window_call(m, human, seq)
    return a.score, res, ctx, ident, nongap, valid


rows = []
for gid, isoforms in sorted(by_gene.items(), key=lambda kv: gene2sp[kv[0]][0]):
    sp, taxid = gene2sp[gid]
    best = None
    for acc, seq, head in sorted(isoforms):
        score, res, ctx, ident, nongap, valid = call(seq)
        key = (score, len(seq), acc)
        if best is None or key > best[0]:
            best = (key, acc, len(seq), res, ctx, ident, nongap, valid, "LOW QUALITY" in head)
    _, acc, L, res, ctx, ident, nongap, valid, lowq = best
    rows.append(dict(species=sp, tax_id=taxid, gene_id=gid, source="NCBI RefSeq", accession=acc, length=L,
                     n_isoforms=len(isoforms), score=best[0][0], res793=res, ctx_786_800=ctx, ident_window=ident,
                     nongap_window=nongap, valid=valid and best[0][0] >= MIN_SCORE, low_quality_model=lowq))

# bowhead: best blastp hit of human RP1 in the 2015 proteome
bdir = WORK / "bowhead"
bdir.mkdir(exist_ok=True)
with zipfile.ZipFile(DL / "bowhead" / "bowhead_whale_proteins.zip") as z:
    bprot = read_fasta(z.read("bowhead_whale_proteins.fasta").decode())
bseq = {h.split()[0]: s.rstrip("*") for h, s in bprot}
(bdir / "proteins.faa").write_text("".join(f">{k}\n{v}\n" for k, v in sorted(bseq.items())))
(bdir / "human_rp1.faa").write_text(f">{HUMAN_REF}\n{human}\n")
subprocess.run(["makeblastdb", "-in", str(bdir / "proteins.faa"), "-dbtype", "prot", "-out", str(bdir / "proteins")],
               check=True, stdout=subprocess.DEVNULL)
out = subprocess.run(["blastp", "-query", str(bdir / "human_rp1.faa"), "-db", str(bdir / "proteins"), "-evalue", "1e-20",
                      "-outfmt", "6 sseqid bitscore pident length", "-max_target_seqs", "5"],
                     check=True, capture_output=True, text=True).stdout
hits = pd.read_csv(io.StringIO(out), sep="\t", header=None, names=["sseqid", "bitscore", "pident", "length"])
hits = hits.groupby("sseqid", as_index=False).bitscore.sum().sort_values(["bitscore", "sseqid"], ascending=[False, True])
bacc = hits.sseqid.iloc[0]
score, res, ctx, ident, nongap, valid = call(bseq[bacc])
rows.append(dict(species="Balaena mysticetus", tax_id=27602, gene_id="", source="bowhead-whale.org 2015", accession=bacc,
                 length=len(bseq[bacc]), n_isoforms=1, score=score, res793=res, ctx_786_800=ctx, ident_window=ident,
                 nongap_window=nongap, valid=valid, low_quality_model=False))

# bowhead raw scaffolds: tblastn of human RP1 762-823
sc = WORK / "bowhead_scaffolds"
sc.mkdir(exist_ok=True)
if not (sc / "scaffolds.done").exists():
    with zipfile.ZipFile(DL / "bowhead" / "bowhead_whale_scaffolds.zip") as z, open(sc / "scaffolds.fasta", "wb") as fh:
        with z.open("scaffolds.fasta") as src:
            while True:
                b = src.read(1 << 24)
                if not b:
                    break
                fh.write(b)
    subprocess.run(["makeblastdb", "-in", str(sc / "scaffolds.fasta"), "-dbtype", "nucl", "-out", str(sc / "scaffolds")],
                   check=True, stdout=subprocess.DEVNULL)
    (sc / "scaffolds.fasta").unlink()
    (sc / "scaffolds.done").write_text("ok\n")
q0, q1 = SITE - 31, SITE + 30   # 1-based human residues 762-823
(sc / "query.faa").write_text(f">RP1_{q0}_{q1}\n{human[q0 - 1:q1]}\n")
out = subprocess.run(["tblastn", "-query", str(sc / "query.faa"), "-db", str(sc / "scaffolds"), "-evalue", "1e-5",
                      "-seg", "no", "-outfmt", "6 sseqid sstart send qstart qend pident bitscore evalue qseq sseq",
                      "-max_target_seqs", "5", "-max_hsps", "3"], check=True, capture_output=True, text=True).stdout
hsps = pd.read_csv(io.StringIO(out), sep="\t", header=None,
                   names=["sseqid", "sstart", "send", "qstart", "qend", "pident", "bitscore", "evalue", "qseq", "sseq"])
assert len(hsps), "no tblastn hit of the RP1 segment in the bowhead scaffolds"
hsps = hsps.sort_values(["bitscore", "sseqid", "sstart"], ascending=[False, True, True]).reset_index(drop=True)
calls = []
for _, h in hsps.iterrows():
    qi = h.qstart + q0 - 1   # human residue number of the first aligned query residue
    r = "-"
    for qa, sa in zip(h.qseq, h.sseq):
        if qa != "-":
            if qi == SITE:
                r = sa
                break
            qi += 1
    calls.append(r)
hsps["res793"] = calls
hsps.drop(columns=["qseq", "sseq"]).to_csv(RES / "bowhead_raw_check.tsv", sep="\t", index=False)

df = pd.DataFrame(rows)
df["order"] = [tax.get(t, {}).get("order", "") for t in df.tax_id]
df["family"] = [tax.get(t, {}).get("family", "") for t in df.tax_id]
df["genus"] = [tax.get(t, {}).get("genus", "") for t in df.tax_id]
df = df.sort_values(["order", "family", "species"]).reset_index(drop=True)
df.to_csv(RES / "residues_793.tsv", sep="\t", index=False)

print("species:", len(df), "valid:", int(df.valid.sum()))
print(df[df.valid].res793.value_counts().to_string())
print("glycine:", ", ".join(df[(df.res793 == "G") & df.valid].species))
print("bowhead model", bacc, "res", res, "valid", valid, "| raw scaffold top HSP residue:", hsps.res793.iloc[0])
