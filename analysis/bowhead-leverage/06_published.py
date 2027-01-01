"""Published bowhead-specific residues in detail: every tblastn HSP of the full human HDAC2, MYT1, and VEGFD proteins
in the bowhead 2015 scaffolds and two right whale genomes that covers a published position (HDAC2 68, 95, and 133;
MYT1 820; VEGFD 174), with its residue, and the bowhead 2015 protein models of these genes (blastp) with their residue
and the surrounding segment. Needs the BLAST databases built by 05_rawcheck.py.

    python3 06_published.py NTHREADS
Outputs: results/published_hsps.tsv, results/published_models.tsv.
"""
import subprocess
import sys

import pandas as pd

from common import HUMFAA, RES, WORK, read_fasta

NT = sys.argv[1]
DB = WORK / "blastdb"
FMT = "6 qseqid sseqid pident length qstart qend sstart send evalue bitscore qseq sseq"
GENOMES = ["bowhead", "E_japonica", "E_glacialis"]
PUBLISHED = [("HDAC2", 68, "published_genome_2015"), ("HDAC2", 95, "published_genome_2015"),
             ("HDAC2", 133, "published_genome_2015"), ("MYT1", 820, "published_cetacean_2025"),
             ("VEGFD", 174, "published_transcriptome_2014")]
for name in GENOMES + ["bowhead_prot"]:
    assert (DB / f"{name}.done").exists(), f"run 05_rawcheck.py first: no BLAST database {name}"


def run(cmd):
    r = subprocess.run(["bash", "-c", "set -euo pipefail; " + cmd], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"command failed: {cmd}\n{r.stderr[:1000]}")
    return r.stdout


hum = read_fasta(HUMFAA)
sym2key = {k.split("|")[1]: k for k in hum}

pq = WORK / "published_query.faa"
qtext = "".join(f">{g}\n{hum[sym2key[g]]}\n" for g in sorted({s for s, _, _ in PUBLISHED}))
if not pq.exists() or pq.read_text() != qtext:          # cached BLAST results belong to the old query
    for name in GENOMES:
        (WORK / f"published_{name}.tsv").unlink(missing_ok=True)
    (WORK / "published_bowhead_models.tsv").unlink(missing_ok=True)
    pq.write_text(qtext)
hsps = []
for name in GENOMES:
    out = WORK / f"published_{name}.tsv"
    if not out.exists():
        run(f"tblastn -db {DB / name} -query {pq} -evalue 1e-5 -max_target_seqs 50 -num_threads {NT} -db_gencode 1 "
            f"-outfmt '{FMT}' -out {out}.tmp && mv {out}.tmp {out}")
    h = pd.read_csv(out, sep="\t", header=None, names=FMT.split()[1:])
    for hr in h.itertuples():
        for g, p, _ in PUBLISHED:
            if hr.qseqid != g or not (hr.qstart <= p <= hr.qend):
                continue
            qi, resid = hr.qstart - 1, None
            for qc, sc in zip(hr.qseq, hr.sseq):
                if qc != "-":
                    qi += 1
                    if qi == p:
                        resid = sc
                        break
            hsps.append(dict(genome=name, gene=g, pos=p, contig=hr.sseqid, sstart=hr.sstart, send=hr.send,
                             qstart=hr.qstart, qend=hr.qend, length=hr.length, pident=hr.pident, bitscore=hr.bitscore,
                             residue=resid))
hsps = pd.DataFrame(hsps).sort_values(["gene", "pos", "genome", "bitscore"], ascending=[True, True, True, False])
hsps.to_csv(RES / "published_hsps.tsv", sep="\t", index=False)
out = WORK / "published_bowhead_models.tsv"
if not out.exists():
    run(f"blastp -db {DB / 'bowhead_prot'} -query {pq} -evalue 1e-10 -max_target_seqs 5 -num_threads {NT} "
        f"-outfmt '{FMT}' -out {out}.tmp && mv {out}.tmp {out}")
bp = pd.read_csv(out, sep="\t", header=None, names=FMT.split()[1:])
models = []
for g, p, _ in PUBLISHED:
    sub = bp[(bp.qseqid == g) & (bp.qstart <= p) & (bp.qend >= p)].sort_values("bitscore", ascending=False)
    for hr in sub.itertuples():
        qi, resid, seg, hseg = hr.qstart - 1, None, "", ""
        for j, (qc, sc) in enumerate(zip(hr.qseq, hr.sseq)):
            if qc != "-":
                qi += 1
                if qi == p:
                    resid = sc
                    seg = hr.sseq[max(0, j - 6):j + 7]
                    hseg = hr.qseq[max(0, j - 6):j + 7]
                    break
        models.append(dict(gene=g, pos=p, model=hr.sseqid, pident=hr.pident, bitscore=hr.bitscore, qstart=hr.qstart,
                           qend=hr.qend, residue=resid, model_segment=seg, human_segment=hseg))
pd.DataFrame(models).to_csv(RES / "published_models.tsv", sep="\t", index=False)

print(pd.read_csv(RES / "published_models.tsv", sep="\t").to_string())
h = pd.read_csv(RES / "published_hsps.tsv", sep="\t")
print(h.drop(columns=["sstart", "send"]).to_string())
