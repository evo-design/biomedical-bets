#!/usr/bin/env python3
"""Check that human AFG3L1P cannot encode a protein, and measure Afg3l1-Afg3l2 identity.

tblastn of mouse Afg3l1, mouse Afg3l2, and human AFG3L2 proteins against two hg38 windows: the AFG3L1P pseudogene
locus (chr16) and the AFG3L2 gene (chr18, control). For each pair: query coverage by all HSPs, in-frame stops in each
HSP (with their position inside the HSP), and frame changes (two HSPs adjacent on the query that touch or overlap on
the genome but sit in different reading frames). blastp gives the identity of mouse Afg3l1 to mouse and human AFG3L2.

Needs TBLASTN, BLASTP, and SAMTOOLS (environment variables; default: on PATH).
Writes results/tblastn_hsps.tsv, results/tblastn_summary.tsv, results/frame_changes.tsv, results/blastp_identity.tsv.
"""
import os
import subprocess
import pandas as pd
from common import DATA, WORK, RES, HG38, LOCI

TBLASTN = os.environ.get("TBLASTN", "tblastn"); BLASTP = os.environ.get("BLASTP", "blastp")
SAMTOOLS = os.environ.get("SAMTOOLS", "samtools")
RES.mkdir(exist_ok=True); WORK.mkdir(parents=True, exist_ok=True)
PROT = DATA / "protein"
QUERIES = ["mm_Afg3l1", "hs_AFG3L2", "mm_Afg3l2"]

def seqlen(fa):
    return len("".join(l.strip() for l in open(fa) if not l.startswith(">")))

for name, (ch, s, e) in LOCI.items():
    out = subprocess.run([SAMTOOLS, "faidx", str(HG38), f"{ch}:{s}-{e}"], check=True, capture_output=True, text=True).stdout
    seq = "".join(out.split("\n")[1:]).upper()
    if len(seq) != e - s + 1:
        raise SystemExit(f"{name}: got {len(seq)} bases, expected {e - s + 1}")
    with open(WORK / f"{name}.fa", "w") as f:
        f.write(f">{name}_{ch}_{s}_{e}\n{seq}\n")

FMT = "qseqid sseqid pident length qstart qend sstart send sframe evalue bitscore qseq sseq"
hsps = []
for q in QUERIES:
    for name in LOCI:
        out = subprocess.run([TBLASTN, "-query", str(PROT / f"{q}.fa"), "-subject", str(WORK / f"{name}.fa"),
                              "-outfmt", "6 " + FMT, "-evalue", "1e-5", "-seg", "no"],
                             check=True, capture_output=True, text=True).stdout
        rows = [l.split("\t") for l in out.strip().split("\n") if l]
        if not rows:
            print(f"WARNING: no HSPs for {q} vs {name}", flush=True)
        for r in rows:
            d = dict(zip(FMT.split(), r))
            qpos, stops = int(d["qstart"]) - 1, []
            for a, b in zip(d["qseq"], d["sseq"]):   # query position of each in-frame stop
                if a != "-":
                    qpos += 1
                if b == "*":
                    stops.append(qpos)
            hsps.append(dict(query=q, locus=name, pident=float(d["pident"]), length=int(d["length"]),
                             qstart=int(d["qstart"]), qend=int(d["qend"]), sstart=int(d["sstart"]), send=int(d["send"]),
                             frame=int(d["sframe"]), evalue=float(d["evalue"]), bitscore=float(d["bitscore"]),
                             stops=len(stops), stop_qpos=";".join(map(str, stops)), sseq=d["sseq"]))
H = pd.DataFrame(hsps).sort_values(["query", "locus", "qstart", "qend"]).reset_index(drop=True)
H.drop(columns="sseq").to_csv(RES / "tblastn_hsps.tsv", sep="\t", index=False)

summ, fc = [], []
for (q, name), g in H.groupby(["query", "locus"], sort=False):
    qlen = seqlen(PROT / f"{q}.fa")
    cov = set()
    for r in g.itertuples():
        cov.update(range(r.qstart, r.qend + 1))
    rr = list(g.itertuples())
    for a, b in zip(rr, rr[1:]):
        if (a.frame > 0) != (b.frame > 0) or a.frame == b.frame or b.qstart > a.qend + 10:
            continue
        if a.frame > 0:
            dist = b.sstart - a.send
        else:
            dist = a.send - b.sstart
        if dist <= 30:   # touching or overlapping on the genome: no room for an intron between them
            ch, s0, _ = LOCI[name]
            fc.append(dict(query=q, locus=name, q_from=a.qend, q_to=b.qstart, frame_from=a.frame, frame_to=b.frame,
                           genome_gap_nt=dist - 1, genome_pos=f"{ch}:{s0 - 1 + min(a.send, b.sstart):,}"))
    best = g.sort_values("bitscore", ascending=False).iloc[0]
    summ.append(dict(query=q, locus=name, qlen=qlen, n_hsps=len(g), coverage=len(cov) / qlen,
                     stops_total=int(g.stops.sum()), stops_in_best_hsp=int(best.stops),
                     best_hsp=f"{best.qstart}-{best.qend}", best_hsp_pident=best.pident,
                     frame_changes=sum(1 for x in fc if x["query"] == q and x["locus"] == name)))
pd.DataFrame(summ).to_csv(RES / "tblastn_summary.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(fc, columns=["query", "locus", "q_from", "q_to", "frame_from", "frame_to", "genome_gap_nt", "genome_pos"]
             ).to_csv(RES / "frame_changes.tsv", sep="\t", index=False)

bp = []
for q, sub in [("mm_Afg3l1", "mm_Afg3l2"), ("hs_AFG3L2", "mm_Afg3l1"), ("hs_AFG3L2", "mm_Afg3l2")]:
    out = subprocess.run([BLASTP, "-query", str(PROT / f"{q}.fa"), "-subject", str(PROT / f"{sub}.fa"),
                          "-outfmt", "6 pident length qstart qend sstart send evalue bitscore", "-max_hsps", "1"],
                         check=True, capture_output=True, text=True).stdout.split("\n")[0].split("\t")
    bp.append(dict(query=q, subject=sub, pident=float(out[0]), length=int(out[1]), evalue=float(out[6]), bitscore=float(out[7])))
pd.DataFrame(bp).to_csv(RES / "blastp_identity.tsv", sep="\t", index=False)
print(pd.DataFrame(summ).to_string()); print(pd.DataFrame(fc).to_string()); print(pd.DataFrame(bp).to_string())
