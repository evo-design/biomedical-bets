"""Step 01 (SLURM): every search of the analysis.

  a. BLASTP of the opossum and Xenopus proteins against 76 RefSeq vertebrate proteomes, and of each proteome's best
     hit back against the opossum proteome (reciprocal best hits).
  b. Pfam domains of the query proteins (hmmscan, Pfam-A 38.0).
  c. Pairwise BLASTP of the opossum protein against human NELL1 and NELL2.
  d. miniprot of the opossum and Xenopus proteins, with human GAD2 and APBB1IP as synteny anchors, against 22 genomes.
  e. tblastn of the opossum protein against the GAD2-APBB1IP interval (plus 300 kb on each side) of each genome.

Needs on PATH: blastp, makeblastdb, tblastn, hmmscan, hmmpress (HMMER 3), miniprot (0.18), seqkit.
Outputs go to DATA/nell3-placental-loss/work/ (raw) and are summarized by 02_summarize.py.
"""
import gzip
import os
import shutil
import subprocess
from pathlib import Path

from common import D, DL, WORK, table, OPOSSUM

THREADS = int(os.environ.get("SLURM_CPUS_PER_TASK", "8"))
FMT = "6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore"
FLANK = 300_000


def run(cmd, out=None):
    print("+", " ".join(map(str, cmd)), flush=True)
    if out is None:
        subprocess.run(list(map(str, cmd)), check=True)
    else:
        with open(out, "w") as f:
            subprocess.run(list(map(str, cmd)), check=True, stdout=f)


def build_panel():
    """Concatenate the proteomes with species-tagged headers: >label|accession description."""
    panel = WORK / "panel.faa"
    n = 0
    with open(panel, "w") as fo:
        for p in table("proteomes.tsv"):
            fn = DL / "proteomes" / f"{p['label']}.faa.gz"
            k = 0
            with gzip.open(fn, "rt") as f:
                for line in f:
                    if line.startswith(">"):
                        fo.write(f">{p['label']}|{line[1:]}")
                        k += 1
                    else:
                        fo.write(line)
            if k == 0:
                raise RuntimeError(f"empty proteome {fn}")
            n += k
    print("panel proteins:", n, flush=True)
    run(["makeblastdb", "-in", panel, "-dbtype", "prot", "-out", WORK / "panel"], out=WORK / "makeblastdb_panel.log")
    # the opossum proteome alone, for the reciprocal search
    with gzip.open(DL / "proteomes" / "Monodelphis_domestica.faa.gz", "rt") as f, open(WORK / "opossum_proteome.faa", "w") as fo:
        shutil.copyfileobj(f, fo)
    run(["makeblastdb", "-in", WORK / "opossum_proteome.faa", "-dbtype", "prot", "-out", WORK / "opossum_proteome"],
        out=WORK / "makeblastdb_opossum.log")


def blast_panel():
    run(["blastp", "-query", D / "queries.faa", "-db", WORK / "panel", "-evalue", "1e-5", "-max_target_seqs", "20000",
         "-num_threads", THREADS, "-outfmt", FMT, "-out", WORK / "queries_vs_panel.tsv"])
    # best hit of the opossum protein in each proteome, searched back against the opossum proteome
    best = {}
    for line in open(WORK / "queries_vs_panel.tsv"):
        p = line.rstrip("\n").split("\t")
        if p[0] != "opossum":
            continue
        sp, bits = p[1].split("|")[0], float(p[11])
        if sp not in best or bits > best[sp][1]:
            best[sp] = (p[1], bits)
    ids = {v[0] for v in best.values()}
    seqs, name = {}, None
    with open(WORK / "panel.faa") as f:
        for line in f:
            if line.startswith(">"):
                name = line[1:].split()[0]
                keep = name in ids
                if keep:
                    seqs[name] = []
            elif keep:
                seqs[name].append(line.strip())
    with open(WORK / "besthits.faa", "w") as fo:
        for k in sorted(seqs):
            fo.write(f">{k}\n{''.join(seqs[k])}\n")
    run(["blastp", "-query", WORK / "besthits.faa", "-db", WORK / "opossum_proteome", "-evalue", "1e-5",
         "-max_target_seqs", "5", "-num_threads", THREADS, "-outfmt", FMT, "-out", WORK / "besthits_vs_opossum.tsv"])


def pfam_and_nell():
    hmm = DL / "pfam" / "Pfam-A.hmm"
    if not Path(str(hmm) + ".h3m").exists():
        run(["hmmpress", hmm], out=WORK / "hmmpress.log")
    run(["hmmscan", "--cpu", THREADS, "-E", "1e-3", "--domE", "1e-3", "--domtblout", WORK / "pfam_domtbl.txt", hmm,
         D / "queries.faa"], out=WORK / "hmmscan.out")
    q = {}
    name = None
    for line in open(D / "queries.faa"):
        if line.startswith(">"):
            name = line[1:].strip()
        else:
            q[name] = line.strip()
    with open(WORK / "nell12.faa", "w") as f:
        for k in ["human_NELL1", "human_NELL2"]:
            f.write(f">{k}\n{q[k]}\n")
    run(["blastp", "-query", D / "opossum.faa", "-subject", WORK / "nell12.faa", "-evalue", "10", "-outfmt", FMT,
         "-out", WORK / "opossum_vs_nell12.tsv"])


def miniprot_and_intervals():
    (WORK / "miniprot").mkdir(exist_ok=True)
    (WORK / "interval").mkdir(exist_ok=True)
    mp = os.environ.get("MINIPROT", "miniprot")
    for g in table("genomes.tsv"):
        fa = DL / "genomes" / f"{g['label']}.fna.gz"
        out = WORK / "miniprot" / f"{g['label']}.out"
        run([mp, "-t", THREADS, "-N", "20", "--outs=0.01", "--outc=0.02", "--gff", "--aln", fa,
             D / "miniprot_queries.faa"], out=str(out) + ".tmp")
        os.replace(str(out) + ".tmp", out)
        # anchors: best GAD2 and APBB1IP alignments
        anchors = {}
        for line in open(out):
            if not line.startswith("##PAF"):
                continue
            p = line.rstrip("\n").split("\t")[1:]
            q, t, ts, te = p[0], p[5], int(p[7]), int(p[8])
            score = int(next(x for x in p[12:] if x.startswith("AS:i:"))[5:])
            if q in ("human_GAD2", "human_APBB1IP") and (q not in anchors or score > anchors[q][3]):
                anchors[q] = (t, ts, te, score)
        windows = []
        if len(anchors) == 2 and anchors["human_GAD2"][0] == anchors["human_APBB1IP"][0]:
            t = anchors["human_GAD2"][0]
            lo = min(anchors["human_GAD2"][1], anchors["human_APBB1IP"][1])
            hi = max(anchors["human_GAD2"][2], anchors["human_APBB1IP"][2])
            windows.append((t, max(1, lo - FLANK), hi + FLANK))
        else:
            for t, ts, te, _ in anchors.values():
                windows.append((t, max(1, ts - FLANK), te + FLANK))
        iv = WORK / "interval" / f"{g['label']}.fa"
        with open(iv, "w") as fo:
            for t, s, e in windows:
                seq = subprocess.run(["seqkit", "grep", "-p", t, str(fa)], check=True, capture_output=True).stdout
                sub = subprocess.run(["seqkit", "subseq", "-r", f"{s}:{e}"], input=seq, check=True,
                                     capture_output=True).stdout.decode()
                body = "".join(sub.splitlines()[1:])
                fo.write(f">{t}:{s}-{s + len(body) - 1}\n{body}\n")
        with open(WORK / "interval" / f"{g['label']}.windows.tsv", "w") as fo:
            for q, (t, ts, te, sc) in sorted(anchors.items()):
                fo.write(f"anchor\t{q}\t{t}\t{ts}\t{te}\t{sc}\n")
            for t, s, e in windows:
                fo.write(f"window\t\t{t}\t{s}\t{e}\t\n")
        run(["makeblastdb", "-in", iv, "-dbtype", "nucl", "-out", WORK / "interval" / g["label"]],
            out=WORK / "interval" / f"{g['label']}.makeblastdb.log")
        run(["tblastn", "-query", D / "opossum.faa", "-db", WORK / "interval" / g["label"], "-evalue", "1e-3",
             "-seg", "no", "-max_hsps", "200", "-outfmt", FMT + " sframe sseq",
             "-out", WORK / "interval" / f"{g['label']}.tblastn.tsv"])


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    build_panel()
    blast_panel()
    pfam_and_nell()
    miniprot_and_intervals()
    print("step 01 done", flush=True)


if __name__ == "__main__":
    main()
