"""Find the ALOX15B slot in each genome and say what it holds.

In human, ALOX15B lies between GUCY2D and ALOX12B on chromosome 17p13. For each genome aligned in 03_compute.sbatch this
script takes the best-scoring alignment of the human GUCY2D protein and the ALOX12B flank (see below), defines the slot
as the stretch of DNA between them (when both lie on one contig), counts gap bases (N) in it, and lists every alignment
of the human ALOX15B protein that falls inside it. It also records where the best genome-wide ALOX15B alignment lies
(a lone ALOX15B query can land on a paralog such as ALOXE3) and whether the neighbors ALOX12B and ALOXE3 align intact.

ALOX12B flank: the best-scoring ALOX12B alignment at a locus that ALOX12B owns, meaning that no other query protein
aligns there with a higher score (a lone ALOX12B query can land on ALOXE3, as in Megaderma lyra), preferring one on the
GUCY2D contig (an ALOX12B split across contigs keeps its ALOX15B-facing end beside GUCY2D). The flank is intact when it
covers at least 90% of the protein with no frameshift or stop; split when it is not, but the two best owned ALOX12B
alignments lie on different contigs and together cover at least 90% of the protein.

Writes results/slot_by_genome.tsv (one row per genome) and results/miniprot_best_hits.tsv (best alignment of every
query in every genome).

Slot calls (evaluable slots only: both flanks on one contig and no N in between):
  intact   an ALOX15B alignment inside the slot covers at least 90% of the human protein with no frameshift or stop
  remnant  ALOX15B-like sequence inside the slot, but with frameshifts or stops, or covering less than 90%
  empty    no ALOX15B alignment inside the slot
"""
import csv
import gzip
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "bat-alox15b-loss" / "dl"
MP = DATA / "bat-alox15b-loss" / "miniprot"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
MIN_COV = 0.90


def parse_gff(path):
    recs = []
    for line in open(path):
        if line.startswith("##PAF"):
            p = line.rstrip("\n").split("\t")
            tags = {}
            for t in p[13:]:
                k, _, v = t.split(":", 2)
                tags[k] = v
            recs.append(dict(q=p[1].split("|")[-1].split("_")[0], qlen=int(p[2]), qs=int(p[3]), qe=int(p[4]),
                             strand=p[5], ctg=p[6], ts=int(p[8]), te=int(p[9]), fs=int(tags.get("fs", 0)),
                             st=int(tags.get("st", 0)), ms=int(tags.get("ms", 0)), ident=None))
        elif "\tmRNA\t" in line:
            m = re.search(r"Identity=([\d.]+)", line)
            if not recs or not m:
                raise SystemExit(f"{path}: mRNA line without a preceding PAF record or identity")
            recs[-1]["ident"] = float(m.group(1))
    return recs


def contig_seq(fasta_gz, name):
    seq, on = [], False
    with gzip.open(fasta_gz, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if on:
                    break
                on = line[1:].split()[0] == name
                continue
            if on:
                seq.append(line.strip())
    if not seq:
        raise SystemExit(f"{fasta_gz}: contig {name} not found")
    return "".join(seq)


def cov(r):
    return (r["qe"] - r["qs"]) / r["qlen"]


def overlap(a, b):
    return a["ctg"] == b["ctg"] and a["ts"] < b["te"] and a["te"] > b["ts"]


def owned(q, recs):
    """Alignments of query q at loci where no other query aligns with a higher score, best first."""
    own = [r for r in recs
           if r["q"] == q and not any(o["q"] != q and o["ms"] > r["ms"] and overlap(o, r) for o in recs)]
    return sorted(own, key=lambda r: (-r["ms"], r["ctg"], r["ts"]))


def qcov_union(rs):
    """Query residues covered by the union of alignments rs."""
    n, end = 0, -1
    for qs, qe in sorted((r["qs"], r["qe"]) for r in rs):
        n += max(0, qe - max(qs, end))
        end = max(end, qe)
    return n


def is_intact(r):
    return cov(r) >= MIN_COV and r["fs"] == 0 and r["st"] == 0


def desc(r):
    return f"cov {cov(r):.3f} id {r['ident']:.3f} fs {r['fs']} st {r['st']}"


genomes = [l.rstrip("\n").split("\t") for l in open(HERE / "genomes.tsv") if l.strip() and not l.startswith("#")]
slot_rows, best_rows = [], []
for label, group, family, acc, _ in genomes:
    recs = parse_gff(MP / f"{label}.gff")
    if not recs:
        raise SystemExit(f"{label}: miniprot returned no alignments")
    best = {}
    for r in recs:
        if r["q"] not in best or r["ms"] > best[r["q"]]["ms"]:
            best[r["q"]] = r
    for q in sorted(best):
        b = best[q]
        best_rows.append([label, group, family, q, b["ctg"], b["ts"], b["te"], b["strand"], f"{cov(b):.4f}",
                          f"{b['ident']:.4f}", b["fs"], b["st"], b["ms"]])
    gu, e3, l15 = best.get("GUC2D"), best.get("LOXE3"), best.get("LX15B")
    own12 = owned("LX12B", recs)
    on_gu = [r for r in own12 if gu and r["ctg"] == gu["ctg"]]
    b12 = (on_gu or own12 or [None])[0]
    if b12 is None:
        b12_state = "absent"
    elif is_intact(b12):
        b12_state = "intact"
    elif (len(own12) >= 2 and own12[0]["ctg"] != own12[1]["ctg"]
          and qcov_union(own12[:2]) >= MIN_COV * own12[0]["qlen"]):
        b12_state = "split"
    else:
        b12_state = "broken"
    row = dict(genome=label, group=group, family=family, accession=acc, slot_contig="", slot_start="", slot_end="",
               slot_kb="", slot_N="", evaluable=0, call="", alox15b_in_slot="", n_alox15b_in_slot=0,
               best_alox15b_genomewide="", best_alox15b_at="", alox12b=desc(b12) if b12 else "absent",
               alox12b_state=b12_state, alox12b_contig=b12["ctg"] if b12 else "",
               aloxe3=desc(e3) if e3 else "absent", note="")
    if l15:
        row["best_alox15b_genomewide"] = desc(l15)
        at = "other"
        for name, ref in (("ALOXE3", e3), ("ALOX12B", b12)):
            if ref and ref["ctg"] == l15["ctg"] and l15["ts"] < ref["te"] and l15["te"] > ref["ts"]:
                at = name
        row["best_alox15b_at"] = at
    if not (gu and b12):
        row["note"] = "flank missing: " + ", ".join(n for n, x in (("GUCY2D", gu), ("ALOX12B", b12)) if not x)
    elif gu["ctg"] != b12["ctg"]:
        row["note"] = "GUCY2D and ALOX12B on different contigs"
    else:
        lo, hi = (gu["te"], b12["ts"]) if gu["ts"] < b12["ts"] else (b12["te"], gu["ts"])
        seq = contig_seq(DL / "genomes" / f"{label}.fna.gz", gu["ctg"])[lo:hi]
        n_gap = sum(seq.count(c) for c in "Nn")
        row.update(slot_contig=gu["ctg"], slot_start=lo, slot_end=hi, slot_kb=round((hi - lo) / 1000, 3), slot_N=n_gap)
        inside = sorted([r for r in recs if r["q"] == "LX15B" and r["ctg"] == gu["ctg"] and r["te"] > lo and r["ts"] < hi],
                        key=lambda r: -r["ms"])
        row["n_alox15b_in_slot"] = len(inside)
        row["alox15b_in_slot"] = desc(inside[0]) if inside else ""
        if n_gap:
            row["note"] = f"{n_gap} gap bases in the slot"
        else:
            row["evaluable"] = 1
            if not inside:
                row["call"] = "empty"
            elif is_intact(inside[0]):
                row["call"] = "intact"
            else:
                row["call"] = "remnant"
    slot_rows.append(row)
    print(label, row["call"] or row["note"], row["slot_kb"], row["alox15b_in_slot"], flush=True)

with open(RES / "slot_by_genome.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(slot_rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(slot_rows)
with open(RES / "miniprot_best_hits.tsv", "w") as fo:
    fo.write("genome\tgroup\tfamily\tquery\tcontig\tstart\tend\tstrand\tcoverage\tidentity\tframeshifts\tstops\tscore\n")
    for r in best_rows:
        fo.write("\t".join(map(str, r)) + "\n")
