"""Find the ALKAL1 slot in each genome and say what it holds.

In human, ALKAL1 lies between ST18 and RB1CC1 on chromosome 8q13. For each genome aligned by compute.sbatch this script
takes the best-scoring alignment of the human ST18 and RB1CC1 proteins, defines the slot as the stretch of DNA between
them (when both lie on one contig), counts gap bases (N) in it, and lists every alignment of the human ALKAL1 protein
that falls inside it. It also records the best genome-wide alignments of ALKAL1, ALKAL2, ALK, and LTK, and writes the
slot with 20 kb on each side to DATA/wild-mammal-knockouts/alkal1_bats/slots/<genome>.fa for the tblastn search in 04_tblastn.py.

Writes results/slot_by_genome.tsv (one row per genome) and results/miniprot_best_hits.tsv (best alignment of every
query in every genome).

Slot calls (evaluable slots only: both flanks on one contig and no N in between):
  intact   an ALKAL1 alignment inside the slot covers at least 90% of the human protein with no frameshift or stop
  remnant  ALKAL1-like sequence inside the slot, but with frameshifts or stops, or covering less than 90%
  empty    no ALKAL1 alignment inside the slot
"""
import csv
import gzip
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "wild-mammal-knockouts" / "alkal1_bats" / "dl"
MP = DATA / "wild-mammal-knockouts" / "alkal1_bats" / "miniprot"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
SLOTS = DATA / "wild-mammal-knockouts" / "alkal1_bats" / "slots"
SLOTS.mkdir(parents=True, exist_ok=True)
MIN_COV = 0.90
PAD = 20000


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
    st, rb, a1 = best.get("ST18"), best.get("RBCC1"), best.get("ALKL1")
    row = dict(genome=label, group=group, family=family, accession=acc, slot_contig="", slot_start="", slot_end="",
               slot_kb="", slot_N="", evaluable=0, call="", alkal1_in_slot="", n_alkal1_in_slot=0,
               best_alkal1_genomewide=desc(a1) if a1 else "absent",
               alkal2=desc(best["ALKL2"]) if "ALKL2" in best else "absent", alk=desc(best["ALK"]) if "ALK" in best else "absent",
               ltk=desc(best["LTK"]) if "LTK" in best else "absent", note="")
    if not (st and rb):
        row["note"] = "flank missing: " + ", ".join(n for n, x in (("ST18", st), ("RB1CC1", rb)) if not x)
    elif st["ctg"] != rb["ctg"]:
        row["note"] = "ST18 and RB1CC1 on different contigs"
    else:
        lo, hi = (st["te"], rb["ts"]) if st["ts"] < rb["ts"] else (rb["te"], st["ts"])
        ctg = contig_seq(DL / "genomes" / f"{label}.fna.gz", st["ctg"])
        seq = ctg[lo:hi]
        a, b = max(0, lo - PAD), min(len(ctg), hi + PAD)
        with open(SLOTS / f"{label}.fa", "w") as fo:      # slot plus 20 kb on each side, for 04_tblastn.py
            fo.write(f">{label} {st['ctg']}:{a}-{b}\n")
            for i in range(a, b, 80):
                fo.write(ctg[i:min(i + 80, b)] + "\n")
        n_gap = sum(seq.count(c) for c in "Nn")
        row.update(slot_contig=st["ctg"], slot_start=lo, slot_end=hi, slot_kb=round((hi - lo) / 1000, 3), slot_N=n_gap)
        inside = sorted([r for r in recs if r["q"] == "ALKL1" and r["ctg"] == st["ctg"] and r["te"] > lo and r["ts"] < hi],
                        key=lambda r: -r["ms"])
        row["n_alkal1_in_slot"] = len(inside)
        row["alkal1_in_slot"] = desc(inside[0]) if inside else ""
        if n_gap:
            row["note"] = f"{n_gap} gap bases in the slot"
        else:
            row["evaluable"] = 1
            if not inside:
                row["call"] = "empty"
            elif cov(inside[0]) >= MIN_COV and inside[0]["fs"] == 0 and inside[0]["st"] == 0:
                row["call"] = "intact"
            else:
                row["call"] = "remnant"
    slot_rows.append(row)
    print(label, row["call"] or row["note"], row["slot_kb"], row["alkal1_in_slot"], flush=True)

with open(RES / "slot_by_genome.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(slot_rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(slot_rows)
with open(RES / "miniprot_best_hits.tsv", "w") as fo:
    fo.write("genome\tgroup\tfamily\tquery\tcontig\tstart\tend\tstrand\tcoverage\tidentity\tframeshifts\tstops\tscore\n")
    for r in best_rows:
        fo.write("\t".join(map(str, r)) + "\n")
