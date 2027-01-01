"""tblastn of human ALKAL1 (and its paralog ALKAL2) against the ALKAL1 slot of each genome.

miniprot needs a fairly well conserved gene to seed an alignment and can miss short, decayed remnants. This step
searches the slot between ST18 and RB1CC1 (plus 20 kb on each side, written by 03_slot.py) with tblastn, which finds
single-exon fragments. An HSP of the ALKAL1 query counts as ALKAL1 unless an ALKAL2 HSP covering more than half of
the same DNA scores higher, and of ALKAL1 HSPs that overlap by more than half, only the best-scoring one is kept. Exons are the four coding exons of human ALKAL1 in protein coordinates, taken from the
miniprot alignment of the human protein to the human genome (1-63, 64-81, 82-108, 109-129).

Writes results/alkal1_exons.tsv (the four exons in protein coordinates, for the figure), results/slot_tblastn.tsv (one row per genome with a slot on one contig: ALKAL1 HSPs with E < 1e-3, the share of
the protein they cover, the exons they cover by at least 5 residues, their best identity, and the stop codons in them,
with the human residue each stop replaces) and
results/slot_tblastn_hsps.tsv (every ALKAL1 HSP). 05_numbers.py combines these with the miniprot calls.
"""
import csv
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "wild-mammal-knockouts" / "alkal1_bats" / "dl"
MP = DATA / "wild-mammal-knockouts" / "alkal1_bats" / "miniprot"
SLOTS = DATA / "wild-mammal-knockouts" / "alkal1_bats" / "slots"
RES = HERE / "results"
EVALUE = 1e-3
MIN_EXON_OVERLAP = 5     # residues of an exon a hit must cover for the exon to count as found

tb = shutil.which("tblastn", path=os.environ.get("BLAST_BIN") or None) or shutil.which("tblastn")
if not tb:
    raise SystemExit("tblastn not found (put BLAST+ on PATH or set BLAST_BIN)")

# exon boundaries of human ALKAL1 in protein coordinates, from its alignment to the human genome
exons = []
for line in open(MP / "Homo_sapiens.gff"):
    if "\tCDS\t" in line and "ALKL1_HUMAN" in line and "Rank=1;" in line:
        m = re.search(r"Target=\S+ (\d+) (\d+)", line)
        exons.append((int(m.group(1)), int(m.group(2))))
exons.sort()
if len(exons) != 4:
    raise SystemExit(f"expected 4 ALKAL1 coding exons in the human alignment, found {exons}")
with open(RES / "alkal1_exons.tsv", "w") as fo:      # read by 06_fig1.py
    fo.write("exon\tfirst_residue\tlast_residue\n")
    for k, (a, b) in enumerate(exons, start=1):
        fo.write(f"{k}\t{a}\t{b}\n")

q = RES / "tblastn_queries.faa"
qlen = {}
with open(q, "w") as fo:
    for acc, name in (("Q6UXT8", "ALKAL1"), ("Q6UX46", "ALKAL2")):
        seq = "".join(l.strip() for l in open(DL / "uniprot" / f"{acc}.fasta") if not l.startswith(">"))
        qlen[name] = len(seq)
        fo.write(f">{name}\n{seq}\n")

slot = list(csv.DictReader(open(RES / "slot_by_genome.tsv"), delimiter="\t"))
rows, hsp_rows = [], []
for s in slot:
    if not s["slot_contig"]:
        continue
    fa = SLOTS / f"{s['genome']}.fa"
    out = subprocess.run([tb, "-query", str(q), "-subject", str(fa), "-seg", "no", "-evalue", str(EVALUE),
                          "-outfmt", "6 qseqid qlen qstart qend sstart send pident evalue bitscore qseq sseq"],
                         check=True, capture_output=True, text=True).stdout
    hs = []
    for line in out.splitlines():
        p = line.split("\t")
        if float(p[7]) >= EVALUE:        # tblastn reports E <= cutoff; keep E < 1e-3 strictly
            continue
        lo, hi = sorted((int(p[4]), int(p[5])))
        stop_at, qpos = [], int(p[2]) - 1
        for qa, sa in zip(p[9], p[10]):     # human residue number of each stop codon in the hit
            if qa != "-":
                qpos += 1
            if sa == "*":
                stop_at.append(qpos)
        hs.append(dict(q=p[0], qs=int(p[2]), qe=int(p[3]), lo=lo, hi=hi, pid=float(p[6]),
                       ev=float(p[7]), bits=float(p[8]), stops=len(stop_at), stop_at=stop_at))
    a1 = []
    for h in hs:
        if h["q"] != "ALKAL1":
            continue
        beaten = any(o["q"] == "ALKAL2" and o["bits"] > h["bits"]
                     and min(o["hi"], h["hi"]) - max(o["lo"], h["lo"]) > 0.5 * (h["hi"] - h["lo"]) for o in hs)
        if not beaten:
            a1.append(h)
    # one hit per stretch of DNA: drop a hit that overlaps a better-scoring ALKAL1 hit by more than half its length
    # (after a frameshift, tblastn can also align the same DNA in the wrong frame, with spurious stops)
    a1 = [h for h in a1 if not any(o is not h and o["bits"] > h["bits"]
                                    and min(o["hi"], h["hi"]) - max(o["lo"], h["lo"]) > 0.5 * (h["hi"] - h["lo"])
                                    for o in a1)]
    covered = set()
    for h in a1:
        covered.update(range(h["qs"], h["qe"] + 1))
    cov = len(covered) / qlen["ALKAL1"]
    ex_hit = [i + 1 for i, (a, b) in enumerate(exons)
              if any(min(h["qe"], b) - max(h["qs"], a) + 1 >= MIN_EXON_OVERLAP for h in a1)]
    stop_at = sorted(x for h in a1 for x in h["stop_at"])
    stops = sum(h["stops"] for h in a1)
    rows.append(dict(genome=s["genome"], group=s["group"], family=s["family"], slot_gap_bases=s["slot_N"] or 0,
                     n_hsp=len(a1), coverage=round(cov, 3), exons_hit=",".join(map(str, ex_hit)),
                     max_identity=max((h["pid"] for h in a1), default=""), stops=stops,
                     stops_at_residue=",".join(map(str, stop_at))))
    for h in a1:
        hsp_rows.append([s["genome"], h["qs"], h["qe"], h["lo"], h["hi"], h["pid"], h["ev"], h["bits"], h["stops"],
                         ",".join(map(str, h["stop_at"]))])
    print(s["genome"], "gap bases " + s["slot_N"] if s["slot_N"] not in ("", "0") else "", len(a1), round(cov, 3), ex_hit,
          stops, flush=True)

with open(RES / "slot_tblastn.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
with open(RES / "slot_tblastn_hsps.tsv", "w") as fo:
    fo.write("genome\tqstart\tqend\tslot_start\tslot_end\tidentity\tevalue\tbitscore\tstops\tstops_at_residue\n")
    for r in hsp_rows:
        fo.write("\t".join(map(str, r)) + "\n")
