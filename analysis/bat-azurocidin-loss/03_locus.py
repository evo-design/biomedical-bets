"""Look for azurocidin (AZU1) in the raw DNA of each genome.

In human, AZU1 lies on chromosome 19p13.3 between PLPPR3 and its paralogs PRTN3, ELANE, and CFD, which sit in a row
next to it. The five human proteins were aligned to every genome by miniprot (02_compute.sbatch). For each genome this
script

  1. takes every alignment of the human AZU1 protein that does not overlap the best alignment of PRTN3, ELANE, or CFD
     (an AZU1 query lands on these paralogs when AZU1 itself is missing) and has at least 55% amino-acid identity, and
     calls the genome intact if any of them covers at least 90% of the protein with no frameshift and no stop codon;
  2. when PLPPR3 and PRTN3 alignments lie on one contig, cuts out the DNA between the best pair (the slot that holds
     AZU1 in human), counts gap bases (N) in it, and runs tblastn of the five proteins against it. An AZU1 hit counts
     as AZU1-specific if no PRTN3, ELANE, or CFD hit overlapping it scores within 5 bits of it; the number of AZU1
     codons covered by AZU1-specific hits measures how much of the gene is left.

Locus calls (genomes whose PLPPR3 and PRTN3 alignments lie on one contig):
  intact      an AZU1 alignment (step 1) in the slot covers at least 90% of the protein with no frameshift or stop
  disrupted   an AZU1 alignment (step 1) lies in the slot, but with frameshifts or stops, or covering less than 90%
  remnants    no such alignment, but AZU1-specific tblastn hits in the slot
  none        nothing AZU1-specific in the slot

Writes results/azu1_by_genome.tsv (one row per genome), results/miniprot_best_hits.tsv (best alignment of every query
in every genome), and results/slot_tblastn.tsv (every tblastn hit in every slot).
"""
import csv
import gzip
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "bat-azurocidin-loss" / "dl"
MP = DATA / "bat-azurocidin-loss" / "miniprot"
SLOTS = DATA / "bat-azurocidin-loss" / "slots"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
SLOTS.mkdir(parents=True, exist_ok=True)
BIN = Path(sys.executable).parent
TBLASTN = str(BIN / "tblastn") if (BIN / "tblastn").exists() else "tblastn"
MIN_COV, MIN_ID, BIT_MARGIN, MARGIN_BP = 0.90, 0.55, 5.0, 500
PARALOGS = ("PRTN3", "ELANE", "CFD")

QMAP = {}
for line in open(HERE / "queries.tsv"):
    if line.strip() and not line.startswith("#"):
        label, acc = line.split("\t")[:2]
        QMAP[acc] = label


def parse_gff(path):
    recs = []
    for line in open(path):
        if line.startswith("##PAF"):
            p = line.rstrip("\n").split("\t")
            tags = {}
            for t in p[13:]:
                k, _, v = t.split(":", 2)
                tags[k] = v
            recs.append(dict(q=QMAP[p[1].split("|")[1]], qlen=int(p[2]), qs=int(p[3]), qe=int(p[4]), strand=p[5],
                             ctg=p[6], ts=int(p[8]), te=int(p[9]), fs=int(tags.get("fs", 0)),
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


def overlaps(a, b):
    return a["ctg"] == b["ctg"] and a["ts"] < b["te"] and b["ts"] < a["te"]


def is_intact(r):
    return cov(r) >= MIN_COV and r["fs"] == 0 and r["st"] == 0


def desc(r):
    return f"cov {cov(r):.3f} id {r['ident']:.3f} fs {r['fs']} st {r['st']}" if r else ""


genomes = [l.rstrip("\n").split("\t") for l in open(HERE / "genomes.tsv") if l.strip() and not l.startswith("#")]
qfa = MP / "queries.faa"
rows, best_rows, hsp_rows = [], [], []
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
    par = [best[q] for q in PARALOGS if q in best]
    azu = sorted([r for r in recs if r["q"] == "AZU1" and r["ident"] >= MIN_ID and not any(overlaps(r, p) for p in par)],
                 key=lambda r: -r["ms"])
    row = dict(genome=label, group=group, family=family, accession=acc,
               paralogs_found=",".join(q for q in PARALOGS if q in best),
               elane=desc(best.get("ELANE")), prtn3=desc(best.get("PRTN3")),
               azu1_best=desc(azu[0]) if azu else "", azu1_intact_anywhere=int(any(is_intact(r) for r in azu)),
               slot_contig="", slot_kb="", slot_N="", evaluable=0, call="", azu1_in_slot="",
               azu1_specific_hsps=0, azu1_codons=0, azu1_hsp_identity="", note="")
    # flanks: the best PLPPR3 and PRTN3 alignments on one contig (the contig with the highest summed score), so that
    # a better-scoring copy on an alternate-haplotype scaffold does not hide the primary locus
    pl = pr = None
    for ctg in {r["ctg"] for r in recs if r["q"] == "PLPPR3"} & {r["ctg"] for r in recs if r["q"] == "PRTN3"}:
        a = max((r for r in recs if r["q"] == "PLPPR3" and r["ctg"] == ctg), key=lambda r: r["ms"])
        b = max((r for r in recs if r["q"] == "PRTN3" and r["ctg"] == ctg), key=lambda r: r["ms"])
        if pl is None or a["ms"] + b["ms"] > pl["ms"] + pr["ms"]:
            pl, pr = a, b
    if not (best.get("PLPPR3") and best.get("PRTN3")):
        row["note"] = "flank missing: " + ", ".join(n for n in ("PLPPR3", "PRTN3") if n not in best)
    elif pl is None:
        row["note"] = "PLPPR3 and PRTN3 on different contigs"
    else:
        lo, hi = (pl["te"], pr["ts"]) if pl["ts"] < pr["ts"] else (pr["te"], pl["ts"])
        if hi <= lo:
            raise SystemExit(f"{label}: PLPPR3 and PRTN3 alignments overlap")
        contig = contig_seq(DL / "genomes" / f"{label}.fna.gz", pl["ctg"])
        gap = contig[lo:hi]
        n_gap = sum(gap.count(c) for c in "Nn")
        s0 = max(0, lo - MARGIN_BP)
        fa = SLOTS / f"{label}.fa"
        fa.write_text(f">{label}_slot {pl['ctg']}:{s0}-{hi + MARGIN_BP}\n{contig[s0:hi + MARGIN_BP]}\n")
        out = subprocess.run([TBLASTN, "-query", str(qfa), "-subject", str(fa), "-evalue", "1e-3", "-seg", "no",
                              "-outfmt", "6 qseqid pident length qstart qend sstart send evalue bitscore"],
                             capture_output=True, text=True, check=True).stdout
        hsps = []
        for l in out.splitlines():
            q, pid, ln, qs, qe, ss, se, ev, bit = l.split("\t")
            h = dict(q=QMAP[q.split("|")[1]], pid=float(pid), len=int(ln), qs=int(qs), qe=int(qe),
                     lo=min(int(ss), int(se)) + s0, hi=max(int(ss), int(se)) + s0, bit=float(bit))
            hsps.append(h)
            hsp_rows.append([label, h["q"], h["pid"], h["len"], h["qs"], h["qe"], h["lo"], h["hi"], ev, h["bit"]])
        if not hsps:
            print(f"WARNING: {label}: no tblastn hits at all in the slot (not even PLPPR3 or PRTN3 edges)", flush=True)
        spec = []
        for a in (h for h in hsps if h["q"] == "AZU1" and h["hi"] > lo and h["lo"] < hi):
            rivals = [h["bit"] for h in hsps if h["q"] in PARALOGS and h["lo"] < a["hi"] and a["lo"] < h["hi"]]
            if not rivals or a["bit"] > max(rivals) + BIT_MARGIN:
                spec.append(a)
        codons = set()
        for a in spec:
            codons.update(range(a["qs"], a["qe"] + 1))
        inslot = [r for r in azu if r["ctg"] == pl["ctg"] and r["te"] > lo and r["ts"] < hi]
        row.update(slot_contig=pl["ctg"], slot_kb=round((hi - lo) / 1000, 3), slot_N=n_gap, evaluable=1,
                   azu1_in_slot=desc(inslot[0]) if inslot else "", azu1_specific_hsps=len(spec),
                   azu1_codons=len(codons),
                   azu1_hsp_identity=round(sum(a["pid"] * a["len"] for a in spec) / sum(a["len"] for a in spec), 1)
                   if spec else "")
        if inslot and is_intact(inslot[0]):
            row["call"] = "intact"
        elif inslot:
            row["call"] = "disrupted"
        elif spec:
            row["call"] = "remnants"
        else:
            row["call"] = "none"
        if n_gap:
            row["note"] = f"{n_gap} gap bases in the slot"
    rows.append(row)
    print(label, row["call"] or row["note"], row["slot_kb"], row["azu1_in_slot"] or row["azu1_best"],
          row["azu1_codons"], flush=True)

with open(RES / "azu1_by_genome.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
with open(RES / "miniprot_best_hits.tsv", "w") as fo:
    fo.write("genome\tgroup\tfamily\tquery\tcontig\tstart\tend\tstrand\tcoverage\tidentity\tframeshifts\tstops\tscore\n")
    for r in best_rows:
        fo.write("\t".join(map(str, r)) + "\n")
with open(RES / "slot_tblastn.tsv", "w") as fo:
    fo.write("genome\tquery\tidentity\tlength\tqstart\tqend\tstart\tend\tevalue\tbitscore\n")
    for r in hsp_rows:
        fo.write("\t".join(map(str, r)) + "\n")
