"""CST7 copies in the raw DNA of each rodent genome, and the genes next to them.

The mouse Cst7 protein and five flanking proteins (Syndig1, Apmap, Acss1, Mapre1, Vsx1) were aligned to each genome by
miniprot (02_compute.sbatch). In mouse, Cst7 lies in one block, Syndig1 - Cst7 - Apmap - Acss1 - Vsx1, and Mapre1 lies
about 3 Mb away.

For each genome this script
  1. groups Cst7 alignments with at least 60% amino-acid identity into loci (overlapping alignments form one locus;
     other cystatins align at far lower identity) and keeps the best alignment per locus. A copy is intact if it
     covers at least 90% of the mouse protein with no frameshift and no stop codon;
  2. takes the best alignment of each flanking protein and, for each Cst7 locus, lists the flanking genes within
     500 kb on the same contig (Apmap next to a copy marks the ancestral site; Acss1 or Mapre1 next to a copy marks the
     new site);
  3. measures the distance between Acss1 and Mapre1 when they lie on one contig, and counts gap bases (N) between
     them.

Writes results/cst7_copies.tsv (one row per Cst7 locus), results/cst7_by_genome.tsv (one row per genome), and
results/miniprot_best_flanks.tsv.
"""
import csv
import gzip
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "spiny-mouse-cst7" / "dl"
MP = DATA / "spiny-mouse-cst7" / "miniprot"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
MIN_ID, MIN_COV, NEAR = 0.60, 0.90, 500_000
FLANKS = ("Syndig1", "Apmap", "Acss1", "Mapre1", "Vsx1")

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


def gap_between(a, b):
    """Distance between two alignments on one contig (0 if they overlap)."""
    return max(0, max(a["ts"], b["ts"]) - min(a["te"], b["te"]))


asm = [l.rstrip("\n").split("\t") for l in open(HERE / "assemblies.tsv") if l.strip() and not l.startswith("#")]
copy_rows, genome_rows, flank_rows = [], [], []
for label, species, group, acc, name, note in asm:
    recs = parse_gff(MP / f"{label}.gff")
    if not recs:
        raise SystemExit(f"{label}: miniprot returned no alignments")
    best = {}
    for r in recs:
        if r["q"] in FLANKS and (r["q"] not in best or r["ms"] > best[r["q"]]["ms"]):
            best[r["q"]] = r
    for q in FLANKS:
        b = best.get(q)
        flank_rows.append([label, q] + ([b["ctg"], b["ts"], b["te"], f"{cov(b):.3f}", f"{b['ident']:.3f}", b["fs"], b["st"]]
                                        if b else ["", "", "", "", "", "", ""]))
    cst = sorted([r for r in recs if r["q"] == "Cst7" and r["ident"] >= MIN_ID], key=lambda r: -r["ms"])
    loci = []
    for r in cst:   # best-first: an alignment overlapping a kept locus is a weaker hit to the same copy
        if not any(r["ctg"] == L["ctg"] and r["ts"] < L["te"] and L["ts"] < r["te"] for L in loci):
            loci.append(r)
    loci.sort(key=lambda r: (r["ctg"], r["ts"]))
    n_intact = 0
    for i, L in enumerate(loci):
        intact = cov(L) >= MIN_COV and L["fs"] == 0 and L["st"] == 0
        n_intact += intact
        near = []
        for q in FLANKS:
            b = best.get(q)
            if b and b["ctg"] == L["ctg"] and gap_between(b, L) <= NEAR:
                near.append(f"{q}:{gap_between(b, L) / 1000:.0f}kb")
        site = ("ancestral" if any(x.startswith("Apmap") or x.startswith("Syndig1") for x in near) else
                "new" if any(x.startswith("Acss1") or x.startswith("Mapre1") for x in near) else "unplaced")
        copy_rows.append(dict(genome=label, species=species, group=group, copy=i + 1, contig=L["ctg"], start=L["ts"],
                              end=L["te"], strand=L["strand"], coverage=round(cov(L), 3), identity=round(L["ident"], 3),
                              frameshifts=L["fs"], stops=L["st"], intact=int(intact), site=site, neighbors=" ".join(near)))
    ac, ma = best.get("Acss1"), best.get("Mapre1")
    junction_kb, junction_n = "", ""
    if ac and ma and ac["ctg"] == ma["ctg"]:
        d = gap_between(ac, ma)
        junction_kb = round(d / 1000, 1)
        if d <= 5_000_000:
            lo, hi = min(ac["te"], ma["te"]), max(ac["ts"], ma["ts"])
            s = contig_seq(DL / "genomes" / f"{label}.fna.gz", ac["ctg"])[lo:hi]
            junction_n = sum(s.count(c) for c in "Nn")
    sites = [c["site"] for c in copy_rows if c["genome"] == label]
    genome_rows.append(dict(genome=label, species=species, group=group, accession=acc, cst7_loci=len(loci),
                            cst7_intact=n_intact, intact_ancestral=sum(1 for c in copy_rows if c["genome"] == label
                                                                       and c["intact"] and c["site"] == "ancestral"),
                            intact_new=sum(1 for c in copy_rows if c["genome"] == label and c["intact"] and c["site"] == "new"),
                            sites=",".join(sites), acss1_mapre1_kb=junction_kb, acss1_mapre1_gap_bases=junction_n))
    print(label, len(loci), n_intact, sites, junction_kb, junction_n, flush=True)

for path, rows in ((RES / "cst7_copies.tsv", copy_rows), (RES / "cst7_by_genome.tsv", genome_rows)):
    with open(path, "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
with open(RES / "miniprot_best_flanks.tsv", "w") as fo:
    fo.write("genome\tquery\tcontig\tstart\tend\tcoverage\tidentity\tframeshifts\tstops\n")
    for r in flank_rows:
        fo.write("\t".join(map(str, r)) + "\n")
