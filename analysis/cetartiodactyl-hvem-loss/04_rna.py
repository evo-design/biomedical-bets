"""Pig spleen RNA-seq reads at the HVEM locus.

Reads the alignments of SRA run SRR35488144 (wild-type pig spleen) to the Sscrofa11.1 PANK4-to-MMEL1 locus
(rna_align.sbatch) and keeps reads with at least 40 aligned bases and at most 3% mismatches and indels (NM) whose
primary alignment to the whole Sscrofa11.1 genome (MAPQ >= 20) also falls in the locus. Reads that the whole-genome
alignment leaves unplaced, places with low MAPQ, or places elsewhere come from genome-wide repeats; they are
counted only in the *_before_genome_check rows.
Counts, per million reads streamed,
  - reads on the exons of the flanking genes (RefSeq annotation; PANK4, HES5, PRXL2B, and MMEL1), as controls that the
    library covers the locus;
  - reads in the HES5-PRXL2B window, reads on the HVEM exon remnants found by 02_locus.py, and spliced reads whose
    junctions lie in the window;
  - at each frameshift of the pig remnant (results/locus_events.tsv), reads that cover the site and whether they carry
    an indel within 3 nt of it (reads that match the genome carry the frameshift).
Writes results/rna_counts.tsv, results/rna_sites.tsv, and results/rna_coverage.tsv (reads per 250-bp bin).
"""
import csv
import sys
from pathlib import Path

import pysam

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "cetartiodactyl-hvem-loss"
RES = HERE / "results"
RUN = "SRR35488144"
LAB = "pig"
FLANKS = {"PANK4": "PANK4", "HES5": "HES5", "PRXL2B": "PRXL2B", "FAM213B": "PRXL2B", "MMEL1": "MMEL1"}
BIN = 250

loc = {r["label"]: r for r in csv.DictReader(open(RES / "locus.tsv"), delimiter="\t")}[LAB]
seqid, l0, l1 = loc["seqid"], int(loc["locus_start"]), int(loc["locus_end"])
w0, w1 = int(loc["window_start"]), int(loc["window_end"])
acc = loc["accession"]

# flanking-gene exons (genome coordinates)
exons = {g: [] for g in set(FLANKS.values())}
with open(D / "ncbi" / acc / "genomic.gff") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 9 or p[2] != "exon" or p[0] != seqid or int(p[4]) < l0 or int(p[3]) > l1:
            continue
        at = dict(x.split("=", 1) for x in p[8].split(";") if "=" in x)
        g = FLANKS.get(at.get("gene", ""))
        if g:
            exons[g].append((int(p[3]), int(p[4])))
for g, ex in exons.items():
    if not ex:
        raise SystemExit(f"no exons of {g} in the locus")
remnant = [(int(r["start"]), int(r["end"]), int(r["exon"])) for r in csv.DictReader(open(RES / "locus_exons.tsv"), delimiter="\t")
           if r["label"] == LAB and r["found"] == "1"]
sites = [r for r in csv.DictReader(open(RES / "locus_events.tsv"), delimiter="\t")
         if r["label"] == LAB and r["type"] == "frameshift"]

nreads = int(open(D / "rna" / f"{RUN}.nreads").read().split()[1])
# primary whole-genome alignment of each read kept at the locus (rna_align.sbatch); mates are named /1 and /2.
# When the two mates of a fragment sit next to each other in the coordinate-sorted locus BAM, minimap2 aligns them as
# a pair and writes both under the bare name, without /1 or /2. The two lines of such a pair cannot be told apart, so
# both mates are kept when both lines fall in the locus, and neither is kept otherwise.
in_locus = set()
paired = {}
n_genome = 0
for line in open(D / "rna" / f"{RUN}.genome.tsv"):
    name, sq, pos, mapq = line.rstrip("\n").split("\t")
    n_genome += 1
    ok = sq == seqid and l0 <= int(pos) <= l1 and int(mapq) >= 20
    if name.endswith(("/1", "/2")):
        if ok:
            in_locus.add(name)
    else:
        paired.setdefault(name, []).append(ok)
n_pair_kept = 0
for name, oks in paired.items():
    if len(oks) == 2 and all(oks):
        in_locus.update((name + "/1", name + "/2"))
        n_pair_kept += 1
if paired:
    print(f"{len(paired)} fragments realigned as pairs (bare names); both mates kept for {n_pair_kept}")
if not in_locus:
    raise SystemExit("no read keeps its alignment to the locus in the whole genome")
bam = pysam.AlignmentFile(str(D / "rna" / f"{RUN}.bam"))
ref = bam.references[0]


def gblocks(read):
    """Aligned blocks in genome coordinates (1-based, inclusive)."""
    return [(l0 + a, l0 + b - 1) for a, b in read.get_blocks()]


def overlaps(blocks, ivs):
    return any(a <= y and b >= x for a, b in blocks for x, y in ivs)


def key(read):
    return read.query_name + ("/1" if read.is_read1 else "/2" if read.is_read2 else "")


counts = {g: 0 for g in exons}
counts.update({"window": 0, "remnant": 0, "window_spliced": 0})
before = {"reads_kept": 0, "window": 0, "remnant": 0, "window_spliced": 0}
per_exon = {e: 0 for _, _, e in remnant}
cov = {}
site_rows = {s["genome_pos"]: {"exon": s["exon"], "human_codon": s["human_codon"], "change": s["change"],
                               "genome_pos": int(s["genome_pos"]), "covering": 0, "with_indel": 0} for s in sites}
kept = 0
win_frags = set()
for r in bam.fetch(ref):
    if r.is_secondary or r.is_supplementary or r.is_unmapped or r.mapping_quality < 20:
        continue
    alen = r.query_alignment_length
    if alen < 40 or r.get_tag("NM") > 0.03 * alen:
        continue
    bl = gblocks(r)
    win = overlaps(bl, [(w0, w1)])
    before["reads_kept"] += 1
    before["window"] += win
    before["remnant"] += overlaps(bl, [(a, b) for a, b, _ in remnant])
    before["window_spliced"] += win and "N" in (r.cigarstring or "")
    if key(r) not in in_locus:
        continue
    kept += 1
    b0 = l0 + r.reference_start
    cov[(b0 - l0) // BIN] = cov.get((b0 - l0) // BIN, 0) + 1
    for g, ivs in exons.items():
        counts[g] += overlaps(bl, ivs)
    counts["window"] += win
    if win:
        win_frags.add(r.query_name)
    counts["remnant"] += overlaps(bl, [(a, b) for a, b, _ in remnant])
    for a, b, e in remnant:
        per_exon[e] += overlaps(bl, [(a, b)])
    if win and "N" in (r.cigarstring or ""):
        counts["window_spliced"] += 1
    for s in site_rows.values():
        p = s["genome_pos"]
        if bl[0][0] <= p - 3 and bl[-1][1] >= p + 3 and overlaps(bl, [(p, p)]):
            s["covering"] += 1
            pos = b0
            indel = False
            for op, n in r.cigartuples:
                if op in (0, 7, 8, 2, 3):          # M, =, X, D, N consume the reference
                    if op == 2 and abs(pos - p) <= 3:
                        indel = True
                    pos += n
                elif op == 1 and abs(pos - p) <= 3:
                    indel = True
            s["with_indel"] += indel

with open(RES / "rna_counts.tsv", "w") as fo:
    fo.write("feature\treads\treads_per_million\n")
    fo.write(f"reads_streamed\t{nreads}\t\nreads_realigned_to_genome\t{n_genome}\t\n")
    fo.write(f"fragments_realigned_as_pairs\t{len(paired)}\t\nfragments_realigned_as_pairs_kept\t{n_pair_kept}\t\n")
    for k, v in before.items():
        fo.write(f"{k}_before_genome_check\t{v}\t{v / nreads * 1e6:.4f}\n")
    fo.write(f"reads_kept_in_locus\t{kept}\t\n")
    for k in ["PANK4", "HES5", "PRXL2B", "MMEL1", "window", "remnant", "window_spliced"]:
        fo.write(f"{k}\t{counts[k]}\t{counts[k] / nreads * 1e6:.4f}\n")
    fo.write(f"window_fragments\t{len(win_frags)}\t\n")
    for e in sorted(per_exon):
        fo.write(f"remnant_exon{e}\t{per_exon[e]}\t{per_exon[e] / nreads * 1e6:.4f}\n")
with open(RES / "rna_sites.tsv", "w", newline="") as fo:
    cols = ["exon", "human_codon", "change", "genome_pos", "covering", "with_indel"]
    w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(sorted(site_rows.values(), key=lambda x: x["genome_pos"]))
with open(RES / "rna_coverage.tsv", "w") as fo:
    fo.write("bin_start\treads\n")
    for b in range((l1 - l0) // BIN + 1):
        fo.write(f"{l0 + b * BIN}\t{cov.get(b, 0)}\n")
print("streamed", nreads, "before genome check", before, "kept", kept, counts, per_exon, list(site_rows.values()))
