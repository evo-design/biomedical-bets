"""Population check in the Dog10K call set (1,987 canids, canFam4 coordinates).

Codon 41 and the start codon are located on canFam4 by projecting the cat CXCL11 exons onto the canFam4 CXCL9-11 locus.
We then count SNP and indel records (PASS or filtered) within 30 bp of codon 41, check that the site lies in the Dog10K
callable-genome mask, measure call rate and depth at the nearest genotyped SNPs on either side, and compute the
frequency of the ATG allele at the start-codon SNP by sample category.

Outputs: results/dog10k_summary.tsv, results/dog10k_start_codon.tsv
"""
import csv
import gzip
import re
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
sys.path.insert(0, str(HERE))
from paths import DATA  # noqa: E402
from exonproj import readfa, ref_exons, project  # noqa: E402

D = DATA / "wild-mammal-knockouts" / "cxcl11_canids"
K = D / "dog10k"
OUT = HERE / "results"
WIN = 30   # bp on either side of codon 41


def one(f):
    return list(readfa(f).values())[0]


# --- codon 41 and start codon on canFam4 ---
locf = D / "rna" / "dog_canFam4_cxcl_locus.fa"
hdr = open(locf).readline()
chrom, s1 = re.search(r"(chr\w+):(\d+)-(\d+)", hdr).groups()[:2]
off = int(s1) - 1
EX = ref_exons(one(D / "ref" / "cat_CXCL11_cds.fna"), one(D / "ref" / "cat_CXCL11_region.fna"))
loc = one(locf)
p = project(EX, loc)
assert p["strand"] == "+"
c41 = off + p["codon41_pos"]               # 1-based genomic position of the first base of codon 41
start = off + p["exon_coords"][0][0]       # first base of the start codon
assert p["codon41"] == "TAA" and loc[p["codon41_pos"] - 1:p["codon41_pos"] + 2] == "TAA"
print("canFam4 codon 41", f"{chrom}:{c41}-{c41 + 2}", p["codon41"], "start codon", f"{chrom}:{start}-{start + 2}", p["start"])

# --- samples and categories ---
cat = {r["sampleName"]: r["Category"] for r in csv.DictReader(open(K / "sample_table_v7.txt"), delimiter="\t")}


def vcf(fn):
    head, recs = None, []
    for line in open(fn):
        if line.startswith("##"):
            continue
        f = line.rstrip("\n").split("\t")
        if line.startswith("#CHROM"):
            head = f
        else:
            recs.append(f)
    return head, recs


head, _ = vcf(K / "flankA.vcf")
samples = head[9:]
cats = Counter(cat.get(s, "not_in_table") for s in samples)
print("samples", len(samples), dict(cats))

summary = [("n_samples", len(samples))] + [(f"n_{k}", v) for k, v in sorted(cats.items())]
summary += [("codon41_chrom", chrom), ("codon41_pos", c41), ("codon41_codon", p["codon41"]), ("start_pos", start),
            ("start_codon_reference", p["start"])]

# --- records within +-30 bp of codon 41 ---
lo, hi = c41 - WIN, c41 + 2 + WIN
for name, fn in (("snp", "site_AutoAndXPAR.SNPs.vqsr99.vcf"), ("nonsnp", "site_AutoAndXPAR.nonSNPs.filter.vcf")):
    h, recs = vcf(K / fn)
    assert h is not None and len(h) - 9 == len(samples), f"{fn}: header missing or sample count differs"
    n = 0
    for r in recs:
        pos, ref = int(r[1]), r[3]
        if pos <= hi and pos + len(ref) - 1 >= lo:
            n += 1
    summary.append((f"records_within_{WIN}bp_{name}", n))
    print(fn, "records overlapping window", n, "of", len(recs), "returned")

# --- callable-genome mask ---
inside = None
with gzip.open(K / "PASS.bed.gz", "rt") as fh:
    for line in fh:
        f = line.split("\t")
        if f[0] != chrom:
            continue
        a, b = int(f[1]), int(f[2])          # BED: 0-based start, end exclusive
        if a < c41 and c41 + 2 <= b:
            inside = (a + 1, b)
            break
assert inside, "codon 41 is not inside a callable interval"
summary += [("mask_interval_start", inside[0]), ("mask_interval_end", inside[1])]

# --- call rate and depth at the nearest genotyped SNPs ---
for tag, fn in (("upstream", "flankA.vcf"), ("downstream", "flankB.vcf")):
    h, recs = vcf(K / fn) if tag == "upstream" else (head, vcf(K / fn)[1])
    assert len(recs) == 1, fn
    r = recs[0]
    fmt = r[8].split(":")
    gi, di = fmt.index("GT"), fmt.index("DP")
    called, dps = 0, []
    for g in r[9:]:
        x = g.split(":")
        if x[gi] not in ("./.", ".|.", "."):
            called += 1
        if len(x) > di and x[di] not in (".", ""):
            dps.append(int(x[di]))
    summary += [(f"flank_{tag}_pos", int(r[1])), (f"flank_{tag}_distance_bp", abs(int(r[1]) - c41)),
                (f"flank_{tag}_called", called), (f"flank_{tag}_median_dp", statistics.median(dps))]

# --- start-codon SNP ---
h, recs = vcf(K / "start_SNPs.vcf")
rows = []
for r in recs:
    pos = int(r[1])
    if not (start <= pos <= start + 2):
        continue
    gi = r[8].split(":").index("GT")
    alt, an = Counter(), Counter()
    for s, g in zip(h[9:], r[9:]):
        x = g.split(":")[gi].replace("|", "/")
        if "." in x:
            continue
        k = cat.get(s, "not_in_table")
        a = [int(y) for y in x.split("/")]
        an[k] += len(a)
        alt[k] += sum(1 for y in a if y == 1)
    dogs = ("Breed_Dogs", "Village_Dogs", "Mixed/Other")
    groups = {"All dogs": dogs, "Breed dogs": ("Breed_Dogs",), "Village dogs": ("Village_Dogs",), "Wolves": ("Wolf",),
              "Coyotes": ("Coyote",)}
    for g, ks in groups.items():
        A, N = sum(alt[k] for k in ks), sum(an[k] for k in ks)
        rows.append((pos, r[3], r[4], g, A, N, A / N))
assert rows, "no start-codon SNP record"
with open(OUT / "dog10k_start_codon.tsv", "w") as f:
    f.write("pos\tref\talt\tgroup\talt_alleles\tallele_number\talt_frequency\n")
    for row in rows:
        f.write("\t".join(str(x) for x in row[:6]) + f"\t{row[6]:.6f}\n")
# every Dog10K record in the CXCL11 gene span (for the figure), with the largest alternate-allele frequency
with open(OUT / "dog10k_gene_records.tsv", "w") as f:
    f.write("pos\ttype\tfilter\tref_len\tmax_alt_af\n")
    recs = []
    for typ, fn in (("snp", "gene_AutoAndXPAR.SNPs.vqsr99.tsv"), ("indel", "gene_AutoAndXPAR.nonSNPs.filter.tsv")):
        for line in open(K / fn):
            x = line.rstrip("\n").split("\t")
            info = dict(kv.split("=", 1) for kv in x[7].split(";") if "=" in kv)
            af = max(float(a) for a in info["AF"].split(",") if a != ".")
            recs.append((int(x[1]), typ, x[6], len(x[3]), af))
    for rec in sorted(recs):
        f.write("\t".join(map(str, rec)) + "\n")
with open(OUT / "cxcl11_exons_canfam4.tsv", "w") as f:
    f.write("exon\tstart\tend\n")
    for i, (a, b) in enumerate(p["exon_coords"]):
        f.write(f"{i + 1}\t{off + a}\t{off + b}\n")
summary += [("gene_records", len(recs))]
# fetch_data.sh queries the flanking SNPs at fixed positions; check that they are the nearest Dog10K records (any type or
# filter) on either side of the codon-41 window in the gene span.
before = [x for x in recs if x[0] + x[3] - 1 < lo]
after = [x for x in recs if x[0] > hi]
if not before or not after:
    raise SystemExit("ERROR: no Dog10K record on one side of the codon-41 window")
near = (max(before, key=lambda x: x[0] + x[3] - 1)[0], min(after)[0])
flanks = dict(summary)
if near != (flanks["flank_upstream_pos"], flanks["flank_downstream_pos"]):
    raise SystemExit(f"ERROR: flanking SNPs {flanks['flank_upstream_pos']} and {flanks['flank_downstream_pos']} are not the "
                     f"nearest records outside the window {near}")
with open(OUT / "dog10k_summary.tsv", "w") as f:
    f.write("quantity\tvalue\n")
    for k, v in summary:
        f.write(f"{k}\t{v}\n")
for k, v in summary:
    print(k, v)
for row in rows:
    print(row)
