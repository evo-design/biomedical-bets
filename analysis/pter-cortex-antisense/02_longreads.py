"""Long reads over PTER's annotated last exon: which gene's RNA are they?

For each ENCODE long-read library in inputs/longread_libraries.tsv (region BAMs from fetch_data.sh), every primary
alignment with at least one aligned base in I = chr10:16,511,046-16,513,733 (GRCh38; the interval that GTEx v11 calls
PTER exon 6) is oriented, in this order:
  1. a junction that matches a PTER intron (any current Ensembl PTER transcript, plus the GTEx-model introns) -> PTER;
  2. the C1QL3 intron chr10:16,514,708-16,520,477 -> C1QL3;
  3. other junctions -> the strand of their splice motifs (GT-AG plus, CT-AC minus; majority);
  4. unspliced reads -> alignment strand, used only if alignment and motif strands agree for at least 95% of the
     motif-classifiable spliced reads of that library in chr10:15-18 Mb.
Junctions match exactly for PacBio (corrected reads) and within 5 bp for ONT direct RNA. A library is evaluable with
at least 10 oriented reads. Outputs: results/longread_libraries.tsv (one row per library) and
results/longread_ends.tsv (3' ends of oriented reads in I, for the PacBio cortex libraries and the non-brain controls).
"""
import collections
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
D = DATA / "pter-cortex-antisense"
RES = A / "results"
RES.mkdir(exist_ok=True)

REF0 = 15_000_001
seq = "".join(l.strip() for l in open(D / "ensembl" / "chr10_15000001_18000000.fa") if not l.startswith(">")).upper()
assert len(seq) == 3_000_000


def base(p):
    return seq[p - REF0]


I = (16511046, 16513733)
C1QL3_INTRON = (16514708, 16520477)
g = json.load(open(D / "ensembl" / "PTER_gene.json"))
PTER_INTRONS = set()
for t in g["Transcript"]:
    ex = sorted((e["start"], e["end"]) for e in t["Exon"])
    for a, b in zip(ex[:-1], ex[1:]):
        PTER_INTRONS.add((a[1] + 1, b[0] - 1))
PTER_INTRONS |= {(16437048, 16437356), (16437048, 16484336), (16437491, 16484336), (16484817, 16486351),
                 (16486618, 16505019), (16505161, 16511045), (16486618, 16511045), (16437048, 16486351)}
EX6_INTRONS = {i for i in PTER_INTRONS if i[1] == 16511045}


def match(j, ref, tol):
    return any(abs(j[0] - a) <= tol and abs(j[1] - b) <= tol for a, b in ref)


def motif_strand(j):
    s, e = j
    if not (REF0 <= s and e + 1 < REF0 + 3_000_000):
        return None
    d, a = base(s) + base(s + 1), base(e - 1) + base(e)
    if (d, a) in {("GT", "AG"), ("GC", "AG"), ("AT", "AC")}:
        return "+"
    if (d, a) in {("CT", "AC"), ("CT", "GC"), ("GT", "AT")}:
        return "-"
    return None


def introns(r):
    out, pos = [], r.reference_start
    for op, ln in r.cigartuples:
        if op == 3:
            out.append((pos + 1, pos + ln))
        if op in (0, 2, 3, 7, 8):
            pos += ln
    return out


def overlap_bases(r, lo, hi):
    return sum(max(0, min(b, hi) - max(a, lo - 1)) for a, b in r.get_blocks())


libs = pd.read_csv(A / "inputs" / "longread_libraries.tsv", sep="\t")
rows, ends = [], []
for lib in libs.itertuples(index=False):
    tol = 0 if lib.platform == "pacbio" else 5
    bam = pysam.AlignmentFile(str(D / "lr" / f"{lib.file}.region.bam"))
    agree = disagree = 0
    for r in bam.fetch("chr10", 15_000_000, 18_000_000):
        if r.is_secondary or r.is_supplementary or r.is_unmapped:
            continue
        ms = [m for m in (motif_strand(j) for j in introns(r)) if m]
        if not ms:
            continue
        cnt = collections.Counter(ms)
        if len(cnt) > 1 and cnt["+"] == cnt["-"]:
            continue
        if cnt.most_common(1)[0][0] == ("-" if r.is_reverse else "+"):
            agree += 1
        else:
            disagree += 1
    conc = agree / (agree + disagree) if agree + disagree else float("nan")
    use_aln = conc >= 0.95

    def orient(r, js):
        if any(match(j, PTER_INTRONS, tol) for j in js):
            if any(match(j, [C1QL3_INTRON], tol) for j in js):
                return "conflict"
            return "PTER"
        if any(match(j, [C1QL3_INTRON], tol) for j in js):
            return "C1QL3"
        ms = [m for m in (motif_strand(j) for j in js) if m]
        if ms:
            cnt = collections.Counter(ms)
            if cnt["+"] != cnt["-"]:
                return "PTER" if cnt["+"] > cnt["-"] else "C1QL3"
        if use_aln:
            return "C1QL3" if r.is_reverse else "PTER"
        return "undetermined"

    res = collections.Counter()
    n_c1_junc = n_pt_ex6 = n_full = 0
    seen = set()
    for r in bam.fetch("chr10", 16_430_000, 16_525_000):
        if r.is_secondary or r.is_supplementary or r.is_unmapped or r.query_name in seen:
            continue
        seen.add(r.query_name)
        if overlap_bases(r, *I) == 0:
            continue
        js = introns(r)
        o = orient(r, js)
        res[o] += 1
        if o == "C1QL3":
            end3 = r.reference_start + 1
            if any(match(j, [C1QL3_INTRON], tol) for j in js):
                n_c1_junc += 1
        elif o == "PTER":
            end3 = r.reference_end
            if any(match(j, EX6_INTRONS, tol) for j in js):
                n_pt_ex6 += 1
            if js and all(match(j, PTER_INTRONS, tol) for j in js) and 16436840 <= r.reference_start + 1 <= 16437047:
                n_full += 1
        else:
            continue
        if lib.platform == "pacbio":
            ends.append(dict(set=lib.set, file=lib.file, direction=o, end3=end3))
    nC, nP = res["C1QL3"], res["PTER"]
    rows.append(dict(set=lib.set, experiment=lib.experiment, tissue=lib.tissue, file=lib.file, platform=lib.platform,
                     strand_concordance=conc, concordance_reads=agree + disagree, reads_in_I=sum(res.values()),
                     C1QL3_dir=nC, PTER_dir=nP, undetermined=res["undetermined"], conflict=res["conflict"],
                     c1ql3_frac=nC / (nC + nP) if nC + nP else float("nan"), evaluable=(nC + nP) >= 10,
                     c1ql3_dir_with_c1ql3_junction=n_c1_junc, pter_dir_with_ex6_junction=n_pt_ex6,
                     pter_full_length=n_full))
    print(lib.file, lib.platform, lib.tissue, "C1QL3", nC, "PTER", nP, flush=True)
out = pd.DataFrame(rows)
out.to_csv(RES / "longread_libraries.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(ends).sort_values(["set", "file", "direction", "end3"]).to_csv(RES / "longread_ends.tsv", sep="\t",
                                                                           index=False)
cx = out[(out.set == "dlpfc") & out.evaluable]
print("cortex evaluable", len(cx), "median", cx.c1ql3_frac.median(), "pooled", cx.C1QL3_dir.sum(), cx.PTER_dir.sum())
