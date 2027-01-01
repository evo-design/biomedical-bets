"""CXCL11 RNA in resting (M0) and M1-polarized canine macrophages (Chow et al. 2022, BioProject PRJNA856643).

Inputs: reads of SRR20018883 (M0) and SRR20018880 (M1) aligned with minimap2 (splice:sr) to the canFam4 CXCL9-11 locus
(chr32:39480001-39680000), primary alignments with MAPQ >= 20 (see fetch_data.sh). An alignment counts when it is at
least 40 bases long with at most 3% mismatches and indels. CXCL11 exons come from projecting the cat CXCL11 exons onto
the locus; CXCL10 and CXCL9 coding exons come from miniprot alignments of the cat proteins to the locus.

For each run: exon reads per gene, reads per million streamed reads, the bases read at CXCL11 codon 41 and at the start
codon (all three bases at base quality >= 20), indels in exon 3, and every splice junction in CXCL11. Junctions from the
new donor created by the codon-41 TAA (GTAAGT; the ancestral AAA gives GAAAGT) are translated on both exon-3 haplotypes
seen in the reads to ask whether any restores the reading frame up to the native C-terminus, and each junction read is
assigned to the haplotype it carries (reads_on_haplotype; reads that end before the deletion site are not assigned).

Outputs: results/rna_summary.tsv, results/rna_junctions.tsv, results/rna_bypass.tsv
"""
import re
import sys
from collections import Counter
from pathlib import Path

import pysam
from Bio.Seq import Seq

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
sys.path.insert(0, str(HERE))
from paths import DATA  # noqa: E402
from exonproj import readfa, ref_exons, project  # noqa: E402

D = DATA / "wild-mammal-knockouts" / "cxcl11_canids"
R = D / "rna"
OUT = HERE / "results"
RUNS = [("SRR20018883", "M0"), ("SRR20018880", "M1")]


def one(f):
    return list(readfa(f).values())[0]


loc = one(R / "dog_canFam4_cxcl_locus.fa")
EX11 = ref_exons(one(D / "ref" / "cat_CXCL11_cds.fna"), one(D / "ref" / "cat_CXCL11_region.fna"))
p = project(EX11, loc)
assert p["strand"] == "+"
EX = {"CXCL11": [tuple(x) for x in p["exon_coords"]]}
C41 = (p["codon41_pos"], p["codon41_pos"] + 2)
START = (EX["CXCL11"][0][0], EX["CXCL11"][0][0] + 2)
EX3 = EX["CXCL11"][2]
for line in open(R / "locus_miniprot.gff"):
    f = line.rstrip("\n").split("\t")
    if len(f) < 9 or f[2] != "CDS":
        continue
    m = re.search(r"Target=cat_(CXCL\d+)", f[8])
    EX.setdefault(m.group(1), []).append((int(f[3]), int(f[4])))
for g in EX:
    EX[g] = sorted(EX[g])
print("exons", EX, "codon 41", C41, loc[C41[0] - 1:C41[1]], "start", START, loc[START[0] - 1:START[1]])
DONOR = C41[0] - 1                                  # first intron base of a junction that removes the TAA
assert loc[DONOR - 1:DONOR + 5] == "GTAAGT", loc[DONOR - 1:DONOR + 5]
CANON = {(EX["CXCL11"][i][1] + 1, EX["CXCL11"][i + 1][0] - 1) for i in range(3)}


def ok(a):
    if a.is_unmapped or a.is_secondary or a.is_supplementary or a.mapping_quality < 20:
        return False
    al = a.query_alignment_length
    if al < 40:
        return False
    nm = a.get_tag("NM") if a.has_tag("NM") else 0
    return nm / al <= 0.03


def overl(bl, iv):
    return any(s <= iv[1] and e >= iv[0] for s, e in bl)


rows, jrows, deletion_site, donor_reads = [], [], None, []
for run, state in RUNS:
    bam = pysam.AlignmentFile(str(R / f"{run}.bam"))
    nreads = int(open(R / f"{run}.nreads").read().split()[1])
    cnt, c41, st, ex3ind, junc = Counter(), Counter(), Counter(), Counter(), Counter()
    ex3n = ex3w = 0
    for a in bam.fetch():
        if not ok(a):
            continue
        bl = [(s + 1, e) for s, e in a.get_blocks()]
        for g, exs in EX.items():
            hit = [i for i, iv in enumerate(exs) if overl(bl, iv)]
            if hit:
                cnt[g] += 1
                for i in hit:
                    cnt[f"{g}_e{i+1}"] += 1
        if not any(overl(bl, iv) for iv in EX["CXCL11"]):
            continue
        pairs = {r + 1: q for q, r in a.get_aligned_pairs(matches_only=True)}
        seq, qual = a.query_sequence, a.query_qualities

        def codon(iv):
            ps = range(iv[0], iv[1] + 1)
            if all(x in pairs for x in ps) and all(qual[pairs[x]] >= 20 for x in ps):
                return "".join(seq[pairs[x]] for x in ps)
            return None
        c = codon(C41)
        if c:
            c41[c] += 1
        s = codon(START)
        if s:
            st[s] += 1
        if overl(bl, EX3):
            ex3n += 1
            rp, found = a.reference_start + 1, False
            for op, ln in a.cigartuples:
                if op in (0, 7, 8):
                    rp += ln
                elif op == 2:
                    if EX3[0] <= rp <= EX3[1]:
                        ex3ind[(f"D{ln}", rp)] += 1
                        found = True
                    rp += ln
                elif op == 3:
                    rp += ln
                elif op == 1 and EX3[0] <= rp <= EX3[1]:
                    ex3ind[(f"I{ln}", rp)] += 1
                    found = True
            ex3w += found
        rp = a.reference_start + 1
        rj, rdel = [], set()
        for op, ln in a.cigartuples:
            if op == 3:
                junc[(rp, rp + ln - 1)] += 1
                rj.append((rp, rp + ln - 1))
            if op == 2:
                rdel.add((f"D{ln}", rp))
            if op in (0, 2, 3, 7, 8):
                rp += ln
        for j in rj:
            if j[0] == DONOR:   # keep what is needed to assign this junction read to an exon-3 haplotype
                donor_reads.append((run, j, frozenset(rdel), tuple(bl)))
    stops = {"TAA", "TAG", "TGA"}
    e13 = {g: sum(cnt[f"{g}_e{i}"] for i in (1, 2, 3)) for g in ("CXCL11", "CXCL10")}
    donor = sum(v for (s, e), v in junc.items() if s == DONOR)
    top_ind = ex3ind.most_common(1)[0] if ex3ind else ((None, None), 0)
    if state == "M1":
        deletion_site = top_ind[0][1]
        deletion_key = top_ind[0]
    rows.append(dict(run=run, state=state, reads_streamed=nreads,
                     CXCL11_exon_reads=cnt["CXCL11"], CXCL10_exon_reads=cnt["CXCL10"], CXCL9_exon_reads=cnt["CXCL9"],
                     CXCL11_per_million=cnt["CXCL11"] / nreads * 1e6, CXCL10_per_million=cnt["CXCL10"] / nreads * 1e6,
                     ratio_CXCL11_CXCL10_exons1to3=(e13["CXCL11"] / e13["CXCL10"]) if e13["CXCL10"] else "NA",
                     codon41_reads=sum(c41.values()), codon41_TAA=c41["TAA"],
                     codon41_other_stop=sum(v for k, v in c41.items() if k in stops and k != "TAA"),
                     codon41_sense=sum(v for k, v in c41.items() if k not in stops),
                     start_reads=sum(st.values()), start_AAG=st["AAG"], start_ATG=st["ATG"],
                     exon3_reads=ex3n, exon3_reads_with_indel=ex3w,
                     exon3_top_indel=f"{top_ind[0][0]}@{top_ind[0][1]}" if top_ind[1] else "none", exon3_top_indel_reads=top_ind[1],
                     donor41_junction_reads=donor, crossing_codon41=sum(c41.values()) + donor))
    for (s, e), v in sorted(junc.items()):
        jrows.append((run, state, s, e, v, int((s, e) in CANON), int(s == DONOR)))

with open(OUT / "rna_summary.tsv", "w") as f:
    cols = list(rows[0].keys())
    f.write("\t".join(cols) + "\n")
    for r in rows:
        f.write("\t".join(f"{r[c]:.4f}" if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")
with open(OUT / "rna_junctions.tsv", "w") as f:
    f.write("run\tstate\tintron_start\tintron_end\treads\tcanonical\tfrom_codon41_donor\n")
    for r in jrows:
        f.write("\t".join(map(str, r)) + "\n")

# --- translate every junction from the new donor (M1 run), on the reference exon-3 haplotype and on the 1-bp deletion
E1, E2, E3, E4 = EX["CXCL11"]
E4x = (E4[0], E4[1] + 300)     # read past the reference stop into the 3' region


def seg(a, b, d):
    return "".join(loc[x - 1] for x in range(a, b + 1) if not (d and x == deletion_site))


m1 = [r for r in jrows if r[1] == "M1" and r[6]]
# exon-3 haplotype of each M1 junction read: 1 if it carries the exon-3 deletion seen in most reads, 0 if an aligned
# block covers the deletion site without it, unknown if the read does not reach the site
hap = Counter()
for run, j, rdel, bl in donor_reads:
    if run != "SRR20018880":
        continue
    if deletion_key in rdel:
        hap[(j, 1)] += 1
    elif any(a0 <= deletion_site <= a1 for a0, a1 in bl):
        hap[(j, 0)] += 1
brow = []
for _, _, s, e, n, _, _ in m1:
    acc = e + 1
    for d in (False, True):
        nh = hap[((s, e), int(d))]
        if acc <= E3[1]:
            ex = [E1, (E2[0], s - 1), (acc, E3[1]), E4x]
        elif acc == E4[0]:
            ex = [E1, (E2[0], s - 1), E4x]
        else:
            brow.append((s, e, n, int(d), nh, "outside", 0, 0))   # acceptor outside CXCL11: no CXCL11 C-terminus
            continue
        cds = "ATG" + "".join(seg(x, y, d) for x, y in ex)[3:]   # most favorable case: ATG start allele
        prot = str(Seq(cds[:len(cds) // 3 * 3]).translate()).split("*")[0]
        native = "RMNFLK" in prot     # native C-terminal motif of canid CXCL11 exon 4
        brow.append((s, e, n, int(d), nh, "in_frame" if native else "out_of_frame", len(prot), prot.count("C")))
with open(OUT / "rna_bypass.tsv", "w") as f:
    f.write("intron_start\tintron_end\treads\tdeletion_haplotype\treads_on_haplotype\tframe\tprotein_length\tcysteines\n")
    for r in brow:
        f.write("\t".join(map(str, r)) + "\n")
for r in rows:
    print(r)
for r in brow:
    print(r)
