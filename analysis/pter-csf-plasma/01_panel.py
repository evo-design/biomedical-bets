"""Step 1. 1000 Genomes European panel around PTER: phase the tag allele rs12572781-A against the two markers of its
backgrounds (rs10795395-G, common; rs28876746-A, rarer), pick a non-palindromic proxy for rs10795395-G, and write
pairwise LD among the markers.

Inputs: data/<slug>/1kg/region.vcf, phase3_2504.panel. Outputs: data/<slug>/work/eur_panel.npz (cache),
results/haplotype_counts.tsv, results/marker_ld.tsv, results/b_proxy.tsv."""
import numpy as np

from common import KG, MARK, PAL, RES, WORK, dosage, load, get, load_1kg

RES.mkdir(exist_ok=True)
WORK.mkdir(parents=True, exist_ok=True)

variants, H, samples = load_1kg("EUR")
np.savez_compressed(WORK / "eur_panel.npz", pos=np.array([v[0] for v in variants]), ref=np.array([v[1] for v in variants]),
                    alt=np.array([v[2] for v in variants]), vid=np.array([v[3] for v in variants]), H=H)
D = dosage(H).astype(float)
print(f"1000 Genomes EUR: {len(samples)} unrelated samples, {H.shape[1]} haplotypes, {len(variants)} biallelic SNVs")

vidx = {}
for i, v in enumerate(variants):
    vidx.setdefault(v[0], []).append(i)


def find(pos, ref, alt):
    for i in vidx.get(pos, []):
        if variants[i][1] == ref and variants[i][2] == alt:
            return i, 1
        if variants[i][1] == alt and variants[i][2] == ref:
            return i, -1
    raise RuntimeError(f"marker {pos} {ref}>{alt} not in the 1000 Genomes region")


idx = {}
hap = {}
for m, (pos, ref, alt) in MARK.items():
    i, s = find(pos, ref, alt)
    idx[m] = (i, s)
    hap[m] = H[i] if s == 1 else 1 - H[i]     # 1 = carries the named allele

a, b, c, d = hap["A"], hap["B"], hap["C"], hap["D"]
counts = [
    ("A with B (common background)", int(((a == 1) & (b == 1) & (c == 0)).sum())),
    ("A with C (rarer background)", int(((a == 1) & (c == 1) & (b == 0)).sum())),
    ("A with B and C", int(((a == 1) & (b == 1) & (c == 1)).sum())),
    ("A alone", int(((a == 1) & (b == 0) & (c == 0)).sum())),
    ("B without A", int(((a == 0) & (b == 1)).sum())),
    ("C without A", int(((a == 0) & (c == 1)).sum())),
    ("none of A, B, C", int(((a == 0) & (b == 0) & (c == 0)).sum())),
    ("D on A with B", int(((a == 1) & (b == 1) & (d == 1)).sum())),
    ("D on A with C", int(((a == 1) & (c == 1) & (d == 1)).sum())),
    ("D on none of A, B, C", int(((a == 0) & (b == 0) & (c == 0) & (d == 1)).sum())),
    ("haplotypes", int(H.shape[1])),
    ("samples", len(samples)),
]
with open(RES / "haplotype_counts.tsv", "w") as fo:
    fo.write("haplotype\tcount\n")
    for k, v in counts:
        fo.write(f"{k}\t{v}\n")
        print(f"  {k}: {v}")


def r_hapdos(x, y):
    """Dosage correlation of two named alleles (rows of hap-coded arrays)."""
    dx, dy = x[0::2] + x[1::2], y[0::2] + y[1::2]
    return float(np.corrcoef(dx, dy)[0, 1])


with open(RES / "marker_ld.tsv", "w") as fo:
    fo.write("marker1\tmarker2\tr\tr2\tfreq1\tfreq2\n")
    for m1 in "ABCD":
        for m2 in "ABCD":
            if m1 < m2:
                r = r_hapdos(hap[m1], hap[m2])
                fo.write(f"{m1}\t{m2}\t{r:+.4f}\t{r * r:.4f}\t{hap[m1].mean():.4f}\t{hap[m2].mean():.4f}\n")

# Non-palindromic proxy for B (present in the four key studies), as in the haplotype analysis it is reproduced from.
key = ["CSF_NABA", "cortex_NABA", "CLSA_NABA", "GCKDp_NABA"]
S = {k: load(k) for k in key}
bd = b[0::2] + b[1::2]
cands = []
for i, (pos, ref, alt, vid) in enumerate(variants):
    if i == idx["B"][0] or {ref, alt} in PAL:
        continue
    x = D[i]
    if x.std() == 0:
        continue
    rb = float(np.corrcoef(x, bd)[0, 1])
    if rb ** 2 < 0.95:
        continue
    if all(get(S[k], pos, ref, alt) is not None for k in key):
        cands.append((round(rb ** 2, 6), -pos, i, rb))
cands.sort(reverse=True)
if not cands:
    raise SystemExit("no non-palindromic proxy for rs10795395-G with r2 >= 0.95 in the four key studies")
_, _, ib, rb = cands[0]
pos, ref, alt, vid = variants[ib]
allele = alt if rb > 0 else ref
other = ref if rb > 0 else alt
bp = H[ib] if rb > 0 else 1 - H[ib]
with open(RES / "b_proxy.tsv", "w") as fo:
    fo.write("pos\tref\talt\tproxy_allele\tother_allele\tr_with_B\tr_with_A\tr_with_C\tr_with_D\tn_candidates\n")
    fo.write(f"{pos}\t{ref}\t{alt}\t{allele}\t{other}\t{rb:+.4f}\t{r_hapdos(bp, a):+.4f}\t{r_hapdos(bp, c):+.4f}\t"
             f"{r_hapdos(bp, d):+.4f}\t{len(cands)}\n")
print(f"B proxy: {pos} {allele} (r with B {rb:+.4f}, with A {r_hapdos(bp, a):+.4f})")
