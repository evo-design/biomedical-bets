"""Per-sample coverage files (bigWig, Gencode v10 pipeline) of the late-fetal samples, their matrix partners and
controls: mean coverage in 10-kb bins over chromosomes 1-22, X and Y, compared between every pair of files.
Also checks that the specimen identifiers used for the late-fetal donors and partners carry the same set of brain
regions in the coverage listing as the donors do in the v10 gene matrix.
Inputs: DATA/allen/bigwig/*.bw, DATA/allen/listing_v10_bigwig.html, DATA/releases/v10_genes.zip (metadata only).
Outputs: results/specimen_map.tsv, bigwig_files.tsv, bigwig_pairs.tsv."""
import collections
import hashlib
import itertools
import re

import numpy as np
import pandas as pd
import pyBigWig

from common import D, PAIRS, RES, load

# specimen identifiers of the coverage files, matched to v10 donors by their sets of brain regions (checked below).
# The match is unique except for HSB172, whose region set is also that of the 11-year-old donor (H376.IX.50); its
# three files that copy late-fetal files (ITC, V1C, AMY) are the regions the matrix pairs with the 3-year-old.
SPEC = {"H376.V.51": "HSB169", "H376.V.52": "HSB168", "H376.VIII.54": "HSB172", "H376.IIB.52": "HSB113",
        "H376.IIIA.52": "HSB103"}
listing = open(D / "allen" / "listing_v10_bigwig.html").read()
bw_struct = collections.defaultdict(set)
for f in sorted(set(re.findall(r'href="\./([^"]+\.bw)"', listing))):
    h, s = f[:-3].split(".", 1)
    bw_struct[h].add(s)
cm, _, _ = load("v10_genes", values=False)
dstruct = cm.groupby("donor_name").structure_acronym.agg(lambda x: set(x))
dage = cm.groupby("donor_name").age.first()
rows = []
for d, h in SPEC.items():
    a, b = dstruct[d], bw_struct[h]
    same_set = [k for k, v in bw_struct.items() if v == b]
    fits = [k for k, v in dstruct.items() if v <= b and len(v) == len(a)]   # matrix donors that fit as well as d
    rows.append(dict(donor=d, age=dage[d], specimen=h,
                     regions_matrix=",".join(sorted(a)), regions_coverage=",".join(sorted(b)),
                     matrix_subset_of_coverage=a <= b, only_in_coverage=",".join(sorted(b - a)),
                     n_specimens_with_this_region_set=len(same_set),
                     matrix_donors_fitting_equally=",".join(f"{k} ({dage[k]})" for k in sorted(fits))))
sm = pd.DataFrame(rows)
sm.to_csv(RES / "specimen_map.tsv", sep="\t", index=False)
print(sm.to_string(), flush=True)
assert sm.matrix_subset_of_coverage.all()

files = sorted(p.stem for p in (D / "allen" / "bigwig").glob("*.bw"))
assert len(files) == 22, files
vec, info = {}, []
for f in files:
    p = D / "allen" / "bigwig" / f"{f}.bw"
    h = hashlib.sha256(p.read_bytes()).hexdigest()
    b = pyBigWig.open(str(p))
    c = b.chroms()
    v = []
    for ch in [f"chr{i}" for i in list(range(1, 23)) + ["X", "Y"]]:
        nb = c.get(ch, 0) // 10000
        if nb:
            s = b.stats(ch, 0, nb * 10000, nBins=nb, type="mean", exact=True)
            v.append(np.array([x if x is not None else 0.0 for x in s]))
    vec[f] = np.concatenate(v)
    info.append(dict(file=f, sha256=h, bytes=p.stat().st_size, bases_covered=b.header()["nBasesCovered"]))
    b.close()
    print(f, flush=True)
pd.DataFrame(info).to_csv(RES / "bigwig_files.tsv", sep="\t", index=False)

# flagged pairs: the four matrix pairs (common.PAIRS) in coverage-file names, plus the one pair outside the matrix that
# the all-pairs scan finds (26 pcw cerebellum, which has no v10 matrix column); labels carry the matrix donor ages
SAGE = {h: dage[d] for d, h in SPEC.items()}
fname = lambda col: f"{SPEC[col.split('|')[0]]}.{col.split('|')[1]}"
FLAG = {}
for a, b in [(fname(x), fname(y)) for x, y in PAIRS] + [("HSB168.CBC", "HSB103.STR")]:
    (sa, ra), (sb, rb) = a.split(".", 1), b.split(".", 1)
    FLAG[(a, b)] = f"{SAGE[sa]} {ra} / {SAGE[sb]} {rb}"
out = []
for a, b in itertools.combinations(files, 2):
    x, y = vec[a], vec[b]
    m = (x > 0) | (y > 0)
    r = float(np.corrcoef(np.log2(x[m] + 0.01), np.log2(y[m] + 0.01))[0, 1])
    lab = FLAG.get((a, b)) or FLAG.get((b, a)) or ""
    out.append(dict(a=a, b=b, flagged=bool(lab), pair=lab, n_bins=int(m.sum()), r_log2=r,
                    frac_bins_equal=float(np.mean(x[m] == y[m])), files_identical=info[files.index(a)]["sha256"] == info[files.index(b)]["sha256"]))
out = pd.DataFrame(out)
out.to_csv(RES / "bigwig_pairs.tsv", sep="\t", index=False, float_format="%.7f")
print(out.sort_values("r_log2", ascending=False).head(10).to_string(), flush=True)
