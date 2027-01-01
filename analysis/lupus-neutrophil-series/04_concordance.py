"""Pairwise genotype concordance at expressed coding SNPs, from the private per-run allele counts of 02_reads_geno.py.

Genotype call per run and site (two most common alleles, depth >= 10 and >= 90% of all reads at the site):
hom-ref if alt fraction < 0.10, het if 0.20-0.80, hom-alt if > 0.90, otherwise no call.
Site panel (defined within the 119 genotyped runs, because the reads come from these samples only): positions where
some run shows a non-reference allele in >= 3 reads and >= 20% of reads; kept if called in >= 10 runs, with >= 2
carriers and >= 2 hom-ref runs, and het in <= 80% of called runs (paralog and mapping artefacts).
Concordance of a pair = fraction of sites called in both with identical genotypes; a pair is evaluable with >= 200
shared sites. Calls: >= 0.90 same person; <= 0.75 distinct; in between indeterminate.
Only pairwise fractions and counts of shared sites are written. The per-run allele counts are deleted at the end
(set LNS_KEEP_PRIVATE=1 to keep them).
Writes results/concordance.tsv, results/concordance_nshared.tsv, results/concordance_pairs.tsv.gz,
results/concordance_summary.json.
"""
import itertools
import json
import os
import shutil
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import PRIVATE, REF, RES

man = pd.read_csv(RES / "run_manifest.tsv", sep="\t", dtype={"library": str})
man = man[man.genotype == 1].copy()
man["label"] = man.series + "|" + man.library
missing = [r for r in man.run if not (PRIVATE / f"{r}.npz").exists()]
if missing:
    raise RuntimeError(f"allele counts missing for {len(missing)} runs: {missing[:5]}")
print("runs:", len(man), man.series.value_counts().to_dict(), flush=True)

seqs, cur = [], []
for line in open(REF / "mane_cds_auto.fa"):
    if line.startswith(">"):
        if cur:
            seqs.append("".join(cur))
            cur = []
    else:
        cur.append(line.strip())
seqs.append("".join(cur))
lens = np.array([len(s) for s in seqs])
off = np.concatenate([[0], np.cumsum(lens)[:-1]])
code = np.full(256, 4, dtype=np.int8)
for i, b in enumerate(b"ACGT"):
    code[b] = i
refall = code[np.frombuffer("".join(seqs).encode(), dtype=np.uint8)]

def load(run):
    """Global positions (sorted) and A/C/G/T counts of one run; one run in memory at a time."""
    z = np.load(PRIVATE / f"{run}.npz")
    g = off[z["c"].astype(np.int64)] + z["p"].astype(np.int64)
    o = np.argsort(g, kind="stable")
    return g[o], z["n"].astype(np.int32)[o]


cand = []
for r in man.run:  # pass 1: candidate variant positions
    g, n = load(r)
    ref = refall[g]
    ok = ref < 4
    nr = n.copy()
    nr[np.arange(len(g)), np.where(ok, ref, 0)] = 0
    alt_n = nr.max(1)
    cand.append(g[ok & (alt_n >= 3) & (alt_n >= 0.2 * n.sum(1))])
cand = np.unique(np.concatenate(cand))
CNT = np.zeros((len(man), len(cand), 4), dtype=np.int32)
for i, r in enumerate(man.run):  # pass 2: counts at the candidate positions
    g, n = load(r)
    idx = np.searchsorted(g, cand)
    idx[idx >= len(g)] = 0
    hit = g[idx] == cand
    CNT[i, hit] = n[idx[hit]]
ref = refall[cand]
tba = CNT.sum(0)
tba[np.arange(len(cand)), ref] = -1
alt = tba.argmax(1)
R = CNT[:, np.arange(len(cand)), ref]
Aa = CNT[:, np.arange(len(cand)), alt]
T = CNT.sum(2)
d2 = R + Aa
af = np.where(d2 > 0, Aa / np.maximum(d2, 1), np.nan)
G = np.full(R.shape, -1, dtype=np.int8)
valid = (d2 >= 10) & (d2 >= 0.9 * T)
G[valid & (af < 0.10)] = 0
G[valid & (af >= 0.20) & (af <= 0.80)] = 1
G[valid & (af > 0.90)] = 2
ncall = (G >= 0).sum(0)
keep = (ncall >= 10) & (((G == 1) | (G == 2)).sum(0) >= 2) & ((G == 0).sum(0) >= 2) & ((G == 1).sum(0) <= 0.8 * ncall)
G = G[:, keep]
del CNT, R, Aa, T, af
C = (G >= 0).astype(np.float32)
shared = C @ C.T
eq = sum(((G == v).astype(np.float32) @ (G == v).astype(np.float32).T) for v in (0, 1, 2))
conc = np.where(shared > 0, eq / np.maximum(shared, 1), np.nan)
labels = man.label.tolist()
CM = pd.DataFrame(np.round(conc, 4), index=labels, columns=labels)
NM = pd.DataFrame(shared.astype(int), index=labels, columns=labels)
CM.to_csv(RES / "concordance.tsv", sep="\t")
NM.to_csv(RES / "concordance_nshared.tsv", sep="\t")
del G

# ------------------------------------------------------------------ summary
ser = dict(zip(man.label, man.series))
uw = lambda l: ser[l] in ("GSE326777", "GSE261866")  # noqa: E731  (the two series from one centre)
rows = []
for a, b in itertools.combinations(labels, 2):
    t = "within_GSE293224" if (not uw(a) and not uw(b)) else ("within_GSE261866_GSE326777" if uw(a) and uw(b) else "cross_cohort")
    rows.append((a, b, t, float(CM.loc[a, b]), int(NM.loc[a, b])))
P = pd.DataFrame(rows, columns=["a", "b", "type", "conc", "n_shared"])
P.sort_values(["a", "b"]).to_csv(RES / "concordance_pairs.tsv.gz", sep="\t", index=False, float_format="%.4f")
out = {"runs": len(labels), "candidate_positions": int(len(cand)), "panel_sites": int(keep.sum()), "pairs": len(P),
       "pairs_evaluable": int((P.n_shared >= 200).sum()), "shared_sites_median": float(P.n_shared.median()),
       "shared_sites_min": int(P.n_shared.min())}
# Positive controls: every pair of genotyped runs that shares >= 99% of read names (the within-series duplicate and the
# libraries re-deposited in GSE326777). 05_people.py, which runs after this step, derives these pairs from the reads
# (results/reads_261866_vs_326777.tsv, results/reads_within.tsv); 07_numbers.py asserts that the two lists agree.
pos = [("GSE261866|1235188", "GSE261866|1235189"), ("GSE261866|1235188", "GSE326777|NEU_SLE_SLE1301N"),
       ("GSE261866|1235189", "GSE326777|NEU_SLE_SLE1301N"), ("GSE261866|1164719", "GSE326777|NEU_HC_HC41"),
       ("GSE261866|1139557", "GSE326777|NEU_SLE_SLE1324"), ("GSE261866|1235190", "GSE326777|NEU_SLE_SLE1237N")]
out["calib_same_reads_pairs"] = [[a, b, float(CM.loc[a, b]), int(NM.loc[a, b])] for a, b in pos]
cc = P[P.type == "cross_cohort"]
out["calib_cross_cohort"] = {"n": int(len(cc)), "frac_le_075": float((cc.conc <= 0.75).mean()),
                             "median": float(cc.conc.median()), "q99": float(cc.conc.quantile(0.99)), "max": float(cc.conc.max())}
out["calibration_pass"] = bool(all(x[2] >= 0.90 and x[3] >= 200 for x in out["calib_same_reads_pairs"])
                               and out["calib_cross_cohort"]["frac_le_075"] >= 0.95)
g293 = [l for l in labels if ser[l] == "GSE293224"]
out["mislabelled"] = {}
for u in ("GSE293224|UHC-09", "GSE293224|UHC-16", "GSE293224|UHC-20"):
    row = CM.loc[u, [x for x in g293 if x != u]].astype(float)
    asle = [x for x in row.index if "aSLE-UOL" in x]
    out["mislabelled"][u] = {"max_any": float(row.max()), "argmax_any": row.idxmax(), "max_adult_sle": float(row[asle].max()),
                             "min_shared_sites": int(NM.loc[u, [x for x in g293 if x != u]].min())}
same = P[(P.n_shared >= 200) & (P.conc >= 0.90)].sort_values("conc", ascending=False)
out["same_person_pairs"] = same[["a", "b", "conc", "n_shared"]].values.tolist()
other = P[P.conc < 0.90]
out["max_other_pair"] = float(other.conc.max())
out["min_same_pair"] = float(same.conc.min())
for t, g in other.groupby("type"):
    out[f"others_{t}"] = {"n": int(len(g)), "median": float(g.conc.median()), "q99": float(g.conc.quantile(0.99)),
                          "max": float(g.conc.max()), "n_075_090": int(((g.conc > 0.75) & (g.conc < 0.90)).sum())}
h = P[(P.a == "GSE261866|1235197") | (P.b == "GSE261866|1235197")].sort_values("conc", ascending=False).iloc[0]
out["hc_pmn12_best"] = [h.a, h.b, float(h.conc), int(h.n_shared)]
json.dump(out, open(RES / "concordance_summary.json", "w"), indent=1, sort_keys=True)
print(json.dumps(out, indent=1, sort_keys=True))
if os.environ.get("LNS_KEEP_PRIVATE") != "1":
    shutil.rmtree(PRIVATE)
    print("private allele counts deleted")
