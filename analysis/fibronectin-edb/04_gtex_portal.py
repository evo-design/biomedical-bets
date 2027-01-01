#!/usr/bin/env python3
"""Independent alignment check: the EDB share from the GTEx portal v8 junction table (the consortium's own STAR 2-pass
alignment; intron coordinates, 1-based), compared per sample and per tissue with the recount3 values of 02_shares.py.

The three FN1 rows are extracted with zcat and grep (the table is 4.2 GB compressed), then the share is computed with the
same rules. The portal table is not stranded; the three junctions are canonical FN1 junctions on the minus strand.
Outputs: DATA/fibronectin-edb/gtex_portal/fn1_rows.tsv, results/portal_vs_recount3.tsv, results/n04.json
"""
import subprocess
from scipy import stats
from common import *

GCT = GTEXP / "GTEx_Analysis_2017-06-05_v8_STARv2.5.3a_junctions.gct.gz"
key = lambda j: f"{CHROM}_{j[0]}_{j[1]}"
names = {key(v): k for k, v in J.items()}
pat = "|".join(f"^{n}\\s" for n in names)
with gzip.open(GCT, "rt") as f:
    f.readline(), f.readline()
    header = f.readline().rstrip("\n")
out = subprocess.run(f"zcat {GCT} | grep -E '{pat}'", shell=True, capture_output=True, text=True, check=True).stdout
rows_path = GTEXP / "fn1_rows.tsv"
with open(rows_path, "w") as f:
    f.write(header + "\n" + out)
E = pd.read_csv(rows_path, sep="\t", index_col=0).drop(columns="Description")
if sorted(E.index) != sorted(names):
    raise SystemExit(f"expected rows {sorted(names)}, got {sorted(E.index)}")
P = pd.DataFrame({names[i]: E.loc[i].astype(float) for i in E.index})
P["inc"] = (P.inc1 + P.inc2) / 2
P["den"] = P.inc + P.skip
P["share"] = np.where(P.den >= MIN_INF, P.inc / P.den.where(P.den > 0, 1), np.nan)
P.index.name = "SAMPID"

S = pd.read_csv(RES / "sample_shares.tsv.gz", sep="\t", low_memory=False)
S = S[S.source == "GTEx"].groupby(["SAMPID", "group"], as_index=False)[["inc1", "inc2", "skip"]].sum()
S["inc"] = (S.inc1 + S.inc2) / 2
S["den"] = S.inc + S.skip
S["share"] = np.where(S.den >= MIN_INF, S.inc / S.den.where(S.den > 0, 1), np.nan)
both = P.reset_index().merge(S, on="SAMPID", suffixes=("_portal", "_rc3"))
rows = []
for t, d in both.groupby("group"):
    a = d[d.share_portal.notna()]
    b = d[d.share_rc3.notna()]
    ab = d[d.share_portal.notna() & d.share_rc3.notna()]
    if len(a) < MIN_N or len(b) < MIN_N:
        continue
    rows.append({"tissue": t, "n_portal": int(len(a)), "median_portal": float(a.share_portal.median()),
                 "n_recount3": int(len(b)), "median_recount3": float(b.share_rc3.median()),
                 "rho_per_sample": float(stats.spearmanr(ab.share_portal, ab.share_rc3).statistic)})
T = pd.DataFrame(rows).sort_values("tissue").reset_index(drop=True)
T.to_csv(RES / "portal_vs_recount3.tsv", sep="\t", index=False, float_format="%.6g")
N = {"n_samples_portal": int(len(P)), "n_matched": int(len(both)), "n_tissues": int(len(T)),
     "tissue_medians_rho": float(stats.spearmanr(T.median_portal, T.median_recount3).statistic),
     "median_abs_diff_points": float(100 * (T.median_portal - T.median_recount3).abs().median())}
for t in list(ORGANS) + ["Artery - Aorta", "Liver"]:
    r = T.set_index("tissue").loc[t]
    N[t] = {k: float(v) for k, v in r.items()}
    m, lo, hi = boot_median(both.loc[(both.group == t) & both.share_portal.notna(), "share_portal"])
    N[t]["ci_portal"] = [lo, hi]
N["organ_rho_range"] = [min(N[t]["rho_per_sample"] for t in ORGANS), max(N[t]["rho_per_sample"] for t in ORGANS)]
dump(N, RES / "n04.json")
print(T.to_string())
print(json.dumps(N, indent=1))
