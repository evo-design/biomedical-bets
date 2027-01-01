"""The same haplotype in UK Biobank: coffee intake (Pan-UK Biobank, European ancestry) and strawberry liking
(May-Wilson et al. 2022). Tests whether 3S behaves as the union model predicts (3S z = r(lead, 3S) x lead z) or as
an 84F-only model predicts (3S z = r(84F, 3S) x 84F z), and compares coding-allele models by joint chi-square.

Outputs (results/):
  ukb_coffee.tsv        per-allele EUR effects for coffee intake (field 1498), z per 1000 Genomes alt allele
  ukb_models.tsv        union and 84F-only predictions for 3S, and joint chi-square of competing models
  strawberry_liking.tsv lead and 3S z for strawberry liking, and 3S conditional on the lead
"""
import gzip
import math
import sys
from pathlib import Path

import numpy as np
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, RES, VAR, corr, idx_of, joint_chi2, load_haps  # noqa: E402

d = load_haps()
eur = d["superpop"] == "EUR"
X = d["H"][:, eur].astype(float)
keys = ["lead", "84F", "3S", "M10_I313T", "M10_fs116", "M1_fs143", "M11_Y126X", "M9_K270R"]
I = {k: idx_of(d, k) for k in keys}

# ---- Pan-UKBB coffee intake: z per 1000 Genomes alt allele (Pan-UKBB alt = 1000 Genomes alt where alleles agree)
pan = {}
with gzip.open(DL / "panukbb" / "continuous-1498-both_sexes.chr11_56200000_56450000.tsv.gz", "rt") as f:
    hdr = f.readline().lstrip("#").rstrip("\n").split("\t")
    ix = {h: i for i, h in enumerate(hdr)}
    for line in f:
        p = line.rstrip("\n").split("\t")
        pan[(int(p[ix["pos"]]), p[ix["ref"]], p[ix["alt"]])] = p
rows, z = [], {}
for k in keys:
    i = I[k]
    rec = pan.get((int(d["pos"][i]), str(d["ref"][i]), str(d["alt"][i])))
    if rec is None:
        raise ValueError(f"{k} not found in the Pan-UKBB extract")
    b, se, af = float(rec[ix["beta_EUR"]]), float(rec[ix["se_EUR"]]), float(rec[ix["af_EUR"]])
    z[k] = b / se
    rows.append((k, VAR[k][0], int(d["pos"][i]), str(d["ref"][i])[:12], str(d["alt"][i])[:12], af, b, se, z[k]))
with open(RES / "ukb_coffee.tsv", "w") as f:
    f.write("variant\trsid\tpos37\tref\talt\taf_eur\tbeta_eur\tse_eur\tz\n")
    for r in rows:
        f.write("\t".join(f"{v:.6g}" if isinstance(v, float) else str(v) for v in r) + "\n")

r_l3 = corr(X[I["lead"]], X[I["3S"]])
r_f3 = corr(X[I["84F"]], X[I["3S"]])
zv = np.array([z.get(k, np.nan) for k in keys])
Iv = {k: j for j, k in enumerate(keys)}
Xk = X[[I[k] for k in keys]]


def jc(ks):
    return joint_chi2(Xk, zv, [Iv[k] for k in ks])[0]


m = [("pred_3S_union", r_l3 * z["lead"], ""), ("pred_3S_84F_only", r_f3 * z["84F"], ""), ("obs_3S", z["3S"], "")]
c_pair = jc(["84F", "3S"])
R3 = np.corrcoef(Xk[[Iv["84F"], Iv["3S"], Iv["lead"]]])
m.append(("pred_lead_from_pair", float(R3[2, :2] @ np.linalg.solve(R3[:2, :2], zv[[Iv["84F"], Iv["3S"]]])), ""))
for name, ks in [("chi2_lead", ["lead"]), ("chi2_OR5M3_pair", ["84F", "3S"]), ("chi2_OR5M10_pair", ["M10_I313T", "M10_fs116"]),
                 ("chi2_frameshift_pair", ["M1_fs143", "M10_fs116"])]:
    m.append((name, jc(ks), ""))
for name, base in [("delta_add_OR5M3_to_OR5M10_pair", ["M10_I313T", "M10_fs116"]),
                   ("delta_add_OR5M3_to_frameshift_pair", ["M1_fs143", "M10_fs116"])]:
    dc = jc(base + ["84F", "3S"]) - jc(base)
    m.append((name, dc, f"{chi2.sf(dc, 2):.4e}"))
for name, add in [("delta_add_OR5M10_pair_to_OR5M3", ["M10_I313T", "M10_fs116"]),
                  ("delta_add_frameshift_pair_to_OR5M3", ["M1_fs143", "M10_fs116"])]:
    dc = jc(["84F", "3S"] + add) - jc(["84F", "3S"])
    m.append((name, dc, f"{chi2.sf(dc, 2):.4e}"))
# one allele at a time with the other half held fixed (as in 02_forster.py)
for name, add, base in [("delta_add_84F_to_I313T_3S", "84F", ["M10_I313T", "3S"]),
                        ("delta_add_I313T_to_84F_3S", "M10_I313T", ["84F", "3S"])]:
    dc = jc(base + [add]) - jc(base)
    m.append((name, dc, f"{chi2.sf(dc, 1):.4e}"))
with open(RES / "ukb_models.tsv", "w") as f:
    f.write("key\tvalue\tp\n")
    for k, v, p in m:
        f.write(f"{k}\t{v:.6f}\t{p}\n")

# ---- May-Wilson strawberry liking (GRCh38 harmonised; lead 56,493,175 C/A, 3S 56,470,490 C/T)
mw = {}
with gzip.open(DL / "maywilson" / "GCST90094849.h.chr11_56400000_56600000.tsv.gz", "rt") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    jx = {h: i for i, h in enumerate(hdr)}
    for line in f:
        p = line.rstrip("\n").split("\t")
        mw[(int(p[jx["base_pair_location"]]), p[jx["effect_allele"]])] = p
out = []
for name, pos38, allele in [("lead", 56493175, "C"), ("3S", 56470490, "C")]:
    p = mw[(pos38, allele)]
    out.append((name, float(p[jx["beta"]]) / float(p[jx["standard_error"]]), float(p[jx["p_value"]]), int(float(p[jx["n"]]))))
zl, zs = out[0][1], out[1][1]
z3c = (zs - r_l3 * zl) / math.sqrt(1 - r_l3 ** 2)
with open(RES / "strawberry_liking.tsv", "w") as f:
    f.write("variant\tz\tp\tn\n")
    for r in out:
        f.write(f"{r[0]}\t{r[1]:.6f}\t{r[2]:.4e}\t{r[3]}\n")
    f.write(f"3S_given_lead\t{z3c:.6f}\t\t\n")
print((RES / "ukb_coffee.tsv").read_text())
print((RES / "ukb_models.tsv").read_text())
print((RES / "strawberry_liking.tsv").read_text())
