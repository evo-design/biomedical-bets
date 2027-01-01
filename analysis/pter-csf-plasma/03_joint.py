"""Step 3. Joint effects of the three backgrounds (B proxy for the common background of rs12572781-A, C for the rarer
background, D for the independent rs1055338 signal) in each study, from the marginal effects and 1000 Genomes EUR LD:
beta_joint = S^-1 R^-1 S beta_marginal with S = diag(sqrt(2 f (1 - f))), and z_joint = R^-1 z / sqrt(diag(R^-1)).
A sensitivity analysis repeats the CSF and CLSA fits with r(B proxy, C) set to its value under strict exclusivity
of the two backgrounds and to the panel value +/- 0.05.

Output: results/joint.tsv, results/joint_sensitivity.tsv."""
import numpy as np

from common import RES, STUDIES, dosage, panel, pval

eff = {}
import csv
for r in csv.DictReader(open(RES / "marker_effects.tsv"), delimiter="\t"):
    if r["beta"] != "NA":
        eff[(r["study"], r["marker"])] = (float(r["beta"]), float(r["se"]), None if r["eaf"] == "NA" else float(r["eaf"]))
bp = next(csv.DictReader(open(RES / "b_proxy.tsv"), delimiter="\t"))

variants, H = panel()
D = dosage(H).astype(float)


def named_dosage(pos, allele):
    for i, v in enumerate(variants):
        if v[0] == pos and allele in (v[1], v[2]):
            return D[i] if v[2] == allele else 2 - D[i]
    raise RuntimeError(f"{pos} {allele} not in panel")


X = np.vstack([named_dosage(int(bp["pos"]), bp["proxy_allele"]), named_dosage(16452668, "A"), named_dosage(16513465, "C")])
R0 = np.corrcoef(X)
M = ("Bp", "C", "D")


def fit(study, R):
    b = np.array([eff[(study, m)][0] for m in M])
    se = np.array([eff[(study, m)][1] for m in M])
    f = np.array([eff[(study, m)][2] for m in M], float)
    s = np.sqrt(2 * f * (1 - f))
    Ri = np.linalg.inv(R)
    bj = (Ri @ (s * b)) / s
    zj = (Ri @ (b / se)) / np.sqrt(np.diag(Ri))
    return bj, zj


with open(RES / "joint.tsv", "w") as fo:
    fo.write("study\tmarker\tbeta_joint\tz_joint\tp_joint\n")
    for k in STUDIES:
        if not all((k, m) in eff and eff[(k, m)][2] is not None for m in M):
            continue
        bj, zj = fit(k, R0)
        for m, x, z in zip(M, bj, zj):
            fo.write(f"{k}\t{m}\t{x:.6f}\t{z:.3f}\t{pval(z):.4g}\n")

# sensitivity to the B-C correlation (the two backgrounds never co-occur in the panel)
fB, fC = X[0].mean() / 2, X[1].mean() / 2
r_excl = -np.sqrt(fB * fC / ((1 - fB) * (1 - fC)))
with open(RES / "joint_sensitivity.tsv", "w") as fo:
    fo.write("setting\tr_BpC\tstudy\tmarker\tbeta_joint\tz_joint\n")
    for lab, rbc in (("panel", R0[0, 1]), ("exclusive backgrounds", r_excl), ("panel - 0.05", R0[0, 1] - 0.05),
                     ("panel + 0.05", R0[0, 1] + 0.05)):
        R = R0.copy()
        R[0, 1] = R[1, 0] = rbc
        for k in ("CSF_NABA", "CLSA_NABA", "cortex_NABA", "GCKDp_NABA"):
            bj, zj = fit(k, R)
            for m, x, z in zip(M, bj, zj):
                fo.write(f"{lab}\t{rbc:.4f}\t{k}\t{m}\t{x:.6f}\t{z:.3f}\n")
print("joint fits written")
