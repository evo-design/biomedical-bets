"""Odor-identification associations at the 11q12.1 locus (Forster et al. 2025 meta-analysis) with 1000 Genomes EUR LD.

Forster positions (GRCh38) are lifted to GRCh37 and allele-matched to 1000 Genomes; every z is per 1000 Genomes alt
allele, which for the lead and both OR5M3 alleles is the minor allele carried on the lead haplotype.

Outputs (results/):
  forster_13_odors.tsv        z and p of the lead, 84F, and 3S for the 12 odors and the total score; joint 84F + 3S
                              effects, their heterogeneity, and 3S conditional on the lead
  forster_models.tsv          joint chi-square of competing coding-allele models for pineapple (and coffee, rose)
  forster_pineapple_key.tsv   single values for the pineapple analysis (lead, prediction, residual scan, locus 2)
  forster_model_variant_qc.tsv  info, sample size, studies, and allele frequencies of the model variants
  pineapple_region.tsv        pineapple z, r2 with the lead, and z conditional on 84F + 3S for every matched variant
"""
import sys
from pathlib import Path

import numpy as np
from scipy.stats import chi2, norm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (ODORS, RES, VAR, Lift, conditional_z, corr, idx_of, joint_chi2, ld,  # noqa: E402
                    load_forster, load_haps)

RES.mkdir(exist_ok=True)
d = load_haps()
eur = d["superpop"] == "EUR"
X = d["H"][:, eur].astype(float)
af = X.mean(1)
lift = Lift()
assert lift(56493175) == 56260651
I = {k: idx_of(d, k) for k in VAR}
iL, iF, iS = I["lead"], I["84F"], I["3S"]
P = lambda z: 2 * norm.sf(abs(z))
r_lead_3S = corr(X[iL], X[iS])

rows, key = [], {}
Z = {}
for odor in ODORS:
    z, qc, raw = load_forster(odor, d, lift, eur)
    Z[odor] = (z, qc, raw)
    zl, zf, zs = z[iL], z[iF], z[iS]
    # joint per-allele effects of 84F and 3S, heterogeneity test. The joint z (R^-1 z) is put on the per-allele scale
    # with each allele's standard error in the meta-analysis, which carries the cohorts' own allele frequencies and
    # imputation quality (b = se * R^-1 z, V = diag(se) R^-1 diag(se)); the version scaled by 1000 Genomes EUR
    # frequencies, 1 / sqrt(2 p (1 - p)), is kept as a sensitivity column.
    R = ld(X, [iF, iS])
    lam = np.linalg.solve(R, np.array([zf, zs]))
    het_of = {}
    for sname, scale in (("se", np.array([raw[iF]["se"], raw[iS]["se"]])),
                         ("ref_af", 1 / np.sqrt(2 * af[[iF, iS]] * (1 - af[[iF, iS]])))):
        b_ = lam * scale
        V = np.linalg.inv(R) * np.outer(scale, scale)
        het_of[sname] = (b_, (b_[0] - b_[1]) / np.sqrt(V[0, 0] + V[1, 1] - 2 * V[0, 1]))
    b, het = het_of["se"]
    z3c = (zs - r_lead_3S * zl) / np.sqrt(1 - r_lead_3S ** 2)
    rows.append(dict(odor=odor, z_lead=zl, p_lead=P(zl), z_84F=zf, p_84F=P(zf), z_3S=zs, p_3S=P(zs),
                     joint_z_84F=lam[0], joint_z_3S=lam[1], joint_b_84F=b[0], joint_b_3S=b[1],
                     per_allele_ratio_3S_84F=b[1] / b[0], het_z=het, het_p=P(het),
                     het_z_ref_af=het_of["ref_af"][1], p_het_ref_af=P(het_of["ref_af"][1]),
                     z_3S_given_lead=z3c, p_3S_given_lead=P(z3c)))
with open(RES / "forster_13_odors.tsv", "w") as f:
    f.write("\t".join(rows[0]) + "\n")
    for r in rows:
        f.write("\t".join(r["odor"] if c == "odor" else (f"{r[c]:.4e}" if c.startswith("p") or c.endswith("_p") else f"{r[c]:.6f}")
                          for c in r) + "\n")

# ---- competing models
models = {"OR5M3 84F + 3S": ["84F", "3S"], "OR5M10 I313T + fs116": ["M10_I313T", "M10_fs116"],
          "OR5M1 fs143 + OR5M10 fs116": ["M1_fs143", "M10_fs116"], "OR5M3 84F + OR5M10 fs116": ["84F", "M10_fs116"],
          "OR5M3 84F + OR5M9 K270R": ["84F", "M9_K270R"], "OR5M3 84F + OR5M11 Y126X": ["84F", "M11_Y126X"],
          "lead alone": ["lead"]}
mrows = []
for odor in ["pineapple", "coffee", "rose"]:
    z = Z[odor][0]
    cj = {}
    for name, S in models.items():
        cj[name] = joint_chi2(X, z, [I[s] for s in S])[0]
        mrows.append((odor, name, len(S), cj[name], ""))
    for base, add in [("OR5M1 fs143 + OR5M10 fs116", "OR5M3 84F + 3S"), ("OR5M10 I313T + fs116", "OR5M3 84F + 3S"),
                      ("OR5M3 84F + 3S", "OR5M1 fs143 + OR5M10 fs116"), ("OR5M3 84F + 3S", "OR5M10 I313T + fs116")]:
        S0 = [I[s] for s in models[base]]
        S1 = S0 + [I[s] for s in models[add] if I[s] not in S0]
        dc = joint_chi2(X, z, S1)[0] - joint_chi2(X, z, S0)[0]
        mrows.append((odor, f"add [{add}] to [{base}]", len(S1) - len(S0), dc, f"{chi2.sf(dc, len(S1) - len(S0)):.4e}"))
    # one allele at a time with the other half of the locus held fixed: 84F against OR5M10 I313T or the OR5M1
    # frameshift with 3S in both models (the 22 haplotypes with 84F alone), and 3S against the OR5M10 frameshift
    # with 84F in both
    for add, base in [("84F", ["M10_I313T", "3S"]), ("M10_I313T", ["84F", "3S"]), ("84F", ["M1_fs143", "3S"]),
                      ("M1_fs143", ["84F", "3S"]), ("3S", ["84F", "M10_fs116"]), ("M10_fs116", ["84F", "3S"])]:
        S0 = [I[s] for s in base]
        dc = joint_chi2(X, z, S0 + [I[add]])[0] - joint_chi2(X, z, S0)[0]
        mrows.append((odor, f"add [{add}] to [{' + '.join(base)}]", 1, dc, f"{chi2.sf(dc, 1):.4e}"))
with open(RES / "forster_models.tsv", "w") as f:
    f.write("odor\tmodel\tdf\tchi2\tp\n")
    for r in mrows:
        f.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.6f}\t{r[4]}\n")

# ---- pineapple: lead, two-allele prediction, residual scan, locus 2
z, qc, raw = Z["pineapple"]
# the variants of the competing models must pass the same quality filter as the residual scan
with open(RES / "forster_model_variant_qc.tsv", "w") as f:
    f.write("variant\tinfo\tn\tn_stud\teaf_meta\taf_1000G_EUR\tqc\n")
    for k in ["lead", "84F", "3S", "M10_I313T", "M10_fs116", "M1_fs143", "M11_Y126X", "M9_K270R"]:
        r_ = raw[I[k]]
        fa = r_["eaf"] if r_["sign"] == 1 else 1 - r_["eaf"]
        f.write(f"{k}\t{r_['info']}\t{r_['n']}\t{r_['n_stud']}\t{fa:.4f}\t{af[I[k]]:.4f}\t{bool(qc[I[k]])}\n")
        if not qc[I[k]]:
            raise SystemExit(f"model variant {k} fails the quality filter")
c2, lam = joint_chi2(X, z, [iF, iS])
R3 = ld(X, [iF, iS, iL])
z_pred_lead = float(R3[2, :2] @ np.linalg.solve(R3[:2, :2], z[[iF, iS]]))
z_pred_3S_84F_only = float(R3[0, 1] * z[iF])
ok = np.where(qc & ~np.isnan(z) & (af > 0.01) & (af < 0.99))[0]
zc = conditional_z(X, z, [iF, iS], ok)
kmax = ok[np.nanargmax(np.abs(zc))]
zc_lead = conditional_z(X, z, [iL], ok)
iL2 = I["L2"]
z_L2_given_lead = conditional_z(X, z, [iL], np.array([iL2]))[0]
z_L2_given_pair = conditional_z(X, z, [iF, iS], np.array([iL2]))[0]
z_lead_given_L2 = conditional_z(X, z, [iL2], np.array([iL]))[0]
rl = raw[iL]
kv = dict(lead_pos38=rl["pos38"], lead_beta_minor=rl["beta"] * rl["sign"], lead_se=rl["se"], lead_n=rl["n"],
          lead_p_file=rl["p"], lead_z=z[iL], lead_chi2=z[iL] ** 2, z_84F=z[iF], z_3S=z[iS],
          beta_84F=raw[iF]["beta"] * raw[iF]["sign"], se_84F=raw[iF]["se"], p_84F_file=raw[iF]["p"],
          beta_3S=raw[iS]["beta"] * raw[iS]["sign"], se_3S=raw[iS]["se"], p_3S_file=raw[iS]["p"],
          joint_chi2_pair=c2, joint_lambda_84F=lam[0], joint_lambda_3S=lam[1], z_pred_lead_from_pair=z_pred_lead,
          z_pred_3S_84F_only=z_pred_3S_84F_only, r_lead_3S=r_lead_3S, r_84F_3S=R3[0, 1],
          n_qc_variants=len(ok), residual_max_abs_z_after_pair=float(np.nanmax(np.abs(zc))),
          residual_max_variant=str(d["ids"][kmax]), residual_max_abs_z_after_lead=float(np.nanmax(np.abs(zc_lead))),
          L2_z=z[iL2], L2_z_given_lead=z_L2_given_lead, L2_z_given_pair=z_L2_given_pair, lead_z_given_L2=z_lead_given_L2,
          L2_r2_lead=corr(X[iL2], X[iL]) ** 2, L2_pos38=raw[iL2]["pos38"])
with open(RES / "forster_pineapple_key.tsv", "w") as f:
    f.write("key\tvalue\n")
    for k, v in kv.items():
        f.write(f"{k}\t{v:.6g}\n" if isinstance(v, (float, np.floating)) else f"{k}\t{v}\n")

# ---- regional table for the figure
reg = np.where(~np.isnan(z) & (af > 0.005) & (af < 0.995))[0]
zc_all = conditional_z(X, z, [iF, iS], reg)
Ld = (X[iL] - X[iL].mean()) / X[iL].std()
Y = (X[reg] - X[reg].mean(1, keepdims=True)) / X[reg].std(1, keepdims=True)
r2 = (Y @ Ld / len(Ld)) ** 2
with open(RES / "pineapple_region.tsv", "w") as f:
    f.write("pos37\tpos38\trsid\taf_eur\tz\tr2_lead\tz_given_84F_3S\tqc\n")
    for j, k in enumerate(reg):
        f.write(f"{d['pos'][k]}\t{raw[k]['pos38']}\t{d['ids'][k]}\t{af[k]:.4f}\t{z[k]:.4f}\t{r2[j]:.4f}\t"
                f"{zc_all[j]:.4f}\t{int(qc[k])}\n")
print((RES / "forster_pineapple_key.tsv").read_text())
print((RES / "forster_models.tsv").read_text())
for r in rows:
    print(f"{r['odor']:11s} lead {r['z_lead']:+6.2f} 84F {r['z_84F']:+6.2f} 3S {r['z_3S']:+6.2f} het p {r['het_p']:.2e} 3S|lead {r['z_3S_given_lead']:+.2f}")
