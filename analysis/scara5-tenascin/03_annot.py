"""Annotation of the SCARA5 locus: GTEx eQTLs of rs2685412 (v8 and v10), LD between the leads and the cataloged
variants, protein-coding genes in the window, signed LD among the leads in 1000 Genomes Europeans, an approximate joint
model of the four leads, and the ratio heterogeneity test allowing for LD.

Writes results/gtex_eqtl.tsv (NES oriented to rs2685412-G, the GTEx alternative allele), results/ld.tsv (Ensembl),
results/genes.tsv, results/ld_1kg_eur.tsv, results/joint.tsv, and results/ratios_ld.tsv. Needs results/ from
01_plasma.py."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, LEADS, RES, V, read_json, write_tsv

rows = []
for rel in ["v8", "v10"]:
    for r in read_json(DL / "gtex" / f"rs2685412_{rel}.json")["data"]:
        rows.append(dict(release=rel, gene=r["geneSymbol"], tissue=r["tissueSiteDetailId"], nes=r["nes"], p=r["pValue"]))
gt = pd.DataFrame(rows).sort_values(["release", "gene", "nes"]).reset_index(drop=True)
write_tsv(gt, "gtex_eqtl.tsv")
print(gt.to_string(index=False))

ld = []
for f in sorted((DL / "ensembl").glob("ld_*.json")):
    for r in read_json(f):
        ld.append(dict(variant1=r["variation1"], variant2=r["variation2"], r2=float(r["r2"]), d_prime=float(r["d_prime"])))
ld = pd.DataFrame(ld)
write_tsv(ld, "ld.tsv")
print(ld.to_string(index=False))

g = pd.DataFrame(read_json(DL / "ensembl" / "genes_chr8_27550000_28100000.json"))
g = g[["external_name", "id", "start", "end", "strand", "biotype"]].sort_values("start").reset_index(drop=True)
write_tsv(g, "genes.tsv")
print(g.to_string(index=False))

# Signed LD among the four leads (and rs2726951) from 1000 Genomes phase 3 European haplotypes (503 people), each
# variant coded for the allele in common.V. rs77422482 has no Ensembl LD value, and Ensembl gives r2 and D' without a
# sign, so the phased genotypes are read directly.
KG = DL / "1kg"
cols = (KG / "header.vcf").read_text().rstrip("\n").split("\t")
panel = pd.read_csv(KG / "integrated_call_samples_v3.20130502.ALL.panel", sep="\t")
eur = set(panel.loc[panel.super_pop == "EUR", "sample"])
idx = [i for i, c in enumerate(cols) if c in eur]
want = LEADS + ["rs2726951"]
hap = {}
with open(KG / "region_chr8_27700000_27830000.vcf") as fh:
    for line in fh:
        f = line.rstrip("\n").split("\t")
        if f[2] not in want:
            continue
        alleles = [f[3]] + f[4].split(",")
        k = alleles.index(V[f[2]][2])
        h = []
        for i in idx:
            a, b = f[i].split("|")
            h += [int(a) == k, int(b) == k]
        hap[f[2]] = np.array(h, dtype=float)
missing = [r for r in want if r not in hap]
if missing:
    raise SystemExit(f"absent from the 1000 Genomes window: {missing}")
H = np.array([hap[r] for r in want])
R = np.corrcoef(H)
ldm = pd.DataFrame([dict(variant1=a, allele1=V[a][2], variant2=b, allele2=V[b][2], r=R[i, j], r2=R[i, j] ** 2,
                         freq1=H[i].mean(), freq2=H[j].mean(), n_haplotypes=H.shape[1])
                    for i, a in enumerate(want) for j, b in enumerate(want) if i < j])
write_tsv(ldm, "ld_1kg_eur.tsv")
print(ldm.round(4).to_string(index=False))

# Approximate joint model of the four leads (as in GCTA-COJO, with the 1000 Genomes LD as reference): with standardized
# genotypes, marginal effects are R times joint effects, so z_joint = (R^-1 z)_j / sqrt((R^-1)_jj) and the per-allele
# joint effect is (R^-1 (b s))_j / s_j, s = sqrt(2 f (1 - f)) from the UKB-PPP allele frequency.
al = pd.read_csv(RES / "allelic_series.tsv", sep="\t")
Rl = R[:len(LEADS), :len(LEADS)]
Ri = np.linalg.inv(Rl)
jt = []
for p in ["SCARA5", "TNC", "MATN2", "TNN"]:
    g = al[al.protein == p].set_index("lead").loc[LEADS]
    s = np.sqrt(2 * g.eaf.values * (1 - g.eaf.values))
    zj = Ri @ g.z.values / np.sqrt(np.diag(Ri))
    bj = (Ri @ (g.beta.values * s)) / s
    for k, rs in enumerate(LEADS):
        jt.append(dict(lead=rs, allele=V[rs][2], protein=p, beta=g.beta.iloc[k], z=g.z.iloc[k], beta_joint=bj[k],
                       z_joint=zj[k]))
jt = pd.DataFrame(jt)
write_tsv(jt, "joint.tsv")
print(jt.pivot(index="lead", columns="protein", values="z_joint").round(1).to_string())

# Heterogeneity of the Wald ratios allowing for LD between the leads: generalized least squares with the ratio
# covariance cov_ij = r_ij (a_i a_j sy_i sy_j + c_i c_j sx_i sx_j), a = 1 / bx and c = -by / bx^2 (the second-order
# delta-method terms; the sampling errors of marginal effects at two variants correlate by their LD r).
ra = pd.read_csv(RES / "ratios.tsv", sep="\t")
gl = []
for lig in ["TNC", "MATN2", "TNN"]:
    x = al[al.protein == "SCARA5"].set_index("lead").loc[LEADS]
    y = al[al.protein == lig].set_index("lead").loc[LEADS]
    th = y.beta.values / x.beta.values
    a, c = 1 / x.beta.values, -y.beta.values / x.beta.values ** 2
    S = Rl * (np.outer(a * y.se.values, a * y.se.values) + np.outer(c * x.se.values, c * x.se.values))
    Si = np.linalg.inv(S)
    one = np.ones(len(LEADS))
    est = one @ Si @ th / (one @ Si @ one)
    q = (th - est) @ Si @ (th - est)
    gl.append(dict(ligand=lig, gls=est, gls_se=float(np.sqrt(1 / (one @ Si @ one))), Q_gls=q,
                   pQ_gls=chi2.sf(q, len(LEADS) - 1)))
gl = pd.DataFrame(gl)
write_tsv(gl, "ratios_ld.tsv")
print(gl.to_string(index=False))
