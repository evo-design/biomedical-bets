"""Step 2: homozygous parents in the 1000 Genomes 30x trios.

A father homozygous for c.69del who has a child is direct evidence that men lacking PMIS2 can father children. For each
super-population and parental role, the expected number of homozygous parents is the sum over parents of q^2, with q
the allele frequency among the samples of the parent's own population with neither parent in the cohort. The sterile
model (homozygous men father no children) predicts 0 homozygous fathers; P(0) is the product over fathers of
(1 - q^2). Children of homozygous parents must carry the allele (Mendelian check).
Outputs (results/): trio_parents.tsv, trio_founders_hwe.tsv
"""
import math

import pandas as pd
import pysam
from scipy.stats import fisher_exact

from common import DL, VARIANT38, write_tsv

ped = pd.read_csv(DL / "1kg" / "20130606_g1k_3202_samples_ped_population.txt", sep=r"\s+", dtype=str)
ped = ped.set_index("SampleID")
vf = pysam.VariantFile(str(DL / "1kg" / "chr19_PMIS2.vcf"))
rec, aidx = None, None
for r in vf:
    if r.pos != VARIANT38[1]:
        continue
    for i, a in enumerate(r.alts, start=1):
        if len(r.ref) - len(a) == 1 and r.ref[0] == a[0] and r.ref[2:] == a[1:] and r.ref[1] == "T":
            rec, aidx = r, i
if rec is None:
    raise SystemExit("c.69del not found in the 1000 Genomes window")


def dose(s):
    gt = rec.samples[s]["GT"]
    if gt is None or None in gt:
        return None
    return sum(1 for x in gt if x == aidx)


D = {s: dose(s) for s in rec.samples}
missing = [s for s in ped.index if s not in D]
if missing:
    print(f"WARNING: {len(missing)} pedigree samples without genotypes")
ped = ped[ped.index.isin(D.keys())]
ped["dose"] = [D[s] for s in ped.index]
nonchild = ped[(ped.FatherID == "0") & (ped.MotherID == "0")]  # neither parent in the cohort
q_pop = nonchild.dropna(subset=["dose"]).groupby("Population")["dose"].agg(lambda x: x.sum() / (2 * len(x)))
fathers, mothers = set(ped.FatherID) - {"0"}, set(ped.MotherID) - {"0"}

rows = []
for sp in ["EAS", "AMR", "EUR", "SAS", "AFR", "ALL"]:
    for role, S, col in (("father", fathers, "FatherID"), ("mother", mothers, "MotherID")):
        ss = [s for s in S if s in ped.index and ped.at[s, "dose"] is not None and not pd.isna(ped.at[s, "dose"])
              and (sp == "ALL" or ped.at[s, "Superpopulation"] == sp)]
        qs = [q_pop[ped.at[s, "Population"]] for s in ss]
        hom = [s for s in ss if ped.at[s, "dose"] == 2]
        kids = ped[ped[col].isin(hom)]
        rows.append({"superpop": sp, "role": role, "n_parents": len(ss), "hom_obs": len(hom),
                     "hom_exp": sum(q * q for q in qs), "p0_sterile": math.prod(1 - q * q for q in qs),
                     "children_of_hom": len(kids), "children_carrying": int((kids.dose >= 1).sum())})
tp = pd.DataFrame(rows)
for sp in ["EAS", "ALL"]:
    f = tp[(tp.superpop == sp) & (tp.role == "father")].iloc[0]
    m = tp[(tp.superpop == sp) & (tp.role == "mother")].iloc[0]
    p = fisher_exact([[f.hom_obs, f.n_parents - f.hom_obs], [m.hom_obs, m.n_parents - m.hom_obs]])[1]
    tp.loc[(tp.superpop == sp), "fisher_p_father_vs_mother"] = p
write_tsv(tp, "trio_parents.tsv")

frows = []
founders = ped[(ped.FatherID == "0") & (ped.MotherID == "0")].dropna(subset=["dose"])
for sp, g in founders.groupby("Superpopulation"):
    n = len(g)
    q = g.dose.sum() / (2 * n)
    frows.append({"superpop": sp, "n": n, "n0": int((g.dose == 0).sum()), "n1": int((g.dose == 1).sum()),
                  "n2": int((g.dose == 2).sum()), "af": q, "hom_exp": n * q * q})
write_tsv(pd.DataFrame(frows), "trio_founders_hwe.tsv")
print(tp.to_string(index=False))
print(pd.DataFrame(frows).to_string(index=False))
