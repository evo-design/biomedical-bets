"""Step 2: heterozygous CPT1B loss in UK Biobank exomes (Genebass), the IMPC record, and the number of homozygotes
expected among the Genes & Health exomes.

Genebass: pLoF burden test results for every phenotype; cardiomyopathy (ICD-10 I42) and heart failure (I50) first
occurrence fields are labeled.
Genes & Health: the counts are taken from Kim et al. 2026, Supplementary Table 14 (pLoF carriers of CPT1B among 44,028
exomes: 49 heterozygotes, 0 homozygotes, 0 compound heterozygotes). With carrier allele frequency q = 49 / (2 N), the
expected number of homozygotes at inbreeding coefficient F is N [q^2 (1 - F) + q F].
Outputs (results/): genebass_cpt1b_plof.tsv, genebass_summary.tsv, gh_expected_homozygotes.tsv, impc.tsv
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import load, write_tsv  # noqa: E402

LABELS = {"131338": "cardiomyopathy (I42)", "131354": "heart failure (I50)"}   # UK Biobank first-occurrence fields
G = pd.DataFrame(load("genebass_cpt1b_plof.json")["phewas"])
if set(G.gene_symbol) != {"CPT1B"} or set(G.annotation) != {"pLoF"}:
    raise SystemExit("unexpected Genebass answer")
G["label"] = [LABELS.get(p, "") if t == "icd_first_occurrence" else "" for p, t in zip(G.phenocode, G.trait_type)]
if (G.label != "").sum() != len(LABELS):
    raise SystemExit("labeled Genebass phenotypes not found")
G = G.sort_values(["trait_type", "phenocode", "coding", "modifier", "pheno_sex"]).reset_index(drop=True)
write_tsv(G[["trait_type", "phenocode", "coding", "modifier", "pheno_sex", "Pvalue_Burden", "BETA_Burden",
             "Pvalue_SKAT", "total_variants", "label"]], "genebass_cpt1b_plof.tsv")
if G.total_variants.nunique() != 1:
    raise SystemExit("Genebass rows differ in the number of variants in the pLoF mask")
b = G.dropna(subset=["Pvalue_Burden"])
top = b.sort_values("Pvalue_Burden").iloc[0]
S = pd.DataFrame([dict(n_rows=len(G), n_tests=len(b), n_variants=int(G.total_variants.iloc[0]),
                       min_p_burden=float(b.Pvalue_Burden.min()), min_p_trait_type=top.trait_type,
                       min_p_phenocode=top.phenocode, min_p_coding=top.coding,   # OPCS4 code for field 41210
                       n_p_below_2_5e6=int((b.Pvalue_Burden < 2.5e-6).sum()),
                       n_p_below_005=int((b.Pvalue_Burden < 0.05).sum()), expected_below_005=0.05 * len(b),
                       min_p_skat=float(G.Pvalue_SKAT.min()), n_p_skat_below_2_5e6=int((G.Pvalue_SKAT < 2.5e-6).sum()))])
for p, lab in LABELS.items():
    r = b[(b.phenocode == p) & (b.trait_type == "icd_first_occurrence")].iloc[0]
    S["p_" + p] = r.Pvalue_Burden
    S["beta_" + p] = r.BETA_Burden
print(S.T.to_string(), flush=True)
write_tsv(S, "genebass_summary.tsv")

N_GH, HET_GH, HOM_GH = 44028, 49, 0          # Kim et al. 2026, Supplementary Table 14
q = HET_GH / (2 * N_GH)
F = np.round(np.arange(0, 0.0601, 0.002), 3)
E = pd.DataFrame(dict(F=F, expected_hom=N_GH * (q ** 2 * (1 - F) + q * F)))
E["observed_hom"] = HOM_GH
E["p_zero"] = np.exp(-E.expected_hom)   # Poisson probability of seeing no homozygote
write_tsv(E, "gh_expected_homozygotes.tsv")
print(E[E.F.isin([0, 0.02, 0.05])].to_string(), flush=True)

imp = load("impc_cpt1b_experiments.json")["response"]
write_tsv(pd.DataFrame([dict(gene="Cpt1b", impc_experiments=imp["numFound"])]), "impc.tsv")
