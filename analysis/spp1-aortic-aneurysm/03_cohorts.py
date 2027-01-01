"""Step 3: the effect of the rs1471401 G allele (the SPP1-lowering allele) on abdominal aortic aneurysm in each cohort,
aligned to G, and a fixed-effect inverse-variance pool of the two cohorts independent of MVP (FinnGen R12 and UK
Biobank; UK Biobank is in the AAAgen discovery meta-analysis, FinnGen is not).

  MVP     Open Targets 26.12 credible-set member 4_87853188_A_G of GCST90475994 (PheCode 442.11; beta for G)
  FinnGen R12 I9_ABAORTANEUR (GRCh38 4:87853188 A>G; beta for G)
  UKB     Pan-UKB phecode 442.11, European ancestry (GRCh37 4:88774340 A>G; beta for G)
  AAAgen  public meta-analysis file (GRCh37 4:88774340; effect allele A, so the sign is flipped for G)

Output (results/): cohorts_rs1471401.tsv
"""
import gzip
import io
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import DL, KEY38, OTVAR, POS37, RES, norm_p, write_tsv  # noqa: E402

out = []

# MVP via Open Targets
mem = pd.read_csv(RES / "ot_aneurysm_set_members.tsv.gz", sep="\t")
co = pd.read_csv(RES / "ot_spp1_coloc_aneurysm.tsv", sep="\t")
sets = co[["leftLocusId", "gwas_studyId", "gwas_traitFromSource", "gwas_nCases", "gwas_nControls"]].drop_duplicates()
m = mem.merge(sets, left_on="credibleSetId", right_on="leftLocusId")
m = m[(m.variantId == OTVAR) & (m.gwas_studyId == "GCST90475994")]
if len(m) != 1:
    raise SystemExit(f"expected one MVP PheCode 442.11 row for {OTVAR}, found {len(m)}")
r = m.iloc[0]
out.append(dict(cohort="MVP", source="Open Targets 26.12, GCST90475994", cases=int(r.gwas_nCases),
                controls=int(r.gwas_nControls), beta_G=r.reportedBeta, se=r.reportedStandardError,
                p=r.pValueMantissa * 10 ** r.pValueExponent, independent_of_mvp=False, note=""))

# FinnGen R12
g = pd.read_csv(DL / "finngen" / "I9_ABAORTANEUR_spp1_region.tsv.gz", sep="\t").rename(columns={"#chrom": "chrom"})
g["key"] = g.chrom.astype(str) + ":" + g.pos.astype(str) + ":" + g.ref + ":" + g.alt
f = g[g.key == KEY38]
if len(f) != 1:
    raise SystemExit("rs1471401 not found once in FinnGen")
# window summary for numbers.json, so that the figures stage reads results/ only
write_tsv(pd.DataFrame([dict(n_variants=len(g), lead_rsid=g.loc[g.pval.idxmin(), "rsids"], lead_p=g.pval.min())]),
          "finngen_window.tsv")
man = pd.read_csv(DL / "finngen" / "finngen_R12_manifest.tsv", sep="\t")
fm = man[man.phenocode == "I9_ABAORTANEUR"].iloc[0]
out.append(dict(cohort="FinnGen", source="FinnGen R12 I9_ABAORTANEUR", cases=int(fm.num_cases),
                controls=int(fm.num_controls), beta_G=f.beta.iloc[0], se=f.sebeta.iloc[0], p=f.pval.iloc[0],
                independent_of_mvp=True, note=f"G frequency {f.af_alt.iloc[0]:.3f}"))

# Pan-UKB, European ancestry
u = pd.read_csv(DL / "panukb" / "phecode-442.11_rs1471401.tsv.gz", sep="\t")
u = u[(u.pos == POS37) & (u.ref == "A") & (u.alt == "G")]
if len(u) != 1:
    raise SystemExit("rs1471401 A>G not found once in Pan-UKB")
with gzip.open(DL / "panukb" / "phenotype_manifest.tsv.bgz", "rt") as fh:
    pm = pd.read_csv(fh, sep="\t", low_memory=False)
pm = pm[(pm.trait_type == "phecode") & (pm.phenocode.astype(str) == "442.11")]
if len(pm) != 1:
    raise SystemExit(f"Pan-UKB manifest rows for phecode 442.11: {len(pm)}")
out.append(dict(cohort="UK Biobank", source="Pan-UKB phecode 442.11, EUR", cases=int(pm.n_cases_EUR.iloc[0]),
                controls=int(pm.n_controls_EUR.iloc[0]), beta_G=u.beta_EUR.iloc[0], se=u.se_EUR.iloc[0],
                p=10 ** -u.neglog10_pval_EUR.iloc[0], independent_of_mvp=True, note=""))

# AAAgen (includes MVP and UK Biobank)
a = pd.read_csv(DL / "aaagen" / "aaagen_spp1_region_hg19.tsv.gz", sep="\t")
a = a[(a.pos == POS37) & (a.ref == "G") & (a.alt == "A")]   # Effectsize and AF refer to alt (A)
if len(a) != 1:
    raise SystemExit(f"AAAgen rows at {POS37} G/A: {len(a)}")
d = a.Direction.iloc[0]  # one character per cohort, for the effect allele A
n_known = sum(ch in "+-" for ch in d)
out.append(dict(cohort="AAAgen", source="AAAgen meta-analysis (includes MVP and UK Biobank)", cases=float("nan"),
                controls=float("nan"), beta_G=-a.Effectsize.iloc[0], se=a.Effectsize_SD.iloc[0],
                p=a.pvalue.iloc[0], independent_of_mvp=False,
                note=f"cohorts with G raising risk {d.count('-')} of {n_known}; direction string for A {d}"))

T = pd.DataFrame(out)
# pool of the two cohorts independent of MVP
ind = T[T.cohort.isin(["FinnGen", "UK Biobank"])]
w = 1 / ind.se ** 2
b = float((w * ind.beta_G).sum() / w.sum())
se = 1 / math.sqrt(w.sum())
qstat = float((w * (ind.beta_G - b) ** 2).sum())
T = pd.concat([T, pd.DataFrame([dict(cohort="FinnGen + UK Biobank", source="fixed-effect inverse-variance pool",
                                     cases=ind.cases.sum(), controls=ind.controls.sum(), beta_G=b, se=se,
                                     p=norm_p(b / se), independent_of_mvp=True,
                                     note=f"Cochran Q {qstat:.3f} (1 df)")])], ignore_index=True)
T["or_G"] = T.beta_G.apply(math.exp)
T["lo95"] = (T.beta_G - 1.959964 * T.se).apply(math.exp)
T["hi95"] = (T.beta_G + 1.959964 * T.se).apply(math.exp)
print(T.to_string(), flush=True)
write_tsv(T, "cohorts_rs1471401.tsv")
