"""Extract the All of Us and Pan-UKB estimates used by the page.

Both loci are reported for the allele that lowers 25-hydroxyvitamin D (checked here against the All of Us vitamin D
measurement and the UK Biobank biomarker): CYP2R1 rs117913124-A and GC rs4588-T. Outputs: results/aou_rows.tsv,
results/uk_rows.tsv.
"""
from pathlib import Path

import pandas as pd

from sumstats import DATA, aou_meta, aou_variant, pan_lookup, pan_rows

HERE = Path(__file__).resolve().parent
DL = DATA / "vitamin-d-prescriptions" / "dl"
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)

# gene, rsid, GRCh38 vid, GRCh37 (chr, pos, ref, alt), reported allele
LOCI = [("CYP2R1", "rs117913124", "11-14879385-G-A", ("11", 14900931, "G", "A"), "A"),
        ("GC", "rs4588", "4-71752606-G-T", ("4", 72618323, "G", "T"), "T")]
AOU_PHENO = ["3020149", "EM_232.4", "A11CC01", "A11CC05", "A11CC", "MS_726.1", "MS_745.11"]
UK = {"biomarkers-30890-both_sexes-irnt": "25-hydroxyvitamin D (inverse-rank normalized)",
      "icd10-E55-both_sexes": "Vitamin D deficiency (ICD-10 E55)",
      "prescriptions-colecalciferol-both_sexes": "Colecalciferol prescription",
      "prescriptions-vitamin_D_derivative-both_sexes": "Vitamin D derivative prescription",
      "categorical-20003-both_sexes-1140870954": "Vitamin D product (self-reported medication)",
      "categorical-6155-both_sexes-4": "Vitamin D supplement (touchscreen question)"}

meta = aou_meta(DL / "aou" / "analyses_meta.json")
man = pd.read_csv(DL / "panukb" / "phenotype_manifest.tsv.bgz", sep="\t", compression="gzip", low_memory=False)
man = man.set_index(man.filename.str.replace(".tsv.bgz", "", regex=False))
uk_rows = {f: pan_rows(DL / "panukb" / f"{f}.tsv") for f in UK}

aou, uk = [], []
for gene, rs, vid, (c, pos, ref37, alt37), allele in LOCI:
    sign = 1 if allele == vid.split("-")[3] else -1
    a = aou_variant(DL / "aou" / f"{vid}.json", vid)
    if not sign * a.loc["3020149", "beta"] < 0:
        raise ValueError(f"{gene}: allele {allele} does not lower vitamin D in All of Us")
    for p in AOU_PHENO:
        r = a.loc[p]
        aou.append(dict(gene=gene, rsid=rs, allele=allele, phenotype=p, description=meta.loc[p, "description"],
                        n_cases=meta.loc[p, "n_cases"], n_controls=meta.loc[p, "n_controls"], beta=sign * r.beta,
                        se=r.se, p=r.pvalue, n=r.n, n_pops=r.n_pops))
    s37 = 1 if allele == alt37 else -1
    for f, label in UK.items():
        r = pan_lookup(uk_rows[f], c, pos, ref37, alt37)
        if r["low_confidence_EUR"] != "false":
            raise ValueError(f"{gene} {f}: low-confidence EUR row")
        m = man.loc[f]
        uk.append(dict(field=f, label=label, n_cases=int(m.n_cases_EUR),
                       n_controls=(int(m.n_controls_EUR) if pd.notna(m.n_controls_EUR) else -1), gene=gene, rsid=rs,
                       allele=allele, beta=s37 * r["beta_EUR"], se=r["se_EUR"], p=10 ** -r["neglog10_pval_EUR"],
                       h2_z_EUR=m.sldsc_25bin_h2_z_EUR, phenotype_qc_EUR=m.phenotype_qc_EUR))
    lab = [u for u in uk if u["gene"] == gene and u["field"] == "biomarkers-30890-both_sexes-irnt"][0]
    if not lab["beta"] < 0:
        raise ValueError(f"{gene}: allele {allele} does not lower vitamin D in UK Biobank")

pd.DataFrame(aou).to_csv(OUT / "aou_rows.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(uk).to_csv(OUT / "uk_rows.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 220)
print(pd.DataFrame(aou)[["gene", "phenotype", "n_cases", "n", "beta", "se", "p", "n_pops"]].to_string())
print(pd.DataFrame(uk)[["field", "n_cases", "gene", "beta", "se", "p"]].to_string())
