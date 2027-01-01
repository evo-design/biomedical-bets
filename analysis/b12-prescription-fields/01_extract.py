"""Extract the All of Us and Pan-UKB estimates used by the page.

Each locus is reported for the allele that lowers serum B12 (checked against the All of Us B12 measurement):
TCN1 rs34324219-A, FUT2 rs601338-G, CUBN rs1801222-A, TCN2 rs1131603-T. The two vitamin D loci are reported for the
allele that lowers serum 25-hydroxyvitamin D, checked against the Pan-UKB European-ancestry GWAS of UK Biobank field
30890 (vitamin D, inverse-rank-normalized): CYP2R1 rs117913124-A and GC rs4588-T. uk_rows.tsv also carries each
field's Pan-UKB phenotype QC flag for European ancestry (phenotype_qc_EUR in the manifest).
Outputs: results/aou_rows.tsv, results/uk_rows.tsv, results/vitd_orientation.tsv.
"""
from pathlib import Path

import pandas as pd

from sumstats import DATA, aou_meta, aou_variant, pan_lookup, pan_rows

HERE = Path(__file__).resolve().parent
DL = DATA / "b12-prescription-fields" / "dl"
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)

# gene, rsid, GRCh38 vid, GRCh37 (chr, pos, ref, alt), reported allele
B12 = [("TCN1", "rs34324219", "11-59855905-C-A", ("11", 59623378, "C", "A"), "A"),
       ("FUT2", "rs601338", "19-48703417-G-A", ("19", 49206674, "G", "A"), "G"),
       ("CUBN", "rs1801222", "10-17114152-A-G", ("10", 17156151, "A", "G"), "A"),
       ("TCN2", "rs1131603", "22-30622988-T-C", ("22", 31018975, "T", "C"), "T")]
VITD = [("CYP2R1", "rs117913124", None, ("11", 14900931, "G", "A"), "A"),
        ("GC", "rs4588", None, ("4", 72618323, "G", "T"), "T")]
AOU_PHENO = ["3000593", "B03BA01", "B03BA02", "B03BA53", "B03BA"]
UK_B12 = {"prescriptions-hydroxocobalamin-both_sexes": "Hydroxocobalamin prescription",
          "prescriptions-vitamin_B12-both_sexes": "Vitamin B12 prescription",
          "categorical-20003-both_sexes-1140870570": "Vitamin B12 preparation (self-reported medication)",
          "categorical-6155-both_sexes-2": "Vitamin B supplement (touchscreen question)",
          "categorical-20084-both_sexes-477": "Vitamin B12 supplement (24-hour dietary recall)"}
UK_D = {"prescriptions-colecalciferol-both_sexes": "Colecalciferol prescription",
        "prescriptions-vitamin_D_derivative-both_sexes": "Vitamin D derivative prescription",
        "categorical-20003-both_sexes-1140870954": "Vitamin D product (self-reported medication)",
        "categorical-6155-both_sexes-4": "Vitamin D supplement (touchscreen question)"}

meta = aou_meta(DL / "aou" / "analyses_meta.json")
aou = []
for gene, rs, vid, g37, allele in B12:
    sign = 1 if allele == vid.split("-")[3] else -1
    a = aou_variant(DL / "aou" / f"{vid}.json", vid)
    if not sign * a.loc["3000593", "beta"] < 0:
        raise ValueError(f"{gene}: allele {allele} does not lower B12 in All of Us")
    for p in AOU_PHENO:
        r = a.loc[p]
        aou.append(dict(gene=gene, rsid=rs, allele=allele, phenotype=p, description=meta.loc[p, "description"],
                        n_cases=meta.loc[p, "n_cases"], n_controls=meta.loc[p, "n_controls"], beta=sign * r.beta,
                        se=r.se, p=r.pvalue, n_pops=r.n_pops, af_cases=r.af_cases, af_controls=r.af_controls,
                        af_sign=sign))

man = pd.read_csv(DL / "panukb" / "phenotype_manifest.tsv.bgz", sep="\t", compression="gzip", low_memory=False)
man = man.set_index(man.filename.str.replace(".tsv.bgz", "", regex=False))
# vitamin D allele orientation: the reported allele must lower 25-hydroxyvitamin D in Pan-UKB (European ancestry)
VITD_LAB = "biomarkers-30890-both_sexes-irnt"
lab = pan_rows(DL / "panukb" / f"{VITD_LAB}.tsv")
orient = []
for gene, rs, _, (c, pos, ref, alt), allele in VITD:
    r = pan_lookup(lab, c, pos, ref, alt)
    if r["low_confidence_EUR"] != "false":
        raise ValueError(f"{gene} {VITD_LAB}: low-confidence EUR row")
    sign = 1 if allele == alt else -1
    b = sign * r["beta_EUR"]
    if not b < 0:
        raise ValueError(f"{gene}: allele {allele} does not lower 25-hydroxyvitamin D in Pan-UKB")
    orient.append(dict(gene=gene, rsid=rs, allele=allele, field=VITD_LAB, beta_sd=b, se=r["se_EUR"],
                       neglog10_p=r["neglog10_pval_EUR"]))

uk = []
for fields, loci, group in ((UK_B12, B12, "B12"), (UK_D, VITD, "vitamin D")):
    for f, label in fields.items():
        rows = pan_rows(DL / "panukb" / f"{f}.tsv")
        m = man.loc[f]
        for gene, rs, _, (c, pos, ref, alt), allele in loci:
            r = pan_lookup(rows, c, pos, ref, alt)
            if r["low_confidence_EUR"] != "false":
                raise ValueError(f"{gene} {f}: low-confidence EUR row")
            sign = 1 if allele == alt else -1
            uk.append(dict(group=group, field=f, label=label, n_cases=int(m.n_cases_EUR),
                           n_controls=int(m.n_controls_EUR), phenotype_qc_EUR=m.phenotype_qc_EUR, gene=gene,
                           rsid=rs, allele=allele,
                           beta=sign * r["beta_EUR"], se=r["se_EUR"], p=10 ** -r["neglog10_pval_EUR"]))

pd.DataFrame(aou).to_csv(OUT / "aou_rows.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(uk).to_csv(OUT / "uk_rows.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(orient).to_csv(OUT / "vitd_orientation.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 220)
print(pd.DataFrame(aou)[["gene", "phenotype", "n_cases", "beta", "se", "p"]].to_string())
print(pd.DataFrame(uk)[["field", "n_cases", "gene", "beta", "se", "p"]].to_string())
