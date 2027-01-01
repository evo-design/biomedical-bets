"""Step 4. Metabolite associations of rs10774021-T in plasma and urine (GCKD) and plasma (CLSA), from the GWAS Catalog
harmonised rows read by fetch_data.sh. Writes results/gwas_rs10774021.tsv and results/numbers_04.json."""
import csv

from common import DL, RES, write_json

STUDIES = [  # label, accession, cohort, fluid, metabolite
    ("GCKD_P_GBB", "GCST90265007", "GCKD", "plasma", "gamma-butyrobetaine"),
    ("GCKD_U_GBB", "GCST90265008", "GCKD", "urine", "gamma-butyrobetaine"),
    ("GCKD_P_MIAA", "GCST90264223", "GCKD", "plasma", "methylimidazoleacetate"),
    ("GCKD_U_MIAA", "GCST90264224", "GCKD", "urine", "methylimidazoleacetate"),
    ("CLSA_GBB", "GCST90199813", "CLSA", "plasma", "gamma-butyrobetaine"),
    ("CLSA_MIAA", "GCST90199717", "CLSA", "plasma", "methylimidazoleacetate"),
    ("CLSA_BAIBA", "GCST90200310", "CLSA", "plasma", "3-aminoisobutyrate"),
]
num, rows = {}, []
for lab, acc, coh, fl, met in STUDIES:
    r = list(csv.DictReader(open(DL / "gwas" / f"{acc}_12_240132.tsv"), delimiter="\t"))
    r = [x for x in r if x["base_pair_location"] == "240132"]
    assert len(r) == 1, acc
    x = r[0]
    s = 1 if x["effect_allele"] == "T" else -1
    assert {x["effect_allele"], x["other_allele"]} == {"C", "T"}
    b, se = s * float(x["beta"]), float(x["standard_error"])
    eaf = float(x["effect_allele_frequency"])
    num[lab] = dict(accession=acc, beta_T=b, se=se, z_T=b / se, p=float(x["p_value"]), freq_T=eaf if s == 1 else 1 - eaf)
    rows.append((lab, acc, coh, fl, met, b, se, b / se, float(x["p_value"])))
with open(RES / "gwas_rs10774021.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["label", "accession", "cohort", "fluid", "metabolite", "beta_T", "se", "z_T", "p"])
    for r in rows:
        w.writerow(list(r[:5]) + [f"{r[5]:.6g}", f"{r[6]:.6g}", f"{r[7]:.4f}", f"{r[8]:.6g}"])
write_json(num, RES / "numbers_04.json")
for k, v in num.items():
    print(k, round(v["z_T"], 3), v["p"], round(v["freq_T"], 3))
