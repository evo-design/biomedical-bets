"""Step 04: GTEx v8 portal eQTLs (significant single-tissue associations, GTEx API v2) of the four variants.

- rs146532334 (chr22_36507049_C_T_b38): direction of the T allele (the 6-bromotryptophan-raising allele) on FOXRED2 and
  on other genes, counted over tissues with a significant eQTL. NES in GTEx is the effect of the alternative allele.
- rs145600547 (chr14_52648632_ACT_A_b38): the whole-blood ERO1A eQTL that Sekula et al. 2020 cited (p = 4.3e-8).
- rs117463339 and rs74520652: any significant eQTL.

Writes results/gtex_eqtl.tsv and results/numbers_04.json.
"""
import pandas as pd

from common import DL, RESULTS, dump, read_json

VAR = {"rs146532334": "chr22_36507049_C_T_b38", "rs117463339": "chr14_52514946_G_C_b38",
       "rs74520652": "chr14_52634212_G_C_b38", "rs145600547": "chr14_52648632_ACT_A_b38"}
rows = []
for rs, vid in VAR.items():
    d = read_json(DL / "gtex" / f"singleTissueEqtl_{vid}.json")
    if d["paging_info"]["numberOfPages"] > 1:
        raise SystemExit(f"{vid}: more than one page of results")
    for r in d["data"]:
        if r["variantId"] != vid:
            raise SystemExit(f"unexpected variant {r['variantId']}")
        rows.append({"rsid": rs, "variant": vid, "gene": r["geneSymbol"], "gencode_id": r["gencodeId"],
                     "tissue": r["tissueSiteDetailId"], "nes": r["nes"], "p": r["pValue"]})
gt = pd.DataFrame(rows).sort_values(["rsid", "gene", "tissue"])
gt.to_csv(RESULTS / "gtex_eqtl.tsv", sep="\t", index=False, float_format="%.6g")

num = {}
f = gt[(gt.rsid == "rs146532334") & (gt.gene == "FOXRED2")]
num["gtex_foxred2_n_tissues"] = len(f)
num["gtex_foxred2_n_positive"] = int((f.nes > 0).sum())
num["gtex_foxred2_min_p"] = float(f"{f.p.min():.3g}")
num["gtex_foxred2_median_nes"] = round(float(f.nes.median()), 2)
t = gt[(gt.rsid == "rs146532334") & (gt.gene == "TXN2")]
num["gtex_txn2_n_tissues"] = len(t)
num["gtex_txn2_n_negative"] = int((t.nes < 0).sum())
o = gt[(gt.rsid == "rs146532334") & ~gt.gene.isin(["FOXRED2"])]
num["gtex_rs146532334_other_genes"] = ", ".join(sorted(o.gene.unique())) if len(o) else "none"
d = gt[(gt.rsid == "rs145600547") & (gt.gene == "ERO1A") & (gt.tissue == "Whole_Blood")]
if len(d) != 1:
    raise SystemExit("rs145600547: no whole-blood ERO1A record in GTEx")
num["gtex_deletion_ero1a_blood_p"] = float(f"{d.p.iloc[0]:.2g}")
num["gtex_deletion_ero1a_blood_nes"] = round(float(d.nes.iloc[0]), 2)
num["gtex_deletion_n_assoc"] = int((gt.rsid == "rs145600547").sum())
num["gtex_lead_n_assoc"] = int((gt.rsid == "rs117463339").sum())
num["gtex_proxy_n_assoc"] = int((gt.rsid == "rs74520652").sum())
num["gtex_proxy_genes"] = ", ".join(sorted(gt[gt.rsid == "rs74520652"].gene.unique())) or "none"
dump(num, "numbers_04.json")
print(gt.to_string())
print(num)
