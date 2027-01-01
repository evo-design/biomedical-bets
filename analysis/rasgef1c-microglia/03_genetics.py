"""Direction of the Alzheimer's risk allele at the RASGEF1C locus: GWAS Catalog, GTEx v10 brain eQTLs, and the microglia
single-nucleus eQTL map of Haglund et al. 2025.

Inputs (from fetch_data.sh): dl/api/gwas_catalog_rs113706587.json, dl/api/gtex_v10_eqtl_rs113706587.json and
dl/haglund/chr5_RASGEF1C.csv (all RASGEF1C rows of the chromosome 5 microglia association file).
Every effect is re-expressed for the A allele of rs113706587 (chr5:180,201,150 G>A, GRCh38), the allele that the GWAS
Catalog lists as the risk allele.
Outputs: results/gwas_rs113706587.tsv, results/gtex_rs113706587.tsv, results/microglia_eqtl_RASGEF1C.tsv.
"""
import json

import pandas as pd

from common import DL, RES

RSID, POS = "rs113706587", 180201150


def main():
    RES.mkdir(exist_ok=True)
    g = json.load(open(DL / "api" / "gwas_catalog_rs113706587.json"))["_embedded"]["associations"]
    gw = pd.DataFrame([dict(first_author=a["first_author"], pubmed_id=a["pubmed_id"], accession=a["accession_id"],
                            effect_allele=";".join(a["snp_effect_allele"]), odds_ratio=a.get("or_per_copy_num"),
                            ci=a["range"], p_value=a["p_value"], risk_frequency=a["risk_frequency"],
                            trait="; ".join(a["reported_trait"])) for a in g])
    gw = gw.sort_values(["pubmed_id", "accession"]).reset_index(drop=True)
    if not (gw.effect_allele == f"{RSID}-A").all():
        raise SystemExit("GWAS Catalog effect allele is not A in every association")
    gw.to_csv(RES / "gwas_rs113706587.tsv", sep="\t", index=False)
    print(gw.to_string())

    e = json.load(open(DL / "api" / "gtex_v10_eqtl_rs113706587.json"))["data"]
    gt = pd.DataFrame([dict(tissue=d["tissueSiteDetailId"], gene=d["geneSymbol"], variant=d["variantId"], nes_alt_A=d["nes"],
                            p_value=d["pValue"]) for d in e])
    if not (gt.variant == "chr5_180201150_G_A_b38").all():
        raise SystemExit("unexpected GTEx variant id")
    gt = gt.sort_values(["gene", "p_value"]).reset_index(drop=True)
    gt.to_csv(RES / "gtex_rs113706587.tsv", sep="\t", index=False, float_format="%.6g")
    print(gt.to_string())

    h = pd.read_csv(DL / "haglund" / "chr5_RASGEF1C.csv")
    if h.empty or set(h.gene) != {"RASGEF1C"}:
        raise SystemExit("microglia eQTL rows missing or not RASGEF1C")
    h = h.sort_values(["p.value", "SNP"]).reset_index(drop=True)
    h["rank"] = h["p.value"].rank(method="min").astype(int)
    h["beta_alt_A"] = h.apply(lambda r: r.beta if r.effect_allele == "A" else (-r.beta if r.other_allele == "A" else float("nan")),
                              axis=1)
    h.to_csv(RES / "microglia_eqtl_RASGEF1C.tsv", sep="\t", index=False, float_format="%.6g")
    row = h[(h.SNP == RSID) & (h.position == POS)]
    if len(row) != 1:
        raise SystemExit(f"{RSID} not found once in the microglia eQTL rows")
    print(f"{len(h)} variants tested for RASGEF1C; {RSID}:")
    print(row.to_string())
    print("lead:", h.iloc[0][["SNP", "p.value", "beta", "effect_allele"]].to_dict())


if __name__ == "__main__":
    main()
