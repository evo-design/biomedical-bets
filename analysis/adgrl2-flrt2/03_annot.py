"""Annotation of rs3748770: GTEx eQTLs (v8 and v10), the GTEx v8 liver lead of ADGRL2 and its LD with rs3748770, and
nearby protein-coding genes; GTEx eQTLs of the ADGRL3 intron variant rs35872772; VEP consequences of the variants at
other FLRT2 loci.

Writes results/gtex_eqtl.tsv, gtex_liver_lead.tsv, gtex_rs35872772.tsv, variant_consequences.tsv, locus_genes.tsv,
ld_tenm2.tsv, and study_sizes.tsv (the values that 04_numbers.py and 05_fig1.py would otherwise read from downloads)."""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, V, read_json, write_tsv

rows = []
for rel in ["v8", "v10"]:
    for r in read_json(DL / "gtex" / f"rs3748770_{rel}.json")["data"]:
        rows.append(dict(release=rel, gene=r["geneSymbol"], tissue=r["tissueSiteDetailId"], nes=r["nes"], p=r["pValue"]))
gt = pd.DataFrame(rows).sort_values(["release", "gene", "tissue"]).reset_index(drop=True)
write_tsv(gt, "gtex_eqtl.tsv")
print(gt.to_string(index=False))

# GTEx v8 independent liver eQTLs of ADGRL2; rank 1 is the liver lead
lead = pd.DataFrame([dict(gene=r["geneSymbol"], tissue=r["tissueSiteDetailId"], rank=r["rank"], variant=r["variantId"],
                          rsid=r["snpId"], nes=r["nes"], p=r["pValue"])
                     for r in read_json(DL / "gtex" / "adgrl2_liver_independent_v8.json")["data"]])
write_tsv(lead, "gtex_liver_lead.tsv")
print(lead.to_string(index=False))

# rs35872772 (ADGRL3 intron): genotyped in GTEx v8 and v10, and its significant single-tissue eQTLs in each
rows = []
for rel in ["v8", "v10"]:
    var = read_json(DL / "gtex" / f"rs35872772_variant_{rel}.json")["data"]
    eq = read_json(DL / "gtex" / f"rs35872772_{rel}.json")["data"]
    if not var or var[0]["variantId"] != "chr4_61358200_T_C_b38":  # the ID that fetch_data.sh queried
        raise SystemExit(f"rs35872772 GTEx {rel} record does not match chr4_61358200_T_C_b38: {var}")
    rows.append(dict(release=rel, variant=var[0]["variantId"], in_gtex=True, n_eqtl=len(eq),
                     genes=";".join(sorted({r["geneSymbol"] for r in eq}))))
g35 = pd.DataFrame(rows)
write_tsv(g35, "gtex_rs35872772.tsv")
print(g35.to_string(index=False))

# VEP consequences on canonical transcripts
rows = []
for rs in ["rs141826184", "rs35872772", "rs1363490"]:
    for rec in read_json(DL / "ensembl" / f"vep_{rs}.json"):
        for t in rec.get("transcript_consequences", []):
            if t.get("canonical"):
                rows.append(dict(rsid=rs, allele_string=rec["allele_string"], gene=t["gene_symbol"],
                                 transcript=t["transcript_id"], consequence=",".join(t["consequence_terms"]),
                                 amino_acids=t.get("amino_acids", ""), protein_start=t.get("protein_start", pd.NA)))
vep = pd.DataFrame(rows)
if set(vep.rsid) != {"rs141826184", "rs35872772", "rs1363490"}:
    raise SystemExit(f"VEP gave no canonical consequence for some variants: {sorted(set(vep.rsid))}")
write_tsv(vep, "variant_consequences.tsv")
print(vep.to_string(index=False))

pos = V["rs3748770"][1]
genes = read_json(DL / "ensembl" / "genes_chr1_81300000_82300000.json")
can = read_json(DL / "ensembl" / "adgrl2_canonical.json")
ld = read_json(DL / "ensembl" / "ld_rs3748770_rs3811468.json")[0]
g = pd.DataFrame(genes)
g["within_500kb_of_rs3748770"] = (g.end >= pos - 500000) & (g.start <= pos + 500000)
g["canonical_tss"] = [can["start"] if x == can["gene_id"] else pd.NA for x in g.id]
g["canonical_end"] = [can["end"] if x == can["gene_id"] else pd.NA for x in g.id]
g["bp_upstream_of_canonical_tss"] = [can["start"] - pos if x == can["gene_id"] else pd.NA for x in g.id]
g["r2_rs3748770_rs3811468"] = float(ld["r2"])
write_tsv(g, "locus_genes.tsv")
print(g.to_string(index=False))

# values the numbers step needs from the downloads: LD of the TENM2 FLRT2 locus with its reported lead, and the
# GWAS Catalog sample sizes of the two Olink studies
write_tsv(pd.DataFrame([dict(variant1="rs1363490", variant2="rs7726117",
                             r2=float(read_json(DL / "ensembl" / "ld_rs1363490_rs7726117.json")[0]["r2"]))]),
          "ld_tenm2.tsv")
rec = read_json(DL / "gwascat" / "study_records.json")
write_tsv(pd.DataFrame([dict(accession=a, initial_sample_size=rec[a]["initial_sample_size"])
                        for a in ["GCST90469248", "GCST90059963"]]), "study_sizes.tsv")
