"""Step 5: what else rs4841133 is fine-mapped to, and where it sits relative to ANGPT2 and PPP1R3B.

Reads every Open Targets credible set that contains rs4841133 (three pages), deduplicated by studyLocusId, and counts
GWAS sets, UK Biobank Pharma Proteomics Project (UKB-PPP) pQTL proteins and other molecular-QTL genes. Open Targets
calls a QTL trans when the variant lies more than 5 Mb from the target gene's transcription start site; UKB-PPP
(Sun et al. 2023) calls an association cis only within 1 Mb of the gene.

Writes
  results/rs4841133_sets.tsv        one row per credible set (study, type, target, trans flag, distance to target TSS)
  results/rs4841133_proteins.tsv    one row per UKB-PPP protein: chromosome of its gene, distance, trans flag, beta
  results/rs4841133_summary.tsv     counts and distances
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import DL, LEAD, RES, gene_tss, write_tsv  # noqa: E402

POS = int(LEAD.split("_")[1])
seen, rows, count, release = set(), [], None, None
for i in range(3):
    d = json.load(open(DL / "opentargets" / f"rs4841133_credible_sets_page{i}.json"))
    if d.get("errors"):
        raise RuntimeError(f"GraphQL errors in page {i}")
    v = d["data"]["variant"]
    count = v["credibleSets"]["count"]
    release = f"{d['data']['meta']['dataVersion']['year']}.{d['data']['meta']['dataVersion']['month']}"
    for r in v["credibleSets"]["rows"]:
        if r["studyLocusId"] in seen:
            continue
        seen.add(r["studyLocusId"])
        st, t = r["study"], r["study"]["target"]
        loc = t["genomicLocation"] if t else None
        if loc and loc["strand"] not in ("POSITIVE", "NEGATIVE"):
            raise RuntimeError(f"unexpected strand {loc['strand']!r} for {t['approvedSymbol']}")
        tss = (loc["end"] if loc["strand"] == "NEGATIVE" else loc["start"]) if loc else None
        rows.append({"studyLocusId": r["studyLocusId"], "study": st["id"], "studyType": st["studyType"],
                     "projectId": st["projectId"], "trait": st["traitFromSource"],
                     "target": t["approvedSymbol"] if t else "", "target_chrom": loc["chromosome"] if loc else "",
                     "dist_to_target_tss_mb": abs(POS - tss) / 1e6 if loc and loc["chromosome"] == "8" else float("nan"),
                     "isTransQtl": r["isTransQtl"], "lead": r["variant"]["id"], "beta_lead": r["beta"],
                     "p_lead": r["pValueMantissa"] * 10.0 ** r["pValueExponent"]})
sets = pd.DataFrame(rows)
if len(sets) != count:
    raise RuntimeError(f"{len(sets)} unique sets but Open Targets reports {count}")
write_tsv(sets, RES / "rs4841133_sets.tsv")

pq = sets[(sets["studyType"] == "pqtl") & (sets["projectId"] == "UKB_PPP_EUR")]
if pq["target"].duplicated().any():
    raise RuntimeError("a UKB-PPP protein has two sets containing rs4841133")
prot = pq[["target", "target_chrom", "dist_to_target_tss_mb", "isTransQtl", "lead", "beta_lead", "p_lead"]]
prot = prot.sort_values("p_lead").reset_index(drop=True)
write_tsv(prot, RES / "rs4841133_proteins.tsv")

mol = sets[~sets["studyType"].isin(["gwas"])]
mol_genes = set(mol["target"]) - {""}
coords = pd.DataFrame([dict(zip(["symbol", "chrom", "tss", "start", "end", "strand"], (g, *gene_tss(g))))
                       for g in ["ANGPT2", "PPP1R3B"]])
write_tsv(coords, RES / "gene_coords.tsv")      # Ensembl GRCh38 gene coordinates, for the figure
a_tss = int(coords.loc[coords["symbol"] == "ANGPT2", "tss"].iloc[0])
p_tss = int(coords.loc[coords["symbol"] == "PPP1R3B", "tss"].iloc[0])
ld = json.load(open(DL / "ensembl" / "ld_rs4841133_rs4841132_EUR.json"))
if len(ld) != 1:
    raise RuntimeError("expected one LD row")
cis_like = prot[prot["isTransQtl"] == False]  # noqa: E712
summary = {
    "ot_release": release, "credible_sets_total": len(sets),
    "gwas_sets": int((sets["studyType"] == "gwas").sum()),
    "gwas_sets_gcst": int(((sets["studyType"] == "gwas") & (sets["projectId"] == "GCST")).sum()),
    "gwas_sets_finngen": int(((sets["studyType"] == "gwas") & (sets["projectId"].str.startswith("FINNGEN"))).sum()),
    "ukbppp_proteins": len(prot), "ukbppp_proteins_not_trans": len(cis_like),
    "ukbppp_not_trans_names": ";".join(cis_like["target"]),
    "ukbppp_proteins_chr8": int((prot["target_chrom"] == "8").sum()),
    "ukbppp_proteins_other_chrom": int((prot["target_chrom"] != "8").sum()),
    "ukbppp_proteins_lower_with_G": int((prot["beta_lead"] < 0).sum()),
    "molqtl_genes": len(mol_genes), "molqtl_genes_other_than_angpt2": len(mol_genes - {"ANGPT2"}),
    "angpt2_set_lead": prot.loc[prot["target"] == "ANGPT2", "lead"].iloc[0],
    "dist_to_angpt2_tss_mb": abs(POS - a_tss) / 1e6, "dist_to_ppp1r3b_tss_kb": abs(POS - p_tss) / 1e3,
    "r2_rs4841132_EUR": float(ld[0]["r2"]), "dprime_rs4841132_EUR": float(ld[0]["d_prime"]),
}
write_tsv(pd.DataFrame([summary]), RES / "rs4841133_summary.tsv")
print(pd.Series(summary).to_string())
print(sets["studyType"].value_counts().to_string())
print(prot.head(15).to_string())
