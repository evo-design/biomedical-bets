"""Step 3: which mammals carry an FCRL3 ortholog, in Ensembl Compara (release 116) and NCBI Gene orthologs.

FCRL5, the neighboring family member, is the control: species with an FCRL5 ortholog are covered by each resource for
this gene family. Rodents are split into the mouse-like superfamily Muroidea (mice, rats, hamsters, voles, gerbils,
and relatives) and other rodents. Outputs (results/): orthologs_ensembl.tsv, orthologs_ncbi.tsv, orthologs_summary.tsv.
"""
import pandas as pd

from common import DL, load_json, write_tsv

API = DL / "api"
MUROIDEA = {"Muridae", "Cricetidae", "Spalacidae", "Nesomyidae", "Calomyscidae", "Platacanthomyidae"}

# NCBI taxonomy of every species in the two NCBI ortholog sets
tax = {}
for f in sorted(API.glob("ncbi_taxonomy_*.json")):
    for r in load_json(f)["reports"]:
        t = r["taxonomy"]
        cl = {k: v.get("name") for k, v in t.get("classification", {}).items()}
        tax[str(t["tax_id"])] = {"name": t["current_scientific_name"]["name"], "order": cl.get("order"),
                                 "family": cl.get("family")}


def group(order, family):
    if order != "Rodentia":
        return "non-rodent"
    return "muroid rodent" if family in MUROIDEA else "other rodent"


rows = []
for gene in ("FCRL3", "FCRL5"):
    for r in load_json(API / f"ncbi_orthologs_{gene}.json")["reports"]:
        g = r["gene"]
        t = tax[str(g["tax_id"])]
        rows.append({"query": gene, "tax_id": g["tax_id"], "species": g["taxname"], "symbol": g["symbol"],
                     "gene_id": g["gene_id"], "order": t["order"], "family": t["family"],
                     "group": group(t["order"], t["family"])})
ncbi = pd.DataFrame(rows).sort_values(["query", "group", "species"])
write_tsv(ncbi, "orthologs_ncbi.tsv")

# Ensembl Compara: rodent genomes in Ensembl, with family from NCBI taxonomy where available
rod = {d["name"]: d for d in load_json(API / "ensembl_rodentia.json")}
rows = []
for gene in ("FCRL3", "FCRL5"):
    hom = load_json(API / f"ensembl_orthologues_{gene}.json")["data"][0]["homologies"]
    for h in hom:
        rows.append({"query": gene, "species": h["species"], "gene": h["id"], "type": h["type"],
                     "rodent": h["species"] in rod})
ens = pd.DataFrame(rows).sort_values(["query", "species", "gene"])
write_tsv(ens, "orthologs_ensembl.tsv")

# per rodent species in Ensembl (mouse strains collapsed into Mus musculus), FCRL3 and FCRL5 calls
ENS_FAMILY = {"mus": "Muridae", "rattus": "Muridae", "meriones": "Muridae", "mesocricetus": "Cricetidae",
              "cricetulus": "Cricetidae", "microtus": "Cricetidae", "peromyscus": "Cricetidae",
              "nannospalax": "Spalacidae"}
sp_rows = []
for sp in sorted(rod):
    base = "mus_musculus" if sp.startswith("mus_musculus") else sp
    fam = ENS_FAMILY.get(sp.split("_")[0], "other")
    sp_rows.append({"ensembl_species": sp, "species": base, "muroid": fam in MUROIDEA,
                    "FCRL3": bool(((ens["query"] == "FCRL3") & (ens.species == sp)).any()),
                    "FCRL5": bool(((ens["query"] == "FCRL5") & (ens.species == sp)).any())})
sp = pd.DataFrame(sp_rows).groupby(["species", "muroid"], as_index=False)[["FCRL3", "FCRL5"]].max()
write_tsv(sp, "ensembl_rodents.tsv")

summ = []
for gene in ("FCRL3", "FCRL5"):
    sub = ncbi[ncbi["query"] == gene]
    e = ens[ens["query"] == gene]
    summ.append({"query": gene, "ncbi_species": sub.tax_id.nunique(),
                 "ncbi_muroid": int((sub.group == "muroid rodent").sum()),
                 "ncbi_other_rodent": int((sub.group == "other rodent").sum()),
                 "ensembl_species": e.species.nunique(),
                 "ensembl_rodent_species": int(sp[gene].sum()),
                 "ensembl_muroid_species": int(sp[sp.muroid][gene].sum()),
                 "ensembl_other_rodent_species": int(sp[~sp.muroid][gene].sum()),
                 "ensembl_muroid_total": int(sp.muroid.sum()), "ensembl_other_rodent_total": int((~sp.muroid).sum())})
write_tsv(pd.DataFrame(summ), "orthologs_summary.tsv")
print(pd.DataFrame(summ).to_string(index=False))
print(sp.to_string(index=False))
