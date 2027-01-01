"""Ortholog annotation of human TNFRSF14 in NCBI Gene and Ensembl Compara, with its chromosome neighbor PRXL2B as a
control that the same resources annotate in cetartiodactyls.

Reads the JSON downloaded by fetch_data.sh (DATA/cetartiodactyl-hvem-loss/annot/) and writes results/annotation.tsv:
for each resource and gene, the number of orthologs (and species) overall, in mammals (NCBI), and in Cetartiodactyla.
For Ensembl, a species counts as cetartiodactyl when it is among the Ensembl reference genomes of the taxon
Cetartiodactyla that take part in peptide Compara (breed and strain assemblies are left out).
Also lists the NCBI Gene records found by symbol for TNFRSF14 in human and six cetartiodactyls, and for BTLA and
CD160 in pig and cattle ("orthologs" holds the number of records and "records" their gene ids and types), and writes
the UniProt features of human HVEM (Q92956; signal peptide, cysteine-rich repeats, transmembrane helix) to
results/hvem_domains.tsv for the figure.
"""
import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

A = DATA / "cetartiodactyl-hvem-loss" / "annot"
RES = HERE / "results"
RES.mkdir(exist_ok=True)


def ncbi(path):
    d = json.load(open(path))
    reps = d.get("reports", [])
    if d.get("next_page_token"):
        raise SystemExit(f"{path}: more than one page")
    return len(reps), len({r["gene"]["tax_id"] for r in reps})


# Only reference genomes with peptide Compara take part in the human-referenced Compara gene trees; breed and
# strain assemblies (reference set to another genome) and genomes without peptide Compara are never returned by
# /homology/id/human/<id>, so they are left out of the denominator.
cet_all = json.load(open(A / "ensembl_cetartiodactyla_genomes.json"))
cet_genomes = {g["name"] for g in cet_all
               if int(g["has_peptide_compara"]) == 1 and g.get("reference") in (None, "", g["name"])}
if not cet_genomes:
    raise SystemExit("no Ensembl cetartiodactyl genomes listed")
rows = []
for sym, gid, ens in (("TNFRSF14", 8764, "ENSG00000157873"), ("PRXL2B", 127281, "ENSG00000157870")):
    n_all, sp_all = ncbi(A / f"ncbi_orthologs_{gid}.json")
    n_mam, sp_mam = ncbi(A / f"ncbi_orthologs_{gid}_taxon40674.json")
    n_cet, sp_cet = ncbi(A / f"ncbi_orthologs_{gid}_taxon91561.json")
    rows.append({"resource": "NCBI Gene orthologs", "gene": sym, "id": gid, "orthologs": n_all, "species": sp_all,
                 "mammal_species": sp_mam, "cetartiodactyl_species": sp_cet, "cetartiodactyl_genomes_in_resource": "", "records": ""})
    h = json.load(open(A / f"ensembl_orthologues_{ens}.json"))["data"][0]["homologies"]
    sp = {x["species"] for x in h}
    rows.append({"resource": "Ensembl Compara orthologues", "gene": sym, "id": ens, "orthologs": len(h),
                 "species": len(sp), "mammal_species": "", "cetartiodactyl_species": len(sp & cet_genomes),
                 "cetartiodactyl_genomes_in_resource": len(cet_genomes), "records": ""})
TAXA = {9606: "human", 9823: "pig", 9913: "cattle", 9940: "sheep", 9925: "goat", 9739: "bottlenose dolphin",
        9838: "dromedary"}
for sym, taxa in (("TNFRSF14", TAXA), ("BTLA", (9823, 9913)), ("CD160", (9823, 9913))):
    for t in taxa:
        reps = json.load(open(A / f"ncbi_gene_{sym}_{t}.json")).get("reports", [])
        rows.append({"resource": "NCBI Gene record", "gene": sym, "id": TAXA[t],
                     "orthologs": len(reps), "species": "", "mammal_species": "", "cetartiodactyl_species": "",
                     "cetartiodactyl_genomes_in_resource": "",
                     "records": ";".join(f"{r['gene']['gene_id']}:{r['gene'].get('type', '')}" for r in reps)})
with open(RES / "annotation.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
for r in rows:
    print(r)

# UniProt features of human HVEM used in Fig. 1A
uni = json.load(open(DATA / "cetartiodactyl-hvem-loss" / "ref" / "Q92956.json"))
KEEP = {("Signal", ""), ("Repeat", "TNFR-Cys 1"), ("Repeat", "TNFR-Cys 2"), ("Repeat", "TNFR-Cys 3"),
        ("Transmembrane", "Helical")}
dom = [(f["type"], f.get("description", ""), f["location"]["start"]["value"], f["location"]["end"]["value"])
       for f in uni["features"] if (f["type"], f.get("description", "")) in KEEP]
if len(dom) != len(KEEP):
    raise SystemExit(f"expected {len(KEEP)} UniProt features of Q92956, found {len(dom)}")
with open(RES / "hvem_domains.tsv", "w") as fo:
    fo.write("type\tdescription\tstart\tend\n")
    for t, d, a, b in dom:
        fo.write(f"{t}\t{d}\t{a}\t{b}\n")
