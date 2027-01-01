"""Shared paths and helpers for analysis/wild-mammal-knockouts/folr2_spiny."""
import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "wild-mammal-knockouts/folr2_spiny"
D = DATA / SLUG
DL = D / "dl"
MP = D / "miniprot"          # raw miniprot outputs (large, kept out of the repository)
RES = HERE / "results"
FIG = HERE / "figures"

# Locus labels: the gene whose mouse query aligns best at a locus names that locus.
FAMILIES = {
    "FOLR": ["m_Folr2", "m_Folr1", "m_Izumo1r"],
    "ITGA": ["m_Itgax", "m_Itgam", "m_Itgad", "m_Itgal"],
    "SEL": ["m_Selp", "m_Sele", "m_Sell"],
}
GENE_OF = {"m_Folr2": "FOLR2", "m_Folr1": "FOLR1", "m_Izumo1r": "IZUMO1R", "m_Itgax": "ITGAX", "m_Itgam": "ITGAM",
           "m_Itgad": "ITGAD", "m_Itgal": "ITGAL", "m_Selp": "SELP", "m_Sele": "SELE", "m_Sell": "SELL",
           "h_FOLR2": "FOLR2", "h_FOLR1": "FOLR1", "h_ITGAX": "ITGAX", "h_SELP": "SELP"}
GROUP_ORDER = ["spiny mouse", "gerbil", "murine"]


def assemblies():
    rows = []
    with open(HERE / "assemblies.tsv") as f:
        lines = [x for x in f if not x.startswith("#") and x.strip()]
    for line in lines:
        label, species, group, acc, name, note = (line.rstrip("\n").split("\t") + [""] * 6)[:6]
        rows.append(dict(label=label, species=species, group=group, accession=acc, ncbi_name=name, note=note))
    return rows


def queries():
    rows = []
    with open(HERE / "queries.tsv") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            q, acc, gene, sp = line.rstrip("\n").split("\t")
            rows.append(dict(query=q, uniprot=acc, gene=gene, species=sp))
    return rows
