"""CMTM6 partners in the BioPlex 3.0 affinity-purification networks (HCT116 and 293T cells), and how unusual the
CD27-CMTM6 edge is among comparable baits.

In BioPlex, each tagged protein (the bait, column SymbolA) is expressed in the cell line and the proteins that co-purify
with it (preys, SymbolB) are scored; pInt is the probability that the pair interacts. The background is the set of
HCT116 baits that UniProt annotates as single-pass type I membrane proteins (the topology of CD27 and CD40). TNF
receptor superfamily baits are those with a TNFR cysteine-rich domain in UniProt (InterPro or domain features) or a
TNFRSF symbol. A hypergeometric tail gives the chance of drawing as many CMTM6-linked receptors at the background rate.

Outputs (results/): bioplex_cmtm6_partners.tsv (every CMTM6 edge, both cell lines), bioplex_tnfrsf.tsv (TNFR
superfamily baits in HCT116 and whether each links to CMTM6), bioplex_background.tsv (counts and the tail probability).
"""
import gzip
import sys
from pathlib import Path

import pandas as pd
from scipy.stats import hypergeom

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "cmtm6-cd27" / "dl"
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)
NET = {"HCT116": DL / "bioplex" / "BioPlex_HCT116_Network_5.5K_Dec_2019.tsv",
       "293T": DL / "bioplex" / "BioPlex_293T_Network_10K_Dec_2019.tsv"}

# UniProt: map primary gene names first, then synonyms that are not already taken, so the mapping does not depend on
# row order.
with gzip.open(DL / "uniprot" / "uniprot_human_sp.tsv.gz", "rt") as f:
    up = pd.read_csv(f, sep="\t", dtype=str).fillna("")
by_gene = {}
for r in up.itertuples(index=False):
    g = getattr(r, "_2")  # Gene Names (primary)
    if g and g not in by_gene:
        by_gene[g] = r
for r in up.itertuples(index=False):
    for g in getattr(r, "_3").split():  # Gene Names
        by_gene.setdefault(g, r)
cols = list(up.columns)
i_loc, i_ipr = cols.index("Subcellular location [CC]"), cols.index("InterPro")


def type1(g):
    r = by_gene.get(g)
    return r is not None and "Single-pass type I membrane protein" in r[i_loc]


def tnfr(g):
    r = by_gene.get(g)
    if g.startswith("TNFRSF"):
        return True
    return r is not None and ("IPR001368" in r[i_ipr].split(";") or
                              any(n.startswith("TNFRSF") for n in r[cols.index("Gene Names")].split()))


partners = []
for line, path in NET.items():
    net = pd.read_csv(path, sep="\t", dtype={"SymbolA": str, "SymbolB": str})
    e = net[(net.SymbolA == "CMTM6") | (net.SymbolB == "CMTM6")]
    for r in e.itertuples(index=False):
        partners.append(dict(cell_line=line, partner=r.SymbolA if r.SymbolB == "CMTM6" else r.SymbolB,
                             cmtm6_is_bait=r.SymbolA == "CMTM6", pInt=r.pInt))
    if line == "HCT116":
        hct = net
partners = pd.DataFrame(partners).sort_values(["cell_line", "partner"]).reset_index(drop=True)
partners.to_csv(OUT / "bioplex_cmtm6_partners.tsv", sep="\t", index=False, float_format="%.4f")

linked = set(partners.loc[partners.cell_line == "HCT116", "partner"])
baits = sorted(set(hct.SymbolA) - {"CMTM6"})
bg = [g for g in baits if type1(g)]
K = sum(g in linked for g in bg)
tn_all = [g for g in baits if tnfr(g)]
tn = [g for g in tn_all if type1(g)]
x = sum(g in linked for g in tn)
p = hypergeom.sf(x - 1, len(bg), K, len(tn))
pd.DataFrame([dict(bait=g, type1=type1(g), cmtm6_linked=g in linked) for g in tn_all]).to_csv(
    OUT / "bioplex_tnfrsf.tsv", sep="\t", index=False)
deg = pd.concat([hct.SymbolA, hct.SymbolB]).value_counts()
summ = dict(n_baits=len(baits), n_baits_linked=sum(g in linked for g in baits), n_type1=len(bg), n_type1_linked=K,
            n_tnfrsf_type1=len(tn), n_tnfrsf_type1_linked=x, hypergeom_p=p, cmtm6_degree_hct116=int(deg["CMTM6"]),
            n_partners_293t=int((partners.cell_line == "293T").sum()),
            type1_linked=",".join(sorted(g for g in bg if g in linked)),
            tnfrsf_type1=",".join(sorted(tn)))
pd.DataFrame([summ]).to_csv(OUT / "bioplex_background.tsv", sep="\t", index=False, float_format="%.6g")
print(partners[partners.partner.isin(["CD27", "CD40", "CD70", "CD274", "CD58"])].to_string())
print(summ)
