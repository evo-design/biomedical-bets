"""TOGA gene-loss classes of the claim genes and controls across 115 rodent assemblies (96 species).

TOGA classes: I intact, PI partially intact, UL uncertain loss, L lost, M missing, PM partially missing, PG paralogous
projection only, NA not reported. When a species has several assemblies, the most intact class is used
(order I, PI, UL, L, M, PM, PG). Species are grouped by suborder and family from the TOGA overview table.
Two names in the overview table for one species are merged (SYNONYMS), so each species counts once.

Writes results/toga_assemblies.tsv, results/toga_species.tsv, results/toga_groups.tsv.
"""
import gzip

import pandas as pd

from common import DATA, HERE, RES, TOGA_GENES, TOGA_ORDER

ov = pd.read_csv(DATA / "toga/overview.table.tsv", sep="\t")
ov = ov[ov["Taxonomic Lineage"].str.contains("Rodentia")]
asm2row = {r["Assembly name"]: r for _, r in ov.iterrows()}
# the gray squirrel appears under its older and newer genus names (HLsciCar1 and HLneoCar1)
SYNONYMS = {"Neosciurus carolinensis": "Sciurus carolinensis"}


def group(lineage):
    L = lineage.split("; ")
    sub, fam = L[L.index("Rodentia") + 1], L[L.index("Rodentia") + 2]
    if sub == "Myomorpha":
        fam = L[L.index("Rodentia") + 3]   # Dipodidae, Spalacidae, Muridae, Cricetidae, Nesomyidae
    if sub == "Hystricomorpha":
        return "Hystricomorpha"
    if sub == "Sciuromorpha":
        return "Sciuridae" if fam == "Sciuridae" else "Other Sciuromorpha"
    if sub in ("Castorimorpha", "Anomaluromorpha"):
        return "Castorimorpha and Anomaluromorpha"
    if fam in ("Dipodidae", "Spalacidae"):
        return "Dipodidae and Spalacidae"
    return "Muridae, Cricetidae, and Nesomyidae"


rows = []
for d in [l.strip() for l in open(HERE / "toga_rodent_assemblies.txt") if l.strip()]:
    asm = d.split("__")[-1]
    if asm not in asm2row:
        raise SystemExit(f"assembly {asm} not in overview table")
    o = asm2row[asm]
    st = {}
    with gzip.open(DATA / "toga" / d / "loss_summ_data.tsv.gz", "rt") as fh:
        for line in fh:
            if line.startswith("GENE\t"):
                f = line.rstrip("\n").split("\t")
                if f[1] in TOGA_GENES:
                    st[TOGA_GENES[f[1]]] = f[2]
    rows.append(dict(dir=d, assembly=asm, species=SYNONYMS.get(o["Species"], o["Species"]), common=o["Common name"], group=group(o["Taxonomic Lineage"]),
                     family=o["Taxonomic Lineage"].split("; ")[-2] if "Myomorpha" not in o["Taxonomic Lineage"]
                     else o["Taxonomic Lineage"].split("; ")[o["Taxonomic Lineage"].split("; ").index("Rodentia") + 3],
                     contig_n50=int(o["contig N50 (bp)"]),
                     **{g: st.get(g, "NA") for g in TOGA_GENES.values()}))
T = pd.DataFrame(rows).sort_values(["group", "species", "assembly"]).reset_index(drop=True)
T.to_csv(RES / "toga_assemblies.tsv", sep="\t", index=False)
rank = {c: i for i, c in enumerate(TOGA_ORDER)}
genes = list(TOGA_GENES.values())
S = T.groupby(["group", "species"], as_index=False).agg(
    common=("common", "first"), n_assemblies=("assembly", "size"), assemblies=("assembly", lambda x: ",".join(sorted(x))),
    **{g: (g, lambda x: min(x, key=lambda c: rank[c])) for g in genes})
S.to_csv(RES / "toga_species.tsv", sep="\t", index=False)
out = []
for grp, d in S.groupby("group"):
    for g in genes:
        vc = d[g].value_counts()
        out.append(dict(group=grp, gene=g, n_species=len(d), **{c: int(vc.get(c, 0)) for c in TOGA_ORDER}))
G = pd.DataFrame(out)
G.to_csv(RES / "toga_groups.tsv", sep="\t", index=False)
pd.set_option("display.width", 250)
print(f"{len(T)} assemblies, {len(S)} species")
print(G.to_string())
