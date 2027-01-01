"""Human-mouse one-to-one orthologs: Ensembl BioMart one2one pairs whose two symbols also form a one-to-one class in
the MGI homology report. Writes results/orthologs.tsv (ensg, hsym, ensmusg, msym)."""
import pandas as pd

from common import IN, RES, log

bm = pd.read_csv(IN / "orthologs" / "biomart_human_mouse_orthologs.tsv", sep="\t", dtype=str)
bm.columns = ["ensg", "hsym", "ensmusg", "msym", "homology_type", "pct_id"]
bm = bm[(bm.homology_type == "ortholog_one2one") & bm.hsym.notna() & bm.msym.notna()]
log("BioMart one2one pairs with both symbols:", len(bm))

mgi = pd.read_csv(IN / "orthologs" / "HOM_MouseHumanSequence.rpt.gz", sep="\t", dtype=str)
mgi = mgi.rename(columns={"DB Class Key": "key", "Common Organism Name": "org", "Symbol": "sym"})
n = mgi.groupby(["key", "org"]).size().unstack(fill_value=0)
one = n[(n.get("human", 0) == 1) & (n.get("mouse, laboratory", 0) == 1)].index
m = mgi[mgi.key.isin(one)]
pairs = set(zip(m[m.org == "human"].set_index("key").loc[one, "sym"], m[m.org == "mouse, laboratory"].set_index("key").loc[one, "sym"]))
log("MGI one-to-one classes:", len(pairs))

bm = bm[[(h, s) in pairs for h, s in zip(bm.hsym, bm.msym)]]
bm = bm.drop_duplicates("ensg").drop_duplicates("ensmusg").drop_duplicates("hsym").drop_duplicates("msym")
bm = bm.sort_values("ensg")[["ensg", "hsym", "ensmusg", "msym"]]
bm.to_csv(RES / "orthologs.tsv", sep="\t", index=False)
log("universe (both sources agree):", len(bm))
for g in ("CFD", "CSF3R", "CSF1R", "EPX", "PRG2", "CPA3", "HDC"):
    log(g, g in set(bm.hsym))
