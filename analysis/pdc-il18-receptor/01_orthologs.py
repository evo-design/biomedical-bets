"""Human-mouse one-to-one orthologs: Ensembl BioMart one2one pairs whose two symbols also form a one-to-one class in
the MGI homology report. Writes results/orthologs.tsv (ensg, hsym, ensmusg, msym)."""
import gzip
import hashlib
import sys

import pandas as pd

from common import IN, RES, log

# sha256 of the inputs behind the page: the Ensembl release 116 BioMart download (archived, so a mismatch is an
# error) and the uncompressed MGI report of December 22, 2026 (MGI updates it in place, so a mismatch is a warning)
BM_SHA256 = "c0b6a7efb1317dc04f6a3eaae860ad0f437043954eeb2fa8db5aeaf8c54064df"
MGI_SHA256 = "f824a9b19408052b1f02fc0869e858e51979f1c7b787ffa9085996ae78c424b3"
got = hashlib.sha256((IN / "orthologs" / "biomart_human_mouse_orthologs.tsv").read_bytes()).hexdigest()
if got != BM_SHA256:
    raise SystemExit(f"biomart_human_mouse_orthologs.tsv: sha256 {got} differs from the Ensembl 116 copy ({BM_SHA256})")
got = hashlib.sha256(gzip.decompress((IN / "orthologs" / "HOM_MouseHumanSequence.rpt.gz").read_bytes())).hexdigest()
if got != MGI_SHA256:
    print(f"WARNING: HOM_MouseHumanSequence.rpt sha256 {got} differs from the copy used for the page ({MGI_SHA256}); "
          "the ortholog universe may change by a few genes", file=sys.stderr, flush=True)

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
for g in ("IL18R1", "IL18RAP", "LILRA4", "CLEC4C"):
    log(g, g in set(bm.hsym))
