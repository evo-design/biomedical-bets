"""Gene matching across human, mouse, and fly.

Human genes (HGNC) are joined to their one-to-one mouse ortholog (Ensembl 116 BioMart) and their one-to-one fly
ortholog (Ensembl Compara 116 homologies); fly gene ids are matched to AFCA and Davie gene symbols through the
FlyBase symbol and synonym table (FB2026_04): current symbols first, then synonyms that point to a single gene.
Davie symbols that do not map keep their deposited FlyBase id if it is still current.
Input:  DATA/<slug>/ref/{hgnc_complete_set.txt.gz, human_mouse_orthologs_ens116.tsv, compara116_human_fly.tsv,
        fb_synonym_fb_2026_04.tsv.gz}, DATA/<slug>/fly/{pb_afca_head.npz, pb_davie.npz}
Output: DATA/<slug>/ref/ortholog_table.tsv; DATA/<slug>/ref/davie_afca_symbols.tsv (Davie symbol -> AFCA symbol for
        every Davie gene whose FlyBase id matches an AFCA gene, with or without a human ortholog; AFCA symbols reached
        from more than one Davie symbol are left out)"""
import gzip

import numpy as np
import pandas as pd

from common import D, orthologs

R = D / "ref"
cmp_ = pd.read_csv(R / "compara116_human_fly.tsv", sep="\t")
cmp_.columns = ["ensg", "species", "identity", "htype", "hgene", "hspecies", "hidentity", "hiconf"]
fly11 = cmp_[(cmp_.hspecies == "drosophila_melanogaster") & (cmp_.htype == "ortholog_one2one")][
    ["ensg", "hgene", "identity"]].rename(columns={"hgene": "fbgn"})
print("human-fly one-to-one pairs", len(fly11))

rows = []
with gzip.open(R / "fb_synonym_fb_2026_04.tsv.gz", "rt") as f:
    for line in f:
        if line.startswith("#") or not line.strip():
            continue
        p = line.rstrip("\n").split("\t")
        if not p[0].startswith("FBgn") or p[1] != "Dmel":
            continue
        rows.append((p[0], p[2], p[5].split("|") if len(p) > 5 and p[5] else []))
cur = {s: fb for fb, s, _ in rows}
synmap = {}
for fb, s, syn in rows:
    for x in syn:
        synmap.setdefault(x, set()).add(fb)


def map_fly(s):
    if s in cur:
        return cur[s], "current"
    if s in synmap and len(synmap[s]) == 1:
        return next(iter(synmap[s])), "synonym"
    return None, "unmapped"


afca_genes = list(np.load(D / "fly/pb_afca_head.npz", allow_pickle=True)["genes"])
fm = pd.DataFrame([(g,) + map_fly(g) for g in afca_genes], columns=["fly_sym", "fbgn", "how"])
z = np.load(D / "fly/pb_davie.npz", allow_pickle=True)
dav = pd.DataFrame({"fbgn": z["genes_fbgn"], "sym": z["genes_sym"]})
dm = pd.DataFrame([(r.sym, r.fbgn) + map_fly(r.sym) for r in dav.itertuples()],
                  columns=["fly_sym", "fbgn_old", "fbgn", "how"])
dm.loc[dm.fbgn.isna() & dav.fbgn.isin(set(cur.values())).values, "fbgn"] = dm.fbgn_old
print("AFCA symbols", fm.how.value_counts().to_dict(), "Davie symbols", dm.how.value_counts().to_dict())

T = orthologs()
T = T.merge(fly11, on="ensg", how="left")
T = T.merge(fm[["fbgn", "fly_sym"]].dropna().drop_duplicates("fbgn"), on="fbgn", how="left")
T = T.merge(dm[["fbgn", "fly_sym"]].dropna().drop_duplicates("fbgn").rename(columns={"fly_sym": "davie_sym"}),
            on="fbgn", how="left")
T.to_csv(R / "ortholog_table.tsv", sep="\t", index=False)
# Davie -> AFCA symbols through FlyBase ids, for all fly genes (used by the fly-fly comparisons)
afb = fm.dropna(subset=["fbgn"]).drop_duplicates("fbgn")[["fbgn", "fly_sym"]].rename(columns={"fly_sym": "afca_sym"})
br = dm.dropna(subset=["fbgn"]).merge(afb, on="fbgn")[["fly_sym", "afca_sym", "fbgn"]].rename(
    columns={"fly_sym": "davie_sym"})
amb = br.afca_sym.duplicated(keep=False)
br = br[~amb].drop_duplicates("davie_sym")
br.to_csv(R / "davie_afca_symbols.tsv", sep="\t", index=False)
print("Davie-AFCA symbol bridge", len(br), "symbols that differ", int((br.davie_sym != br.afca_sym).sum()),
      "ambiguous AFCA symbols left out", int(amb.sum()))
print("rows", len(T), "mouse 1:1", T.mmsym.notna().sum(), "fly 1:1 with AFCA symbol", T.fly_sym.notna().sum(),
      "fly and mouse", (T.mmsym.notna() & T.fly_sym.notna()).sum())
