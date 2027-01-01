"""ART1 in the heart across development in five species, from the Cardoso-Moreira et al. 2019 organ series (one
laboratory and protocol for all species). Writes the adult heart values (median RPKM over adult samples), ART1 by
developmental stage, and the rank of ART1 among human-mouse one-to-one orthologs by the mouse-over-human adult heart
contrast, log2((mouse + 1) / (human + 1)), among genes with at least 1 RPKM in either adult heart."""
import numpy as np
import pandas as pd

from common import IN, RES, log

SP = {  # file, adult stages, gene ids (ART1 ortholog(s) first)
    "Mouse": ("E-MTAB-6798_Mouse", ["P63"], {"ART1": ["ENSMUSG00000030996"], "ART3": ["ENSMUSG00000034842"],
                                            "TNNT2": ["ENSMUSG00000026414"]}),
    "Rat": ("E-MTAB-6811_Rat", ["P112"], {"ART1": ["ENSRNOG00000020251"], "ART3": ["ENSRNOG00000002256"],
                                          "TNNT2": ["ENSRNOG00000033734"]}),
    "Rabbit": ("E-MTAB-6782_Rabbit", ["P186"], {"ART1": ["ENSOCUG00000022791"], "ART3": ["ENSOCUG00000003372"],
                                                "TNNT2": ["ENSOCUG00000015634"]}),
    "Rhesus macaque": ("E-MTAB-6813_Rhesus", ["P1095", "P3285", "P5475", "P8030"],
                       {"ART1": ["ENSMMUG00000003948"], "ART3": ["ENSMMUG00000020907"]}),
    "Human": ("E-MTAB-6814_Human", ["youngAdult", "olderMidAge"], {"ART1": ["ENSG00000129744"], "ART3": ["ENSG00000156219"],
                                                                    "TNNT2": ["ENSG00000118194"]}),
}


def read(f):
    df = pd.read_csv(IN / "cm2019" / f"{f}.RPKM.txt", sep=" ", index_col=0)
    df.columns = [c.strip('"') for c in df.columns]
    df.index = [i.strip('"') for i in df.index]
    return df


rows, dev, adult = [], [], {}
for sp, (f, ad_stages, genes) in SP.items():
    df = read(f)
    hc = [c for c in df.columns if c.startswith("Heart.")]
    ad = [c for c in hc if c.split(".")[1] in ad_stages]
    adult[sp] = df[ad]
    for g, ids in genes.items():
        gid = ids[0]
        if gid not in df.index:
            raise SystemExit(f"{sp} {g} {gid} missing from the RPKM table")
        v = df.loc[gid, ad].astype(float)
        allh = df.loc[gid, hc].astype(float)
        rows.append(dict(species=sp, gene=g, gene_id=gid, n_adult=len(ad), adult_median=float(v.median()),
                         adult_mean=float(v.mean()), n_heart_all_stages=len(hc), max_all_stages=float(allh.max()),
                         n_all_stages_gt0=int((allh > 0).sum())))
    # ART1 by stage, in stage order of the table
    a1 = df.loc[genes["ART1"][0], hc].astype(float)
    order = list(dict.fromkeys(c.split(".")[1] for c in hc))
    for i, st in enumerate(order):
        v = a1[[c for c in hc if c.split(".")[1] == st]]
        dev.append(dict(species=sp, stage=st, stage_index=i, n=len(v), art1_median=float(v.median()),
                        adult=st in ad_stages))
    log(sp, "heart samples", len(hc), "adult", len(ad))
pd.DataFrame(rows).to_csv(RES / "cm2019_adult_heart.tsv", sep="\t", index=False)
pd.DataFrame(dev).to_csv(RES / "cm2019_heart_by_stage.tsv", sep="\t", index=False)

# --- rank of ART1 among human-mouse one-to-one orthologs by the mouse-over-human adult heart contrast ---
hm = pd.read_csv(IN / "ensembl" / "human_mouse_orthologs_ens116.tsv", sep="\t")
hm = hm[hm["Mouse homology type"] == "ortholog_one2one"].drop_duplicates("Gene stable ID").drop_duplicates("Mouse gene stable ID")
h = adult["Human"].median(axis=1)
m = adult["Mouse"].median(axis=1)
hm = hm[hm["Gene stable ID"].isin(h.index) & hm["Mouse gene stable ID"].isin(m.index)].copy()
hm["human"] = h.loc[hm["Gene stable ID"]].values
hm["mouse"] = m.loc[hm["Mouse gene stable ID"]].values
hm = hm[(hm.human >= 1) | (hm.mouse >= 1)].copy()
hm["log2_mouse_over_human"] = np.log2((hm.mouse + 1) / (hm.human + 1))
hm = hm.sort_values(["log2_mouse_over_human", "Gene stable ID"], ascending=[False, True]).reset_index(drop=True)
hm["rank"] = np.arange(1, len(hm) + 1)
hm[["Gene stable ID", "Gene name", "Mouse gene stable ID", "human", "mouse", "log2_mouse_over_human", "rank"]].to_csv(
    RES / "cm2019_mouse_over_human_heart.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
r = hm[hm["Gene stable ID"] == "ENSG00000129744"].iloc[0]
log("orthologs", len(hm), "ART1 rank", int(r["rank"]), "log2", round(float(r.log2_mouse_over_human), 2))
log(hm.head(8)[["Gene name", "human", "mouse", "log2_mouse_over_human"]].to_string())
