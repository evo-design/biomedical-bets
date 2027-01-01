"""Bgee 16.0 expression scores (rank-based, 0 to 100, integrating all of a species' data) in heart (UBERON:0000948) and
skeletal muscle tissue (UBERON:0001134). These scores do not depend on TPM normalisation.

Outputs
  results/bgee_scores_within.tsv    per species: ITGB6 heart and skeletal muscle scores, heart minus muscle, and its
                                    percentile among all genes with both calls
  results/bgee_scores_species.tsv   per animal species: (heart minus muscle in the species) minus (the same in human), and
                                    ITGB6's percentile among one-to-one orthologs
"""
import pandas as pd

from common import COMPARA_NAME, IN, ITGB6, RES, log, orthologs

SPECIES = ["Homo_sapiens", "Mus_musculus", "Rattus_norvegicus", "Macaca_mulatta", "Macaca_fascicularis"]
TISS = {"UBERON:0000948": "heart", "UBERON:0001134": "skm"}
orth = orthologs()
D, rows = {}, []
for sp in SPECIES:
    parts = []
    for ch in pd.read_csv(IN / "bgee_calls" / f"{sp}_expr_simple.tsv.gz", sep="\t", chunksize=2_000_000,
                          usecols=["Gene ID", "Anatomical entity ID", "Expression", "Expression score"]):
        parts.append(ch[ch["Anatomical entity ID"].isin(TISS)])
    d = pd.concat(parts)
    d["t"] = d["Anatomical entity ID"].map(TISS)
    w = d.pivot_table(index="Gene ID", columns="t", values="Expression score", aggfunc="first").dropna(subset=["heart", "skm"])
    calls = d.pivot_table(index="Gene ID", columns="t", values="Expression", aggfunc="first")
    native_itgb6 = ITGB6
    if sp in COMPARA_NAME:
        o = orth[COMPARA_NAME[sp]]
        native_itgb6 = o.index[o == ITGB6][0]
        w = w[w.index.isin(o.index)]
        w.index = o.reindex(w.index).values
        w = w[~w.index.duplicated(keep=False)]
    w["delta"] = w.heart - w.skm
    D[sp] = w
    g = w.loc[ITGB6]
    rows.append(dict(species=sp, n_genes=len(w), heart_score=g.heart, skm_score=g.skm, delta=g.delta,
                     pct_delta_within=100 * (w.delta < g.delta).mean(),
                     heart_call=calls.loc[native_itgb6, "heart"], skm_call=calls.loc[native_itgb6, "skm"]))
within = pd.DataFrame(rows)
within.to_csv(RES / "bgee_scores_within.tsv", sep="\t", index=False)
log(within.round(2).to_string(index=False))

X = []
h = D["Homo_sapiens"]
for sp in SPECIES[1:]:
    j = D[sp][["delta"]].join(h[["delta"]], lsuffix="_x", rsuffix="_h", how="inner")
    dd = j.delta_x - j.delta_h
    v = dd[ITGB6]
    X.append(dict(species=sp, n_genes=len(dd), delta_species=j.loc[ITGB6, "delta_x"], delta_human=j.loc[ITGB6, "delta_h"],
                  difference=v, pct=100 * (dd < v).mean(), z=(v - dd.median()) / dd.std()))
X = pd.DataFrame(X)
X.to_csv(RES / "bgee_scores_species.tsv", sep="\t", index=False)
log(X.round(2).to_string(index=False))
