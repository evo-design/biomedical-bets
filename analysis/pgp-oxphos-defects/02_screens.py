"""Step 02. PGP in other public CRISPR screens with mitochondrial lesions.

- HEK293, Monteuuis et al. 2025 (GEO GSE261899, MAGeCK MLE gene summary): 15 days of low-dose chloramphenicol (CAP,
  blocks mitochondrial translation), actinonin (ACT) or both, against an ethanol (EtOH) vehicle arm. The
  drug-specific score is the treatment beta minus the EtOH beta. Control: mitochondrial ribosome genes (MitoCarta3.0)
  should score higher under CAP, because a translation block masks the loss of the ribosome.
- K562, To et al. 2019 (ORCS 1364, 1367-1372): dZ scores under antimycin, piericidin, metformin, oligomycin,
  antimycin plus oligomycin (AO), chloramphenicol and ethidium bromide.
- NALM-6 mubritinib (ORCS 2002, Baccelli et al. 2019); NALM-6 ONC201 and ONC212 (ORCS 1365, 1366, Jacques et al.
  2020); RKO IMT1 (ORCS 2573, Mennuni et al. 2022).

Output: results/screens.json, results/hek293_hist.tsv (binned CAP-minus-EtOH scores) and results/hek293_betas.tsv
(EtOH and CAP betas per gene), both for the figure.
"""
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

from common import GENES, GEO, RES, dump, mitopathways, orcs_screen

out = {}
SYM = ["PGP", "GOT1", "PC", "PFKP", "CLPP"]

# ------------------------------------------------------------------ HEK293 (GSE261899)
M = pd.read_csv(GEO, sep="\t", encoding="latin-1").set_index("Gene")
cols = {"EtOH": "EtOH|beta", "CAP": "treatmentCAP|beta", "ACT": "treatmentAct|beta", "ACTCAP": "treatmentACTCa|beta"}
coerced = {}
for k, c in cols.items():
    x = pd.to_numeric(M[c], errors="coerce")
    bad = sorted(M.index[x.isna() & M[c].notna()].tolist())
    if bad:
        print(f"WARNING {c}: {len(bad)} non-numeric cells (spreadsheet-converted values) set to NaN: {bad[:10]}")
    coerced[k] = bad
    M[c] = x
if M.index.duplicated().any():
    raise RuntimeError("duplicate genes in GSE261899 gene summary")
ribo = [s for s in mitopathways()["Mitochondrial_ribosome"] if s in M.index]
h = {"n_genes_file": int(len(M)), "coerced_cells": coerced, "n_ribo": len(ribo),
     "ribo_median_EtOH_beta": float(M.loc[ribo, cols["EtOH"]].median()),
     "ribo_median_CAP_beta": float(M.loc[ribo, cols["CAP"]].median())}
for arm in ("CAP", "ACT", "ACTCAP"):
    s = (M[cols[arm]] - M[cols["EtOH"]]).dropna()
    pct = s.rank(pct=True)
    a, b = s[s.index.isin(ribo)], s[~s.index.isin(ribo)]
    h[arm] = {"n_genes": int(len(s)), "control_ribo_higher_p": float(mannwhitneyu(a, b, alternative="greater").pvalue),
              "ribo_median": float(a.median()), "other_median": float(b.median())}
    for g in SYM:
        if g in s.index:
            h[arm][g] = {"score": float(s[g]), "pct": float(pct[g])}
    if arm == "CAP":
        edges = np.arange(-1.5, 1.5001, 0.05)
        hist = pd.DataFrame({"lo": edges[:-1], "hi": edges[1:],
                             "n_all": np.histogram(s.clip(-1.4999, 1.4999), edges)[0],
                             "n_ribo": np.histogram(a.clip(-1.4999, 1.4999), edges)[0]})
        hist.to_csv(RES / "hek293_hist.tsv", sep="\t", index=False, float_format="%.4g")
bt = M[[cols["EtOH"], cols["CAP"]]].dropna().rename(columns={cols["EtOH"]: "beta_EtOH", cols["CAP"]: "beta_CAP"})
bt["ribo"] = bt.index.isin(ribo)
bt.sort_index().to_csv(RES / "hek293_betas.tsv", sep="\t", index_label="gene", float_format="%.5g")
for arm in ("EtOH", "CAP"):
    s = M[cols[arm]].dropna()
    pct = s.rank(pct=True)
    h[f"abs_{arm}"] = {g: {"beta": float(s[g]), "pct": float(pct[g]),
                           "fdr": float(M.at[g, arm + "|fdr" if arm == "EtOH" else "treatmentCAP|fdr"])}
                       for g in SYM if g in s.index}
    h[f"abs_{arm}"]["median_all"] = float(s.median())
out["hek293"] = h
print("HEK293", {k: v for k, v in h.items() if k != "coerced_cells"})

# ------------------------------------------------------------------ K562 To et al. 2019 (dZ)
to = {"antimycin": 1364, "AO": 1367, "chloramphenicol": 1368, "ethidium_bromide": 1369, "metformin": 1370,
      "oligomycin": 1371, "piericidin": 1372}
k = {}
for nm, sid in to.items():
    d = orcs_screen(sid)
    z = d["SCORE.1"].dropna()
    pct = z.rank(pct=True)
    k[nm] = {"n_genes": int(len(z))}
    for g in SYM:
        e = GENES[g]
        if e in z.index:
            k[nm][g] = {"dZ": float(z[e]), "pct": float(pct[e]), "hit": str(d.at[e, "HIT"])}
out["k562_to2019"] = k
print("K562", {nm: v.get("PGP") for nm, v in k.items()})


# ------------------------------------------------------------------ NALM-6 and RKO screens
def ranks(sid, scored_only):
    d = orcs_screen(sid)
    s = d["SCORE.1"].dropna()
    if scored_only:
        s = s[s != 0]
    return d, s, s.rank(pct=True)


d, s, pct = ranks(2002, False)
e = GENES["PGP"]
out["mubritinib"] = {"RANKS": float(s[e]), "p": float(d.at[e, "SCORE.2"]), "FDR": float(d.at[e, "SCORE.3"]),
                     "pct": float(pct[e]), "n_genes": int(len(s))}
onc = {}
for nm, sid in (("ONC201", 1365), ("ONC212", 1366)):
    d, s, pct = ranks(sid, True)
    onc[nm] = {g: {"RANKS": float(s[GENES[g]]), "pct": float(pct[GENES[g]])} for g in SYM if GENES[g] in s.index}
    onc[nm]["n_scored"] = int(len(s))
out["onc"] = onc
d = orcs_screen(2573)
s = d["SCORE.1"].dropna()
out["imt1"] = {"lfc": float(s[e]), "p": float(10 ** -d.at[e, "SCORE.2"]), "pct": float(s.rank(pct=True)[e]),
               "n_genes": int(len(s))}
print("mubritinib", out["mubritinib"], "ONC", {nm: v.get("PGP") for nm, v in onc.items()}, "IMT1", out["imt1"])
dump(out, "screens.json")
print("done")
