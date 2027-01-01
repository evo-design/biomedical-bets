"""Step 2: GDAP2 and other proteins after VPS35 knockout and rescue in H4 cells (Daly et al. 2023).

Contrasts (paired log2 fold changes published by the authors, one per preparation):
  lyso_wt     lysosome immunoprecipitates, VPS35 knockout vs wild type (7 pairs)
  lyso_rescue lysosome immunoprecipitates, knockout vs knockout rescued with VPS35-GFP (7 pairs)
  whole_wt    whole cells, knockout vs wild type (3 pairs)
  whole_rescue whole cells, knockout vs rescue (3 pairs)
For each protein: mean, number of negative pairs, one-sample t-test, and Benjamini-Hochberg q within each contrast among
proteins with at least 2 unique peptides in that compartment and every pair measured. Run on the normalized table
(Supplementary Data 2) and, as a check, on the raw table (Supplementary Data 1).
Outputs: results/daly_proteins.tsv (all proteins, normalized, with the ranking scores), results/daly_focus.tsv (named proteins, both tables),
results/daly_ranks.tsv, results/daly_clones.tsv, results/daly_lyso_minus_whole.tsv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import bh, daly, write_tsv  # noqa: E402

FOCUS = ["GDAP2", "VPS35", "VPS26A", "VPS26B", "VPS29", "SNX3", "TBC1D5", "SPG21", "LAMTOR1", "LAMTOR2", "LAMTOR3",
         "LAMTOR4", "LAMTOR5", "RRAGA", "RRAGC", "MTOR", "LAMP1", "WASHC1", "WASHC2C", "WASHC4", "WASHC5", "SORT1",
         "IGF2R"]
PREFIX = {"lyso_wt": "LysoIP_PairedLogFC_1.C_rep.", "lyso_rescue": "LysoIP_PairedLogFC_1.R_rep.",
          "whole_wt": "Whole_Cell_PairedLogFC_KO.WT_rep.", "whole_rescue": "Whole_Cell_PairedLogFC_KO.Rescue_rep."}
NPAIR = {"lyso_wt": 7, "lyso_rescue": 7, "whole_wt": 3, "whole_rescue": 3}
# Proteins with two accessions keep the one that carries the lysosome and whole-cell values (same pick as 04_numbers.py)
PICK = {"VPS35": "Q96QK1", "VPS29": "F8VXU5", "TBC1D5": "A0A024R2H0"}


def gene_row(tab, gname):
    """The row of `tab` for gene `gname`, using the picked accession for genes with two entries."""
    sub = tab[tab.gene == gname]
    if gname in PICK:
        sub = sub[sub.accession == PICK[gname]]
    assert len(sub) >= 1, gname
    return sub.iloc[0]


def col(h, name):
    """The column labeled `name` in header row 5 (or, failing that, row 2, where the raw table names the gene column)."""
    m = h.index[h.row5 == name]
    if len(m) == 0:
        m = h.index[h.row2 == name]
    assert len(m) == 1, (name, list(h.col[m]))
    return h.col[m[0]]


def ttest0(M):
    """Two-sided one-sample t-test against 0 per row, ignoring missing pairs (NaN where fewer than 2 pairs)."""
    n = M.notna().sum(axis=1).to_numpy()
    p = np.full(len(M), np.nan)
    ok = n >= 2
    m = M.mean(axis=1).to_numpy()[ok]
    sd = M.std(axis=1, ddof=1).to_numpy()[ok]
    t = m / (sd / np.sqrt(n[ok]))
    p[ok] = 2 * stats.t.sf(np.abs(t), n[ok] - 1)
    return p


def analyse(kind):
    d, h = daly(kind)
    h = h.set_index(h.col.str[1:].astype(int)).sort_index()
    gene = d[col(h, "Gene names  (primary )")]
    out = pd.DataFrame({"gene": gene, "accession": d[col(h, "Full")],
                        "uniq_lyso": pd.to_numeric(d[col(h, "LysoIP_Inf_ID.Metrics_X_Unique.Peptides")], errors="coerce"),
                        "uniq_whole": pd.to_numeric(d[col(h, "Whole_Cell_Inf_ID.Metrics_X_Unique.Peptides")],
                                                    errors="coerce")})
    for k, pre in PREFIX.items():
        cols = list(h.col[h.row5.str.startswith(pre)])
        assert len(cols) == NPAIR[k], (k, cols)
        M = d[cols].apply(pd.to_numeric, errors="coerce")
        out[f"{k}_n"] = M.notna().sum(axis=1)
        out[f"{k}_mean"] = M.mean(axis=1)
        out[f"{k}_nneg"] = (M < 0).sum(axis=1)
        out[f"{k}_p"] = ttest0(M)
        uniq = out.uniq_lyso if k.startswith("lyso") else out.uniq_whole
        ok = (uniq >= 2) & (out[f"{k}_n"] == NPAIR[k]) & out[f"{k}_p"].notna()
        out[f"{k}_tested"] = ok
        out[f"{k}_q"] = np.nan
        out.loc[ok, f"{k}_q"] = bh(out.loc[ok, f"{k}_p"])
        if kind == "normalised":
            for i, c in enumerate(cols):
                out[f"{k}_rep{i + 1}"] = M[c]
    for nm, lab in [("pub_lyso_wt_fdr", "LysoIP_Stats_1.C_FDR"), ("pub_lyso_rescue_fdr", "LysoIP_Stats_1.R_FDR"),
                    ("pub_whole_wt_fdr", "Whole_Cell_Stats_KO.WT_FDR"),
                    ("pub_whole_rescue_fdr", "Whole_Cell_Stats_KO.Rescue_FDR")]:
        out[nm] = pd.to_numeric(d[col(h, lab)], errors="coerce")
    if kind == "normalised":
        rna = h.index[h.row2 == "RNA Stats"]
        assert len(rna) == 1
        c0 = rna[0]
        assert h.loc[c0, "row4"] == "LogFC" and h.loc[c0 + 1, "row4"] == "FDR" and h.loc[c0, "row3"] == "VPS35 KO/Wild-Type"
        kr = h.index[(h.row3 == "VPS35 KO/VPS35-GFP") & (h.index > c0)]
        assert len(kr) == 1 and h.loc[kr[0], "row4"] == "LogFC"
        out["rna_ko_wt_lfc"] = pd.to_numeric(d[h.loc[c0, "col"]], errors="coerce")
        out["rna_ko_wt_fdr"] = pd.to_numeric(d[h.loc[c0 + 1, "col"]], errors="coerce")
        out["rna_ko_rescue_lfc"] = pd.to_numeric(d[h.loc[kr[0], "col"]], errors="coerce")
        out["rna_ko_rescue_fdr"] = pd.to_numeric(d[h.loc[kr[0] + 1, "col"]], errors="coerce")
        # Lysosome pairs by preparation: KO minus wild-type abundance within each TMT fraction (F2-F8) of each knockout
        # clone, checked against the published paired fold changes.
        ab = h[h.row5.str.startswith("LysoIP_Quantification_Log2.Normalised.Abundances_")]
        lab = ab.row5.str.extract(r"_(F\d+)_\w+?_Sample_(\w+?)(?:\.A)?$")
        lab.columns = ["frac", "sample"]
        lab["col"] = ab.col.to_numpy()
        ko = lab[lab["sample"].isin(["15", "16"])].set_index("frac")
        wt = lab[lab["sample"] == "Con"].set_index("frac")
        fr = sorted(ko.index, key=lambda f: int(f[1:]))
        diffs = {}
        for f in fr:
            diffs[f] = pd.to_numeric(d[ko.loc[f, "col"]], errors="coerce") - pd.to_numeric(d[wt.loc[f, "col"]], errors="coerce")
        rep = [out[f"lyso_wt_rep{i + 1}"] for i in range(7)]
        for i, f in enumerate(fr):      # reps 1-7 are fractions F2-F8 in order
            both = diffs[f].notna() & rep[i].notna()
            assert np.allclose(diffs[f][both], rep[i][both], atol=1e-9), f
        clones = {"15": [i for i, f in enumerate(fr) if ko.loc[f, "sample"] == "15"],
                  "16": [i for i, f in enumerate(fr) if ko.loc[f, "sample"] == "16"]}
        return out, clones, fr
    return out, None, None


norm, clones, fr = analyse("normalised")
raw, _, _ = analyse("raw")
named = norm.gene.notna() & ~norm.gene.isin(["", "NA", "#N/A"])
norm["named"] = named

foc = []
for kind, T in [("normalised", norm), ("raw", raw)]:
    s = T[T.gene.isin(FOCUS)].copy()
    s.insert(0, "table", kind)
    foc.append(s[[c for c in s.columns if "_rep" not in c]])
write_tsv(pd.concat(foc).sort_values(["table", "gene"]), "daly_focus.tsv")

# Ranks (most negative first)
rows = []
full = {k: norm[f"{k}_n"] == NPAIR[k] for k in NPAIR}
sets = {
    "combined": named & (norm.uniq_lyso >= 2) & (norm.uniq_whole >= 2) & full["lyso_wt"] & full["lyso_rescue"]
    & full["whole_wt"] & full["whole_rescue"],
    "combined_all_entries": (norm.uniq_lyso >= 2) & (norm.uniq_whole >= 2) & full["lyso_wt"] & full["lyso_rescue"]
    & full["whole_wt"] & full["whole_rescue"],
    "lysosome": (norm.uniq_lyso >= 2) & full["lyso_wt"] & full["lyso_rescue"],
    "whole_cell": (norm.uniq_whole >= 2) & full["whole_wt"] & full["whole_rescue"],
}
score = {
    "combined": norm[[f"{k}_mean" for k in NPAIR]].max(axis=1),
    "lysosome": norm[["lyso_wt_mean", "lyso_rescue_mean"]].max(axis=1),
    "whole_cell": norm[["whole_wt_mean", "whole_rescue_mean"]].max(axis=1),
}
score["combined_all_entries"] = score["combined"]
for nm in ["combined", "lysosome", "whole_cell"]:
    norm[f"in_{nm}"] = sets[nm]
    norm[f"score_{nm}"] = score[nm]
write_tsv(norm.drop(columns=[c for c in norm.columns if "_rep" in c]), "daly_proteins.tsv")
for nm, S in sets.items():
    v = score[nm][S]
    rk = v.rank(method="min")
    order = v.sort_values().index[:5]
    rows.append(dict(set=nm, n=int(S.sum()), gdap2_rank=int(rk[norm.gene[S] == "GDAP2"].iloc[0]),
                     gdap2_score=float(v[norm.gene[S] == "GDAP2"].iloc[0]),
                     top5=";".join(f"{norm.gene[i]}|{norm.accession[i]}:{v[i]:.3f}" for i in order)))
for k in NPAIR:   # GDAP2 rank by each contrast's q among tested proteins
    T = norm[norm[f"{k}_tested"]]
    rk = T[f"{k}_mean"].rank(method="min")
    rows.append(dict(set=f"{k}_mean", n=len(T), gdap2_rank=int(rk[T.gene == "GDAP2"].iloc[0]),
                     gdap2_score=float(T.loc[T.gene == "GDAP2", f"{k}_mean"].iloc[0]),
                     top5=";".join(f"{g}:{x:.3f}" for g, x in T.sort_values(f"{k}_mean")[["gene", f"{k}_mean"]]
                                   .head(5).itertuples(index=False))))
write_tsv(pd.DataFrame(rows), "daly_ranks.tsv")

# Lysosomal change beyond the whole-cell change
c = norm[(norm.uniq_lyso >= 2) & (norm.uniq_whole >= 2) & full["lyso_wt"] & full["whole_wt"]].copy()
c["lyso_minus_whole"] = c.lyso_wt_mean - c.whole_wt_mean
g = c[c.gene == "GDAP2"].iloc[0]
write_tsv(pd.DataFrame([dict(n=len(c), gdap2=g.lyso_minus_whole, pct_below=100 * (c.lyso_minus_whole < g.lyso_minus_whole).mean(),
                             median=c.lyso_minus_whole.median())]), "daly_lyso_minus_whole.tsv")

# Per knockout clone (lysosome, knockout vs wild type)
cl = []
for gname in ["GDAP2", "VPS35", "VPS26A", "VPS29", "SPG21"]:
    r = gene_row(norm, gname)
    for cname, idx in clones.items():
        v = np.array([r[f"lyso_wt_rep{i + 1}"] for i in idx], float)
        cl.append(dict(gene=gname, clone=cname, fractions=",".join(fr[i] for i in idx), n=int(np.isfinite(v).sum()),
                       mean=float(np.nanmean(v)), values=",".join(f"{x:.4f}" for x in v)))
write_tsv(pd.DataFrame(cl), "daly_clones.tsv")

# Per-pair values for the figure
reps = []
for gname in ["GDAP2", "VPS35", "SPG21"]:
    r = gene_row(norm, gname)
    for k in NPAIR:
        for i in range(NPAIR[k]):
            reps.append(dict(gene=gname, contrast=k, rep=i + 1, log2fc=r[f"{k}_rep{i + 1}"],
                             clone=next((cn for cn, idx in clones.items() if i in idx), "") if k == "lyso_wt" else ""))
write_tsv(pd.DataFrame(reps), "daly_pairs.tsv")
print(pd.DataFrame(rows).to_string(index=False))
print(norm.loc[norm.gene == "GDAP2", ["lyso_wt_mean", "lyso_wt_q", "lyso_rescue_mean", "lyso_rescue_q", "whole_wt_mean",
                                      "whole_wt_q", "whole_rescue_mean", "whole_rescue_q", "rna_ko_wt_lfc",
                                      "rna_ko_wt_fdr"]].to_string())
