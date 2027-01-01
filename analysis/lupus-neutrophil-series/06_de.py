"""What the labels change: differential expression, SLE against healthy controls, under each labelling.

pydeseq2 0.5.4 (median-of-ratios, Wald test, Benjamini-Hochberg). Genes with >= 10 counts in at least as many samples
as the smaller group are kept. Contrast SLE vs HC.
  GSE293224 adults: title labels (8 SLE vs 9 HC); characteristics labels (5 vs 12); characteristics with country as a
  covariate (UK / Thailand; not estimable under title labels, checked by the design rank); the same with one of the
  two same-person adult SLE libraries dropped (4 vs 12).
  GSE261866: as deposited (15 vs 12); one copy of the duplicated library removed (14 vs 12); the 20 samples in NCBI's
  GEO2R counts (13 vs 7).
Gene sets (Reactome): interferon alpha/beta signaling R-HSA-909733, autophagy R-HSA-9612973. Per set: median Wald
statistic of set genes, two-sided Mann-Whitney test of set genes against all other tested genes, and an activation z
in the style of pathway tools: (set genes up - down at unadjusted p < 0.05) / sqrt(up + down).
Writes results/de_summary.tsv, results/de_genes_<comparison>.tsv.gz (gene-level statistics), results/de_checks.json,
and results/reactome_sets.tsv (the genes of both sets).
"""
import json
import os
import sys
import warnings

import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import DL, RES, series_matrix

warnings.filterwarnings("ignore")


def reactome(acc):
    d = json.load(open(DL / "reactome" / f"{acc}.json"))
    return {x["geneName"][0] for x in d if x.get("databaseName") == "UniProt" and x.get("geneName")}


SETS = {"IFNab": reactome("R-HSA-909733"), "autophagy": reactome("R-HSA-9612973")}
# the set members, so that the figures stage reads only results/
pd.DataFrame([dict(set=k, gene=g) for k, v in SETS.items() for g in sorted(v)]).to_csv(
    RES / "reactome_sets.tsv", sep="\t", index=False)
mane = pd.read_csv(DL / "mane" / "MANE.GRCh38.v1.5.summary.txt.gz", sep="\t")
mane = mane[mane.MANE_status == "MANE Select"]
ens2sym = dict(zip(mane.Ensembl_Gene.str.replace(r"\.\d+$", "", regex=True), mane.symbol))
ent2sym = dict(zip(mane["#NCBI_GeneID"].str.replace("GeneID:", "").astype(int), mane.symbol))
rows, tops, checks = [], {}, {}


def run_de(counts, groups, name, covar=None):
    s = groups.index.tolist()
    X = counts[s]
    nmin = int(min((groups == "SLE").sum(), (groups == "HC").sum()))
    X = X[(X >= 10).sum(axis=1) >= nmin]
    meta = pd.DataFrame({"group": groups.values}, index=s)
    design = "~group"
    if covar is not None:
        meta["cov"] = covar.reindex(s).values
        design = "~cov + group"
    dds = DeseqDataSet(counts=X.T.astype(int), metadata=meta, design=design, quiet=True, n_cpus=1)
    dds.deseq2()
    ds = DeseqStats(dds, contrast=["group", "SLE", "HC"], quiet=True)
    ds.summary()
    r = ds.results_df.copy().sort_index()
    r.round(6).to_csv(RES / f"de_genes_{name}.tsv.gz", sep="\t")
    padj = r.padj.fillna(1)
    o = dict(comparison=name, design=design, n_SLE=int((groups == "SLE").sum()), n_HC=int((groups == "HC").sum()),
             genes_tested=int(r.stat.notna().sum()), deg_fdr05=int((padj < 0.05).sum()),
             deg_up=int(((padj < 0.05) & (r.log2FoldChange > 0)).sum()),
             deg_down=int(((padj < 0.05) & (r.log2FoldChange < 0)).sum()))
    rr = r.dropna(subset=["stat"])
    for k, gs in SETS.items():
        ins = rr.index.isin(list(gs))
        sig = rr[ins & (rr.pvalue < 0.05)]
        up, dn = int((sig.log2FoldChange > 0).sum()), int((sig.log2FoldChange < 0).sum())
        o.update({f"{k}_n": int(ins.sum()), f"{k}_median_stat": float(np.median(rr.stat[ins])),
                  f"{k}_mw_p": float(stats.mannwhitneyu(rr.stat[ins], rr.stat[~ins]).pvalue),
                  f"{k}_up": up, f"{k}_down": dn, f"{k}_z": float((up - dn) / np.sqrt(up + dn)) if up + dn else 0.0})
    rows.append(o)
    tops[name] = set(r.sort_values("pvalue").index[:200])
    print(name, {k: o[k] for k in ("n_SLE", "n_HC", "deg_fdr05", "IFNab_median_stat", "IFNab_z")}, flush=True)
    return r


# ------------------------------------------------------------------ GSE293224 adults
c = pd.read_csv(DL / "geo" / "GSE293224_Grace_counts_raw.csv.gz", index_col=0).groupby(level=0).sum()
m = pd.read_csv(RES / "gse293224_samples.tsv", sep="\t").set_index("library")
ad = m[m.age == "adult"]
for lab in ("title", "char"):
    g = ad[f"{lab}_group"]
    run_de(c, g, f"GSE293224_adult_{lab}")
    X = np.column_stack([np.ones(len(ad)), (ad.batch == "UK").astype(float), (g == "SLE").astype(float)])
    checks[f"GSE293224_adult_{lab}_country_design_rank"] = int(np.linalg.matrix_rank(X))
run_de(c, ad.char_group, "GSE293224_adult_char_country", covar=ad.batch)
ad4 = ad.drop(index="aSLE-UOL-4")
run_de(c, ad4.char_group, "GSE293224_adult_char_country_4people", covar=ad4.batch)

# ------------------------------------------------------------------ GSE261866
c2 = pd.read_csv(DL / "geo" / "GSE261866_gene_counts.txt.gz", sep="\t", index_col=0)
c2.index = c2.index.str.replace(r"\.\d+$", "", regex=True)
c2.columns = [str(x) for x in c2.columns]
c2 = c2[c2.index.isin(ens2sym)]
c2.index = c2.index.map(ens2sym)
c2 = c2.groupby(level=0).sum()
m2 = series_matrix("GSE261866")
grp = pd.Series(np.where(m2["disease state"].str.contains("lupus"), "SLE", "HC"), index=m2.description1)
r_dep = run_de(c2, grp, "GSE261866_deposited")
r_ded = run_de(c2, grp.drop("1235189"), "GSE261866_dedup")
cn = pd.read_csv(DL / "geo" / "GSE261866_raw_counts_GRCh38.p13_NCBI.tsv.gz", sep="\t", index_col=0)
checks["ncbi_counts_gsms"] = sorted(cn.columns.tolist())
checks["ncbi_counts_has_sle_pmn5_GSM8153232"] = "GSM8153232" in cn.columns
checks["ncbi_counts_has_sle_pmn13_GSM8153240"] = "GSM8153240" in cn.columns
cn = cn[cn.index.isin(ent2sym)]
cn.index = cn.index.map(ent2sym)
cn = cn.groupby(level=0).sum()
gsm2grp = dict(zip(m2.gsm, np.where(m2["disease state"].str.contains("lupus"), "SLE", "HC")))
run_de(cn, pd.Series({k: gsm2grp[k] for k in sorted(cn.columns)}), "GSE261866_geo2r_ncbi20")
# genes named by a 2024 reuse of GSE261866 (SLE 15, HC 12)
checks["named_genes"] = {g: {"deposited_log2fc": float(r_dep.loc[g, "log2FoldChange"]), "deposited_p": float(r_dep.loc[g, "pvalue"]),
                             "dedup_log2fc": float(r_ded.loc[g, "log2FoldChange"]), "dedup_p": float(r_ded.loc[g, "pvalue"])}
                         for g in ("RO60", "MOV10", "CGAS", "ZBP1")}

S = pd.DataFrame(rows)
S["top200_overlap"] = ""
for a, b in (("GSE293224_adult_title", "GSE293224_adult_char"), ("GSE261866_deposited", "GSE261866_dedup")):
    S.loc[S.comparison.isin([a, b]), "top200_overlap"] = len(tops[a] & tops[b])
S.to_csv(RES / "de_summary.tsv", sep="\t", index=False, float_format="%.6g")
json.dump(checks, open(RES / "de_checks.json", "w"), indent=1, sort_keys=True)
print(S.T.to_string())
print(json.dumps(checks, indent=1))
