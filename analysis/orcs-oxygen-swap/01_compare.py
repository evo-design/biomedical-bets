#!/usr/bin/env python3
"""Step 01: compare the two BioGRID-ORCS records of the Jain et al. 2020 oxygen screen with the authors' Table S1,
with the authors' raw guide counts, and with the AssayBench entries built from the records.

Inputs (fetch_data.sh): ORCS 2.0.19 screens 1145 and 1146 and the screen index; Jain 2020 Table S1 (mmc1.xlsx);
AssayBench `biogrid` parquet; today's live ORCS pages and the release archive listing.
Outputs (results/): gene_table.tsv, guide_lfc_gene.tsv, composition.tsv, benchmark_scores.tsv, anchors.tsv,
live_check.tsv, numbers_01.json.
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
RES.mkdir(exist_ok=True)
DL = DATA / "orcs-oxygen-swap" / "dl"
N = {}

# ------------------------------------------------------------------ ORCS index and the two records
idx = pd.read_csv(DL / "orcs" / "BIOGRID-ORCS-SCREEN_INDEX-2.0.19.index.tab.txt", sep="\t", dtype=str)
jain = idx[idx["SOURCE_ID"] == "32259488"].set_index("#SCREEN_ID")
assert sorted(jain.index) == ["1145", "1146"], jain.index.tolist()
N["orcs_n_screens_in_index"] = int(idx["#SCREEN_ID"].nunique())
for s in ("1145", "1146"):
    r = jain.loc[s]
    N[f"orcs_{s}_label"] = f"{r['CONDITION_NAME']} ({r['CONDITION_DOSAGE']})"
    N[f"orcs_{s}_n_hits_index"] = int(r["NUMBER_OF_HITS"])
    N[f"orcs_{s}_criterion"] = r["SIGNIFICANCE_CRITERIA"]
    N[f"orcs_{s}_notes"] = r["NOTES"]
    N[f"orcs_{s}_rationale"] = r["SCREEN_RATIONALE"]
    N[f"orcs_{s}_cell_line"] = r["CELL_LINE"]


def read_orcs(s):
    d = pd.read_csv(DL / "orcs" / f"BIOGRID-ORCS-SCREEN_{s}-2.0.19.screen.tab.txt", sep="\t", dtype=str)
    d["p"] = pd.to_numeric(d["SCORE.1"], errors="raise")
    d["q"] = pd.to_numeric(d["SCORE.2"], errors="raise")
    N[f"orcs_{s}_rows"] = int(len(d))
    rep = d[d.duplicated("OFFICIAL_SYMBOL", keep=False)]
    # the only repeated symbol is the placeholder 0, and none of those rows is a hit
    assert set(rep["OFFICIAL_SYMBOL"]) <= {"0"} and not (rep["HIT"] == "YES").any(), sorted(set(rep["OFFICIAL_SYMBOL"]))[:5]
    n_dup = int(d.duplicated("OFFICIAL_SYMBOL").sum())
    N[f"orcs_{s}_duplicate_symbol_rows_dropped"] = n_dup
    if n_dup:
        print(f"ORCS {s}: dropping {n_dup} rows with a repeated OFFICIAL_SYMBOL (first kept)", flush=True)
    d = d.drop_duplicates("OFFICIAL_SYMBOL").set_index("OFFICIAL_SYMBOL")
    return d


orcs = {s: read_orcs(s) for s in ("1145", "1146")}

# ------------------------------------------------------------------ authors' Table S1
xl = DL / "jain2020_mmc1.xlsx"
t = pd.read_excel(xl, sheet_name="MAGeCK 21% vs 1% O2 (day15)", dtype={"Gene ID": str})
t = t.rename(columns=lambda c: str(c).strip())
t = t[["Gene ID", "pval_21v1", "fdr.21v1", "pval_1v21", "fdr.1vs21"]].dropna(subset=["Gene ID"]).set_index("Gene ID")
assert t.index.is_unique
N["jain_rows"] = int(len(t))
sel = pd.read_excel(xl, sheet_name="MAGeCK selectively essential", header=None, dtype=str)
assert str(sel.iloc[0, 0]).startswith("Genes selectively essential in 21% vs 1%")
assert str(sel.iloc[0, 5]).startswith("Genes selectively essential in 1% vs 21%")
list21 = sel.iloc[2:, 1].dropna().astype(str).str.strip().tolist()
list1 = sel.iloc[2:, 6].dropna().astype(str).str.strip().tolist()
list21, list1 = [g for g in list21 if g], [g for g in list1 if g]
N["jain_n_21pct_list"], N["jain_n_1pct_list"] = len(list21), len(list1)
N["jain_21pct_list_first"], N["jain_1pct_list_first"] = list21[0], list1[0]
# the authors' lists are the FDR <= 0.10 genes of the two one-sided tests
N["jain_21pct_list_equals_fdr_1vs21"] = set(list21) == set(t.index[t["fdr.1vs21"] <= 0.10])
N["jain_1pct_list_equals_fdr_21v1"] = set(list1) == set(t.index[t["fdr.21v1"] <= 0.10])
assert N["jain_21pct_list_equals_fdr_1vs21"] and N["jain_1pct_list_equals_fdr_21v1"]
S21, S1 = set(list21), set(list1)

# ------------------------------------------------------------------ gene-by-gene comparison
rows = []
for s, d in orcs.items():
    common = d.index.intersection(t.index)
    N[f"orcs_{s}_n_matched"] = int(len(common))
    a = d.loc[common, "p"].to_numpy(float)
    aq = d.loc[common, "q"].to_numpy(float)
    for side, pc, qc in (("1pct", "pval_21v1", "fdr.21v1"), ("21pct", "pval_1v21", "fdr.1vs21")):
        b = t.loc[common, pc].to_numpy(float)
        bq = t.loc[common, qc].to_numpy(float)
        N[f"orcs_{s}_vs_{side}_p_equal_frac"] = float(np.isclose(a, b, rtol=1e-3, atol=1e-9).mean())
        N[f"orcs_{s}_vs_{side}_fdr_equal_frac"] = float(np.isclose(aq, bq, rtol=1e-3, atol=1e-6).mean())
        N[f"orcs_{s}_vs_{side}_spearman"] = float(stats.spearmanr(a, b).statistic)
    hits = set(d.index[d["HIT"] == "YES"])
    q10 = set(d.index[d["q"] <= 0.10])
    N[f"orcs_{s}_n_hit_yes"] = len(hits)
    N[f"orcs_{s}_n_fdr_le_0.10"] = len(q10)
    N[f"orcs_{s}_hits_in_21pct_list"] = len(hits & S21)
    N[f"orcs_{s}_hits_in_1pct_list"] = len(hits & S1)
    N[f"orcs_{s}_hits_in_neither"] = len(hits - S21 - S1)
    # flags at FDR <= 0.10 whose symbol is in neither list (the authors' lists are exactly their FDR <= 0.10 genes)
    N[f"orcs_{s}_hits_fdr_le_0.10_in_neither"] = len((hits & q10) - S21 - S1)
    # these flags fall outside both lists only because their symbols are absent from the authors' table
    assert not (((hits & q10) - S21 - S1) & set(t.index))
    N[f"orcs_{s}_max_fdr_among_hits"] = float(d.loc[d["HIT"] == "YES", "q"].max())
    N[f"orcs_{s}_max_p_among_hits"] = float(d.loc[d["HIT"] == "YES", "p"].max())
    N[f"orcs_{s}_n_genes_p_le_max_hit_p"] = int((d["p"] <= N[f"orcs_{s}_max_p_among_hits"]).sum())
    N[f"orcs_{s}_n_hits_fdr_gt_0.10"] = int(((d["HIT"] == "YES") & (d["q"] > 0.10)).sum())
    N[f"orcs_{s}_n_fdr_le_0.10_not_hit"] = int(((d["HIT"] != "YES") & (d["q"] <= 0.10)).sum())
    for g in common:
        rows.append((s, g, d.at[g, "p"], d.at[g, "q"], d.at[g, "HIT"], t.at[g, "pval_21v1"], t.at[g, "pval_1v21"],
                     g in S1, g in S21))
gt = pd.DataFrame(rows, columns=["screen", "gene", "orcs_p", "orcs_fdr", "orcs_hit", "jain_pval_21v1",
                                 "jain_pval_1v21", "in_jain_1pct_list", "in_jain_21pct_list"])
gt.sort_values(["screen", "gene"]).to_csv(RES / "gene_table.tsv", sep="\t", index=False)
# genes unflagged in 1146 despite FDR <= 0.10, first by FDR
d6 = orcs["1146"]
miss = d6[(d6["HIT"] != "YES") & (d6["q"] <= 0.10)].sort_values(["q", "p"])
N["orcs_1146_first_unflagged_fdr_gene"] = miss.index[0]
N["orcs_1146_first_unflagged_fdr"] = float(miss["q"].iloc[0])

ANCH = ["GLRX5", "CLUH", "PDHB", "FXN", "SOD2", "MCAT", "AMFR", "SREBF1", "PEX10", "ADIPOR2", "PEX5", "VHL"]
an = []
for g in ANCH:
    an.append({"gene": g, "jain_pval_21v1": t.at[g, "pval_21v1"], "jain_pval_1v21": t.at[g, "pval_1v21"],
               "in_21pct_list": g in S21, "in_1pct_list": g in S1,
               "orcs_1145_p": orcs["1145"].at[g, "p"], "orcs_1145_hit": orcs["1145"].at[g, "HIT"],
               "orcs_1146_p": orcs["1146"].at[g, "p"], "orcs_1146_hit": orcs["1146"].at[g, "HIT"]})
an = pd.DataFrame(an)
for g in ("PEX5", "VHL", "GLRX5", "FXN"):
    N[f"orcs_1145_p_{g}"] = float(orcs["1145"].at[g, "p"])

# ------------------------------------------------------------------ raw guide counts (labelled by condition)
raw = pd.read_excel(xl, sheet_name="sgRNA_raw_counts")
c21 = [c for c in raw.columns if re.fullmatch(r"day15\.21_O2\.rep\d", str(c))]
c1 = [c for c in raw.columns if re.fullmatch(r"day15\.1_O2\.rep\d", str(c))]
assert len(c21) == 3 and len(c1) == 3, (c21, c1)
N["guides_n"] = int(len(raw))
cnt = raw[c21 + c1].astype(float)
cnt = cnt / cnt.sum(axis=0) * 1e6                                     # counts per million guides, per sample
l2 = np.log2(cnt[c21].mean(axis=1) + 1) - np.log2(cnt[c1].mean(axis=1) + 1)
g = pd.DataFrame({"gene": raw["Annotated Gene Symbol"].astype(str), "lfc": l2})
gl = g.groupby("gene")["lfc"].agg(["median", "size"]).rename(columns={"median": "lfc21v1_median", "size": "n_guides"})
gl["orcs_1145_hit"] = gl.index.isin(orcs["1145"].index[orcs["1145"]["HIT"] == "YES"])
gl["orcs_1146_hit"] = gl.index.isin(orcs["1146"].index[orcs["1146"]["HIT"] == "YES"])
gl["in_jain_21pct_list"] = gl.index.isin(list21)
gl["in_jain_1pct_list"] = gl.index.isin(list1)
gl = gl.sort_index()
gl.to_csv(RES / "guide_lfc_gene.tsv", sep="\t")
for s in ("1145", "1146"):
    v = gl.loc[gl[f"orcs_{s}_hit"], "lfc21v1_median"]
    N[f"guide_{s}_hits_n"] = int(len(v))
    N[f"guide_{s}_hits_median_lfc"] = float(v.median())
    N[f"guide_{s}_hits_n_negative"] = int((v < 0).sum())       # depleted in 21% relative to 1%
    N[f"guide_{s}_hits_n_positive"] = int((v > 0).sum())
bg = gl.loc[~(gl["orcs_1145_hit"] | gl["orcs_1146_hit"]), "lfc21v1_median"]
N["guide_other_median_lfc"] = float(bg.median())
N["guide_other_n"] = int(len(bg))
for s in ("1145", "1146"):
    v = gl.loc[gl[f"orcs_{s}_hit"], "lfc21v1_median"]
    N[f"guide_{s}_hits_vs_other_mwu_p"] = float(stats.mannwhitneyu(v, bg, alternative="two-sided").pvalue)
for gname in ("GLRX5", "FXN", "PEX5", "VHL"):
    N[f"guide_lfc_{gname}"] = float(gl.at[gname, "lfc21v1_median"])
an["guide_lfc21v1_median"] = an["gene"].map(gl["lfc21v1_median"])
an.to_csv(RES / "anchors.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ AssayBench entries built from the records
tab = pq.read_table(DL / "assaybench" / "biogrid_train.parquet",
                    filters=[("dataset_name", "in", ["1145", "1146"])])
ab = tab.to_pylist()
N["assaybench_n_entries_total"] = int(pq.ParquetFile(DL / "assaybench" / "biogrid_train.parquet").metadata.num_rows)
assert sorted(r["dataset_name"] for r in ab) == ["1145", "1146"]
comp = []
for s, d in orcs.items():
    hits = set(d.index[d["HIT"] == "YES"])
    comp.append(("BioGRID-ORCS 2.0.19", s, N[f"orcs_{s}_label"], len(hits), len(hits & S1), len(hits & S21),
                 len(hits - S1 - S21), len(hits)))
score_rows = []
for r in sorted(ab, key=lambda x: x["dataset_name"]):
    s = r["dataset_name"]
    genes = list(r["relevance_genes"])
    hit = np.array(r["hit"], dtype=bool)
    rel = np.array(r["relevance_scores"], dtype=float)
    hs = {gg for gg, h in zip(genes, hit) if h}
    oh = set(orcs[s].index[orcs[s]["HIT"] == "YES"])
    N[f"ab_{s}_condition"] = r["condition_name"]
    N[f"ab_{s}_rationale"] = r["screen_rationale"]
    N[f"ab_{s}_source_id"] = str(r["source_id"])
    N[f"ab_{s}_n_genes"] = len(genes)
    N[f"ab_{s}_n_hits"] = int(hit.sum())
    N[f"ab_{s}_hits_shared_with_orcs"] = len(hs & oh)
    N[f"ab_{s}_hits_in_1pct_list"] = len(hs & S1)
    N[f"ab_{s}_hits_in_21pct_list"] = len(hs & S21)
    N[f"ab_{s}_n_negative_relevance"] = int((rel < 0).sum())
    N[f"ab_{s}_yearfold0"] = r["yearfold0"]
    for k in ("randomfold0", "randomfold1", "randomfold2"):
        N[f"ab_{s}_{k}"] = r[k]
    for gname in ("GLRX5", "FXN", "PEX5", "VHL"):
        N[f"ab_{s}_hit_{gname}"] = bool(gname in hs)
    comp.append(("AssayBench", s, N[f"orcs_{s}_label"], int(hit.sum()), len(hs & S1), len(hs & S21),
                 len(hs - S1 - S21), len(hs & oh)))
    # Rank genes by each of the authors' one-sided statistics and score the top 100 against the entry's labels.
    # Precision@100 is normalised by the maximum attainable (min(100, n_hits)/100), as in the benchmark card.
    gi = pd.Series(np.arange(len(genes)), index=genes)
    N[f"ab_{s}_duplicate_genes_dropped"] = int(gi.index.duplicated().sum())
    if N[f"ab_{s}_duplicate_genes_dropped"]:
        print(f"AssayBench {s}: dropping {N[f'ab_{s}_duplicate_genes_dropped']} repeated genes (first kept)", flush=True)
    gi = gi[~gi.index.duplicated()]
    inter = [gg for gg in gi.index if gg in t.index]
    for side, pc in (("21pct", "pval_1v21"), ("1pct", "pval_21v1")):
        # rank by p-value, ties broken by gene name for determinism
        order = t.loc[inter, [pc]].assign(gene=inter).sort_values([pc, "gene"])["gene"].tolist()
        top = order[:100]
        hk = np.array([hit[gi[gg]] for gg in top])
        rk = np.array([rel[gi[gg]] for gg in top])
        prec = hk.mean() / (min(100, int(hit.sum())) / 100)
        # AUROC of -log10 p for the hit labels over all genes in both sources
        sc = -np.log10(t.loc[inter, pc].to_numpy(float))
        lab = np.array([hit[gi[gg]] for gg in inter])
        rks = stats.rankdata(sc)
        npos, nneg = lab.sum(), (~lab).sum()
        auc = (rks[lab].sum() - npos * (npos + 1) / 2) / (npos * nneg)
        score_rows.append({"entry": s, "ranking": f"authors_{side}_statistic", "n_genes_scored": len(inter),
                           "precision_at_100_norm": prec, "hits_in_top100": int(hk.sum()),
                           "negative_relevance_in_top100": int((rk < 0).sum()), "auroc": auc})
        N[f"ab_{s}_rank_{side}_prec100"] = float(prec)
        N[f"ab_{s}_rank_{side}_hits_top100"] = int(hk.sum())
        N[f"ab_{s}_rank_{side}_auroc"] = float(auc)
        N[f"ab_{s}_rank_{side}_neg_top100"] = int((rk < 0).sum())
pd.DataFrame(comp, columns=["source", "screen", "label", "n_hits", "in_authors_1pct_list", "in_authors_21pct_list",
                            "in_neither_list", "overlap_with_orcs_hits"]).to_csv(RES / "composition.tsv", sep="\t",
                                                                                  index=False)
pd.DataFrame(score_rows).to_csv(RES / "benchmark_scores.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ today's live pages and the release archive
live = []
arch = (DL / "live" / "orcs_release_archive.html").read_text(errors="replace")
rels = sorted(set(re.findall(r"BIOGRID-ORCS-(\d+\.\d+\.\d+)", arch)), key=lambda v: tuple(int(x) for x in v.split(".")))
N["orcs_latest_release_listed"] = rels[-1]
live.append(("release_archive", "latest_release", rels[-1]))
for s in ("1145", "1146"):
    html = (DL / "live" / f"orcs_screen_{s}.html").read_text(errors="replace")
    txt = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))
    ver = sorted(set(re.findall(r"\?(\d+\.\d+\.\d+)", html)))
    cond = re.search(r"Condition\s*:\s*([^:]+?\(\s*\d+\s*%\s*\))", txt)
    nh = re.search(r"Number of Hits\s*:\s*(\d+)", txt)
    N[f"live_{s}_site_version"] = ",".join(ver)
    N[f"live_{s}_condition"] = cond.group(1).strip() if cond else ""
    N[f"live_{s}_n_hits"] = int(nh.group(1)) if nh else -1
    N[f"live_{s}_mentions_correction"] = bool(re.search(r"correct|errat|swap|retract", txt, re.I))
    live.append((f"screen_{s}", "site_version", N[f"live_{s}_site_version"]))
    live.append((f"screen_{s}", "condition", N[f"live_{s}_condition"]))
    live.append((f"screen_{s}", "number_of_hits", str(N[f"live_{s}_n_hits"])))
    live.append((f"screen_{s}", "mentions_correction", str(N[f"live_{s}_mentions_correction"])))
pd.DataFrame(live, columns=["page", "field", "value"]).to_csv(RES / "live_check.tsv", sep="\t", index=False)

(RES / "numbers_01.json").write_text(json.dumps(N, indent=1, sort_keys=True, default=str) + "\n")
for k in sorted(N):
    print(k, N[k])
