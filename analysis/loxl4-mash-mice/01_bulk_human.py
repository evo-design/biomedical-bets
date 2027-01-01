"""Human MASH/NAFLD liver cohorts: per-gene contrasts, raw and scaled to collagen.

Nine cohorts from GEO. For each, a primary contrast (MASH or advanced fibrosis against controls or mild disease)
and, where staging allows, an advanced-fibrosis contrast (F3-4 against F0-1). Writes one per-gene table per contrast
to DATA/loxl4-mash-mice/work/ and results/human_contrasts.tsv, results/human_panel.tsv.
"""
import gzip
from io import StringIO

import numpy as np
import pandas as pd

from common import DL, PANEL_H, RES, analyse, collapse_symbols, log2cpm, save_contrast, series_meta, series_values

G = DL / "geo"
annot = pd.read_csv(G / "Human.GRCh38.p13.annot.tsv.gz", sep="\t", usecols=["GeneID", "Symbol"], low_memory=False)
gid2sym = dict(zip(annot.GeneID.astype(str), annot.Symbol))


def ncbi_counts(gse):
    c = pd.read_csv(G / f"{gse}_raw_counts_NCBI.tsv.gz", sep="\t", index_col=0)
    c.index = c.index.astype(str)
    e = log2cpm(c)
    return collapse_symbols(e, [gid2sym.get(i) for i in e.index])


def array_expr(gse, gpl):
    v = series_values(G / f"{gse}_series_matrix.txt.gz")
    if np.nanpercentile(v.values, 99) > 30:
        print(f"[{gse}] linear scale -> log2", flush=True)
        v = np.log2(v.clip(lower=0) + 1)
    buf, on = [], False
    with gzip.open(G / f"{gpl}.annot.gz", "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("!platform_table_begin"):
                on = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if on:
                buf.append(line)
    a = pd.read_csv(StringIO("".join(buf)), sep="\t", dtype=str)
    sym = dict(zip(a["ID"].astype(str), a["Gene symbol"]))
    syms = [sym.get(str(i)) for i in v.index]
    syms = [s if isinstance(s, str) and "///" not in s else None for s in syms]
    return collapse_symbols(v, syms)


meta_rows, panel_rows = [], []


def run(cohort, contrast, expr, case, ctrl, slope_samples, independent):
    df, meta = analyse(expr, case, ctrl, "human", f"{cohort}:{contrast}", slope_samples)
    save_contrast(df, meta, f"human_{cohort}_{contrast}")
    meta_rows.append(dict(cohort=cohort, contrast=contrast, n_case=meta["n_case"], n_ctrl=meta["n_ctrl"],
                          collagen_lfc=round(meta["col_lfc"], 4), n_slope=meta["n_slope"],
                          independent=independent))
    for g in PANEL_H:
        r = dict(cohort=cohort, contrast=contrast, gene=g)
        if g in df.index:
            r.update({k: round(float(df.loc[g, k]), 4) for k in ["lfc", "z", "z_coladj", "ratio_col", "slope_col", "mean_log2"]})
        panel_rows.append(r)
    print(f"[OK] {cohort}:{contrast} case={meta['n_case']} ctrl={meta['n_ctrl']} col_lfc={meta['col_lfc']:.2f}", flush=True)


# 1. GSE135251
e = ncbi_counts("GSE135251")
m = series_meta(G / "GSE135251_series_matrix.txt.gz")
grp = m["group_in_paper"]
fib = pd.to_numeric(m["fibrosis_stage"], errors="coerce")
allS = list(m.index)
run("GSE135251", "A_NASH_vs_ctrlNAFL", e, list(m.index[grp.str.startswith("NASH")]),
    list(m.index[grp.isin(["control", "NAFL"])]), allS, False)
run("GSE135251", "B_F34_vs_F01", e, list(m.index[(grp != "control") & (fib >= 3)]),
    list(m.index[(grp != "control") & (fib <= 1)]), allS, False)

# 2. GSE126848
e = ncbi_counts("GSE126848")
m = series_meta(G / "GSE126848_series_matrix.txt.gz")
d = m["disease"]
run("GSE126848", "A_NASH_vs_healthyObese", e, list(m.index[d == "NASH"]),
    list(m.index[d.isin(["healthy", "obese"])]), list(m.index), False)

# 3. GSE130970
e = ncbi_counts("GSE130970")
m = series_meta(G / "GSE130970_series_matrix.txt.gz")
nas = pd.to_numeric(m["nafld_activity_score"], errors="coerce")
fib = pd.to_numeric(m["fibrosis_stage"], errors="coerce")
allS = list(m.index)
run("GSE130970", "A_NAS4orF2_vs_NAS2F0", e, list(m.index[(nas >= 4) | (fib >= 2)]),
    list(m.index[(nas <= 2) & (fib == 0)]), allS, False)
run("GSE130970", "B_F34_vs_F01", e, list(m.index[fib >= 3]), list(m.index[fib <= 1]), allS, False)

# 4. GSE167523
e = ncbi_counts("GSE167523")
m = series_meta(G / "GSE167523_series_matrix.txt.gz")
d = m["disease_subtype"]
run("GSE167523", "A_NASH_vs_NAFL", e, list(m.index[d == "NASH"]), list(m.index[d == "NAFL"]), list(m.index), False)

# 5. GSE48452 (Affymetrix HuGene 1.1 ST; samples taken before bariatric surgery)
e = array_expr("GSE48452", "GPL11532")
m = series_meta(G / "GSE48452_series_matrix.txt.gz")
pre = ~m["bariatric_surgery"].astype(str).str.contains("after")
g = m["group"]
run("GSE48452", "A_NASH_vs_ctrlObese", e, list(m.index[pre & (g == "Nash")]),
    list(m.index[pre & g.isin(["Control", "Healthy obese"])]), list(m.index[pre]), False)

# 6. GSE193066 (GCT of 164 biopsies; first biopsy of each patient)
gct = pd.read_csv(G / "GSE193066_NAFLD.HUn164.gct.gz", sep="\t", skiprows=2)
gct = gct.drop(columns=["gene_id"]).set_index("gene_name")
q99 = np.nanpercentile(gct.values, 99)
e = (np.log2(gct.clip(lower=0) + 1) if q99 > 30 else gct).groupby(level=0).mean()
m = series_meta(G / "GSE193066_series_matrix.txt.gz").set_index("title")
m1 = m[m["biopsy"].astype(str).str.contains("1st")]
fib = pd.to_numeric(m1["fibrosis_stage"], errors="coerce")
run("GSE193066", "B_F2plus_vs_F01", e, list(m1.index[fib >= 2]), list(m1.index[fib <= 1]), list(m1.index), False)

# 7. GSE162694
e = ncbi_counts("GSE162694")
m = series_meta(G / "GSE162694_series_matrix.txt.gz")
fs = m["fibrosis_stage"]
fib = pd.to_numeric(fs, errors="coerce")
allS = list(m.index)
run("GSE162694", "A_F2plus_vs_normal", e, list(m.index[fib >= 2]), list(m.index[fs.str.contains("normal")]), allS, True)
run("GSE162694", "B_F34_vs_F01", e, list(m.index[fib >= 3]), list(m.index[fib <= 1]), allS, True)

# 8. GSE213621 (author FPKM)
f = pd.read_csv(G / "GSE213621_FPKMs_allsamples.txt.gz", sep="\t", index_col=0)
f.columns = [c.replace("Sample_", "") for c in f.columns]
e = np.log2(f.clip(lower=0) + 1).groupby(level=0).mean()
m = series_meta(G / "GSE213621_series_matrix.txt.gz")
m["sid"] = m["title"].str.replace("human liver sample ", "", regex=False)
m = m.set_index("sid")
st = m["fibrotic_stage"]
allS = [s for s in m.index if s in e.columns]
print(f"[GSE213621] matched {len(allS)}/{len(m)} samples", flush=True)
run("GSE213621", "A_F34_vs_control", e, list(m.index[st == "F3F4"]), list(m.index[st == "Control"]), allS, True)
run("GSE213621", "B_F34_vs_F01", e, list(m.index[st == "F3F4"]), list(m.index[st == "F0F1"]), allS, True)

# 9. GSE49541 (Affymetrix U133 Plus 2; advanced against mild fibrosis)
e = array_expr("GSE49541", "GPL570")
m = series_meta(G / "GSE49541_series_matrix.txt.gz")
st = m["stage"]
run("GSE49541", "B_advanced_vs_mild", e, list(m.index[st.str.startswith("advanced")]),
    list(m.index[st.str.startswith("mild")]), list(m.index), True)

pd.DataFrame(meta_rows).to_csv(RES / "human_contrasts.tsv", sep="\t", index=False)
pd.DataFrame(panel_rows).to_csv(RES / "human_panel.tsv", sep="\t", index=False)
print("done", flush=True)
