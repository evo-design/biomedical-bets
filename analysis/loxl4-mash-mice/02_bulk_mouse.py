"""Mouse MASH and fibrosis models: the same per-gene metrics as in the human cohorts.

Seven models rebuilt from GEO sample-level files (two GAN-diet studies, CDAHFD, MCD, HFHS in CC042 mice, CCl4 with
or without Western diet, and a diet NASH model), plus the DESeq2 results of the mouse models of Vacca et al. 2024 (BioStudies
S-BSST1361), which give fold changes but no per-sample values (so no slope). Writes per-gene tables to
DATA/loxl4-mash-mice/work/ and results/mouse_contrasts.tsv, results/mouse_panel.tsv, results/vacca_models.tsv,
results/vacca_panel.tsv.
"""
import numpy as np
import pandas as pd

from common import COLLAGEN, DL, GZ, INT, PANEL_M, RES, analyse, collapse_symbols, log2cpm, save_contrast, series_meta

M = DL / "mouse"

# Ensembl -> symbol from the GEO tables that carry both
f = pd.read_csv(M / "GSE120977_Gene-fpkm-table.txt.gz", sep="\t", usecols=["gene", "gene_name"])
ens2sym = dict(zip(f.gene.str.split(".").str[0], f.gene_name))
f2 = pd.read_csv(M / "GSE156918_raw_gene_counts_matrix.txt.gz", sep="\t", usecols=["Gene", "Symbol"])
for a, b in zip(f2.Gene, f2.Symbol):
    ens2sym.setdefault(a, b)

meta_rows, panel_rows = [], []


def panel(df, model):
    for g in PANEL_M:
        r = dict(model=model, gene=g)
        if g in df.index:
            r.update({k: round(float(df.loc[g, k]), 4) for k in df.columns})
        panel_rows.append(r)


def run(model, expr, case, ctrl, slope_samples, note):
    df, meta = analyse(expr, case, ctrl, "mouse", model, slope_samples)
    save_contrast(df, meta, f"mouse_{model}")
    meta_rows.append(dict(model=model, n_case=meta["n_case"], n_ctrl=meta["n_ctrl"],
                          collagen_lfc=round(meta["col_lfc"], 4), note=note))
    panel(df, model)
    print(f"[OK] {model} case={meta['n_case']} ctrl={meta['n_ctrl']} col_lfc={meta['col_lfc']:.2f}", flush=True)


def lib_map(series):
    m = series_meta(M / series)
    m["lib"] = m["description"].str.replace("Library name:", "", regex=False).str.strip()
    return m.set_index("lib")


# GAN diet, study 1 (GSE301751): vehicle-treated DIO-MASH against chow, 12 and 24 weeks pooled
c = pd.read_csv(M / "GSE301751_counts.txt.gz", sep="\t", index_col=0)
c.columns = [str(x) for x in c.columns]
e = collapse_symbols(log2cpm(c), [ens2sym.get(i) for i in c.index])
m = lib_map("GSE301751_series_matrix.txt.gz")
veh = list(m.index[m["treatment"] == "DIO-MASH Vehicle"])
chow = list(m.index[m["treatment"] == "Chow Vehicle"])
run("GAN1_GSE301751", e, veh, chow, veh + chow, "GAN diet vehicle vs chow vehicle, 12 and 24 weeks pooled")

# GAN diet, study 2 (GSE310507)
c = pd.read_csv(M / "GSE310507_counts.txt.gz", sep="\t", index_col=0)
c.columns = [str(x) for x in c.columns]
e = collapse_symbols(log2cpm(c), [ens2sym.get(i) for i in c.index])
m = lib_map("GSE310507_series_matrix.txt.gz")
veh = list(m.index[m["treatment"] == "Vehicle"])
chow = list(m.index[m["treatment"] == "Lean chow vehicle"])
run("GAN2_GSE310507", e, veh, chow, veh + chow, "GAN diet vehicle vs lean chow vehicle")

# CDAHFD (GSE120977; FPKM, wild-type mice only)
f = pd.read_csv(M / "GSE120977_Gene-fpkm-table.txt.gz", sep="\t")
e = np.log2(f.set_index("gene_name").filter(regex="^(HF|ND)").clip(lower=0) + 1).groupby(level=0).mean()
run("CDAHFD_GSE120977", e, [x for x in e.columns if x.startswith("HFWT")], [x for x in e.columns if x.startswith("NDWT")],
    [x for x in e.columns if "WT" in x], "wild-type CDAHFD vs normal diet")

# MCD (GSE156918; Cre control mice only)
f = pd.read_csv(M / "GSE156918_raw_gene_counts_matrix.txt.gz", sep="\t")
cc = f.set_index("Gene").drop(columns=["Symbol"])
e = collapse_symbols(log2cpm(cc), [ens2sym.get(i) for i in cc.index])
run("MCD_GSE156918", e, [x for x in e.columns if x.startswith("Cre MCD")], [x for x in e.columns if x.startswith("Cre Chow")],
    [x for x in e.columns if x.startswith("Cre")], "Cre control mice, MCD vs chow")

# HFHS in CC042 mice (GSE275176)
f = pd.read_csv(M / "GSE275176_tRNAseq_CC042_M-F_20-40-60wks_gene-counts.txt.gz", sep="\t")
f = f.drop(columns=[f.columns[0]]).set_index("Sample name")
e = log2cpm(f).groupby(level=0).mean()
run("HFHS_GSE275176", e, [x for x in e.columns if "HFHS" in x], [x for x in e.columns if "Control" in x],
    list(e.columns), "HF/HS vs control diet, both sexes, 20 to 60 weeks")

# CCl4 with or without Western diet (GSE99010; pooled livers, normalized expression). Cases are the four CCl4 livers
# (Western or normal diet, 12 and 24 weeks), because the Western diet plus CCl4 group alone has two pooled samples,
# below the three cases analyse() requires; controls are the normal diet plus oil livers. As in the human cohorts, the
# slope uses every non-tumor sample of the study.
f = pd.read_csv(M / "GSE99010_normalized_expression.txt.gz", sep="\t", index_col=0)
q99 = np.nanpercentile(f.values, 99)
e = (np.log2(f.clip(lower=0) + 1) if q99 > 30 else f).groupby(level=0).mean()
nonT = [x for x in e.columns if "HCC" not in x]
run("WDCCl4_GSE99010", e, ["WD_CCl4_12wk", "WD_CCl4_24wk", "ND_CCl4_12wk", "ND_CCl4_24wk"], ["ND_oil_12wk", "ND_oil_24wk"],
    nonT, "pooled livers, CCl4 with or without Western diet vs normal diet with oil")

# Diet NASH (GSE119340; AMLN diet, Research Diets D09100301, against chow; DESeq2-normalized counts, 3 vs 3)
f = pd.read_csv(M / "GSE119340_DESeq2_NASH_RNA_seq.csv.gz", index_col=0)
e = np.log2(f[["chow1", "chow2", "chow3", "nash1", "nash2", "nash3"]].clip(lower=0) + 1).groupby(level=0).mean()
run("dietNASH_GSE119340", e, ["nash1", "nash2", "nash3"], ["chow1", "chow2", "chow3"], list(e.columns), "3 vs 3")

pd.DataFrame(meta_rows).to_csv(RES / "mouse_contrasts.tsv", sep="\t", index=False)
pd.DataFrame(panel_rows).to_csv(RES / "mouse_panel.tsv", sep="\t", index=False)

# Vacca et al. 2024 mouse models: fold changes and Wald statistics from the DESeq2 table
v = pd.read_csv(DL / "vacca" / "Mouse_DEGs.csv", index_col=0, low_memory=False)
sym = v["ENSGENEID"].map(ens2sym)
models = sorted(c.replace("log2FoldChange_", "") for c in v.columns if c.startswith("log2FoldChange_"))
vrows, vpanel = [], []
for mdl in models:
    lfc = pd.Series(v[f"log2FoldChange_{mdl}"].values, index=sym.values)
    st = pd.Series(v[f"stat_{mdl}"].values, index=sym.values)
    padj = pd.Series(v[f"padj_{mdl}"].values, index=sym.values) if f"padj_{mdl}" in v.columns else None
    keep = lfc.index.notna()
    lfc = lfc[keep].groupby(level=0).mean()
    st = st[keep].groupby(level=0).mean()
    col = float(lfc.reindex(COLLAGEN["mouse"]).mean())
    df = pd.DataFrame({"lfc": lfc, "z": st.reindex(lfc.index)})
    if padj is not None:
        df["padj"] = padj[keep].groupby(level=0).min().reindex(lfc.index)
    df["ratio_col"] = df["lfc"] / col
    df.index.name = "gene"
    df.to_csv(INT / f"vacca_{mdl}.tsv.gz", sep="\t", float_format="%.6g", compression=GZ)
    vrows.append(dict(model=mdl, collagen_lfc=round(col, 4), fibrotic=col >= 1.0))
    for g in PANEL_M:
        r = dict(model=mdl, gene=g)
        if g in df.index:
            r.update({k: (round(float(df.loc[g, k]), 4) if pd.notna(df.loc[g, k]) else np.nan) for k in df.columns})
        vpanel.append(r)
pd.DataFrame(vrows).to_csv(RES / "vacca_models.tsv", sep="\t", index=False)
pd.DataFrame(vpanel).to_csv(RES / "vacca_panel.tsv", sep="\t", index=False)
print(f"Vacca models: {len(models)}; fibrotic (collagen lfc >= 1): {sum(r['fibrotic'] for r in vrows)}", flush=True)
print("done", flush=True)
