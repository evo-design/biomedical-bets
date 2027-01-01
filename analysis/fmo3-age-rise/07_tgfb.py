"""TGF-beta and FMO3 (and FMO2) RNA in cultured human lung fibroblasts, across six public GEO datasets.

    python3 analysis/fmo3-age-rise/07_tgfb.py

GSE273882: kallisto transcript abundances of six fibroblast lines (three control donors, Male24, Male53, and Male71, and
three from idiopathic pulmonary fibrosis, IPF24, IPF35, and IPF66), untreated or TGF-beta1, three libraries per arm.
Transcripts are mapped to genes with GENCODE v44 and summed (TPM); each line's ratio is the mean treated TPM over the
mean untreated TPM, also with counts per million and median-of-ratios size factors. Two further pairs labeled by culture
medium (H and D) rather than donor are reported separately and not counted.
Replication: GSE130983 (five donors, baseline vs TGF-beta, counts), GSE136534 (three donors, DMSO vs TGF-beta, RPKM),
GSE97829 (MRC-5 cells, three control vs three TGF-beta libraries, counts), GSE178518 (one donor, vehicle vs TGF-beta,
counts), and GSE129164 (five control and five IPF lines, unstimulated vs TGF-beta1 24 h, Affymetrix HTA 2.0 log2
signal). Counts become counts per million; a comparison counts as a fall when the treated value is below the control.

Writes results/tgfb_comparisons.tsv (one row per comparison and gene) and results/tgfb_gse273882_libraries.tsv.
"""
import gzip
import io
import re
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
R.mkdir(exist_ok=True)
G = DATA / "fmo3-age-rise" / "dl" / "geo"
GTF = DATA / "fmo3-age-rise" / "dl" / "gencode" / "gencode.v44.annotation.gtf.gz"
GENES = ["FMO3", "FMO2", "FMO1", "ACTA2", "SERPINE1", "COL1A1"]
ENS = {"FMO3": "ENSG00000007933", "FMO2": "ENSG00000094963", "FMO1": "ENSG00000010932", "ACTA2": "ENSG00000107796",
       "SERPINE1": "ENSG00000106366", "COL1A1": "ENSG00000108821"}
rows = []

# ---------------- GSE273882 ----------------
t2g = {}
with gzip.open(GTF, "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        p = line.split("\t", 8)
        if p[2] != "transcript":
            continue
        t2g[re.search(r'transcript_id "([^"]+)"', p[8]).group(1).split(".")[0]] = \
            re.search(r'gene_name "([^"]+)"', p[8]).group(1)
tpm, cnt = {}, {}
with tarfile.open(G / "GSE273882_RAW.tar") as tf:
    for m in sorted(tf.getmembers(), key=lambda m: m.name):
        sample = re.sub(r"^GSM\d+_abundance_", "", m.name).replace(".tsv.gz", "")
        df = pd.read_csv(io.BytesIO(gzip.decompress(tf.extractfile(m).read())), sep="\t")
        df["gene"] = df.target_id.str.split(".").str[0].map(t2g).fillna("UNMAPPED")
        tpm[sample] = df.groupby("gene").tpm.sum()
        cnt[sample] = df.groupby("gene").est_counts.sum()
tpm, cnt = pd.DataFrame(tpm).fillna(0), pd.DataFrame(cnt).fillna(0)
c2 = cnt.drop(index="UNMAPPED", errors="ignore")
cpm = c2 / c2.sum() * 1e6
expr = c2[(c2 >= 10).all(axis=1)]
lg = np.log(expr)
mor = c2 / np.exp(lg.sub(lg.mean(axis=1), axis=0).median())
meta = pd.DataFrame({"sample": tpm.columns})
meta["line"] = meta["sample"].str.extract(r"^(.+?)-(?:UT|TGFb)_")[0]
meta["treat"] = meta["sample"].str.extract(r"-(UT|TGFb)_")[0]
lib = tpm.loc[GENES].T.join(meta.set_index("sample"))
lib.reset_index(names="sample").sort_values("sample").to_csv(R / "tgfb_gse273882_libraries.tsv", sep="\t", index=False,
                                                              float_format="%.6g")
for line, d in meta.groupby("line"):
    ut, tg = d[d.treat == "UT"]["sample"].tolist(), d[d.treat == "TGFb"]["sample"].tolist()
    kind = "medium" if line in ("H", "D") else ("IPF" if line.startswith("IPF") else "control")
    for g in GENES:
        a, b = tpm.loc[g, ut], tpm.loc[g, tg]
        rows.append(dict(dataset="GSE273882", comparison=line, kind=kind, gene=g, unit="TPM", n_ctrl=len(ut),
                         n_trt=len(tg), ctrl=a.mean(), trt=b.mean(), ratio=b.mean() / a.mean(),
                         log2fc=np.log2(b.mean() / a.mean()), separated=bool(b.max() < a.min()),
                         ratio_cpm=cpm.loc[g, tg].mean() / cpm.loc[g, ut].mean(),
                         ratio_mor=mor.loc[g, tg].mean() / mor.loc[g, ut].mean()))


def add(ds, comp, kind, ctrl, trt, expr, unit):
    for g in GENES:
        if g not in expr.index:
            continue
        a, b = float(expr.loc[g, ctrl].mean()), float(expr.loc[g, trt].mean())
        rows.append(dict(dataset=ds, comparison=comp, kind=kind, gene=g, unit=unit, n_ctrl=len(ctrl), n_trt=len(trt),
                         ctrl=a, trt=b, ratio=b / a if a > 0 else np.nan, log2fc=np.log2(b / a) if a > 0 and b > 0 else
                         np.nan))


inv = {v: k for k, v in ENS.items()}
# GSE130983: five donors, baseline vs TGF-beta (featureCounts, Ensembl IDs)
x = pd.read_csv(G / "GSE130983_Counts_Human_Stim.txt.gz", sep="\t", index_col=0)
x = x[[c for c in x.columns if c.startswith(("LONZA", "NHLF"))]].apply(pd.to_numeric)
c = (x / x.sum() * 1e6).loc[[e for e in ENS.values() if e in x.index]].rename(index=inv)
for donor in ["LONZA_NHLF1", "LONZA_NHLF2", "LONZA_NHLF3", "NHLF_014", "NHLF_C018"]:
    add("GSE130983", donor, "control", [k for k in c.columns if k.startswith(donor) and "BSL" in k],
        [k for k in c.columns if k.startswith(donor) and "TGFB" in k], c, "CPM")
# GSE136534: three donors, DMSO vs TGF-beta (RPKM)
x = pd.read_csv(G / "GSE136534_TGFbeta_vs_pracinostat_RPKMs.txt.gz", sep="\t").drop_duplicates("GeneName") \
    .set_index("GeneName")
for donor in ["292", "293", "329"]:
    add("GSE136534", donor, "control", [f"{donor}_DMSO_rpkm"], [f"{donor}_TGFB_rpkm"], x, "RPKM")
# GSE97829: MRC-5 cells, three control vs three TGF-beta libraries (gene-symbol counts)
x = pd.read_csv(G / "GSE97829_tablecounts.txt.gz", sep="\t", index_col=0).groupby(level=0).sum()
add("GSE97829", "MRC-5", "control", ["Control_rep1", "Control_rep2", "Control_rep3"], ["TGF_rep1", "TGF_rep2", "TGF_rep3"],
    x / x.sum() * 1e6, "CPM")
# GSE178518: one donor, vehicle A + medium (MS7_1-3) vs vehicle A + TGF-beta (MS7_4-6)
x = pd.read_csv(G / "GSE178518_raw_data.txt.gz", sep="\t", index_col=0)
c = (x / x.sum() * 1e6).loc[[e for e in ENS.values() if e in x.index]].rename(index=inv)
add("GSE178518", "donor", "control", ["MS7_1", "MS7_2", "MS7_3"], ["MS7_4", "MS7_5", "MS7_6"], c, "CPM")
# GSE129164: Affymetrix HTA 2.0 (GPL17586) transcript clusters, log2 signal; five control and five IPF lines
P = {"TC01001486.hg.1": "FMO3", "TC01001488.hg.1": "FMO2", "TC01001489.hg.1": "FMO1", "TC07000643.hg.1": "SERPINE1",
     "TC10001498.hg.1": "ACTA2", "TC17001682.hg.1": "COL1A1"}
titles, vals, inside = None, {}, False
with gzip.open(G / "GSE129164_series_matrix.txt.gz", "rt") as fh:
    for line in fh:
        if line.startswith("!Sample_title"):
            titles = [t.strip('"') for t in line.rstrip("\n").split("\t")[1:]]
        elif line.startswith("!series_matrix_table_begin"):
            inside = True
            next(fh)
        elif line.startswith("!series_matrix_table_end"):
            break
        elif inside:
            p = line.rstrip("\n").split("\t")
            if p[0].strip('"') in P:
                vals[P[p[0].strip('"')]] = [float(v) for v in p[1:]]
x = pd.DataFrame(vals, index=titles).T
for i in range(0, len(titles), 2):
    ns, tg = titles[i], titles[i + 1]
    assert "NS" in ns and "TGF" in tg, (ns, tg)
    name = ns.replace(" NS", "")
    for g in x.index:
        lf = x.loc[g, tg] - x.loc[g, ns]
        rows.append(dict(dataset="GSE129164", comparison=name, kind="IPF" if "IPF" in name.upper() else "control",
                         gene=g, unit="log2 signal", n_ctrl=1, n_trt=1, ctrl=x.loc[g, ns], trt=x.loc[g, tg],
                         ratio=2 ** lf, log2fc=lf))

T = pd.DataFrame(rows)
T.to_csv(R / "tgfb_comparisons.tsv", sep="\t", index=False, float_format="%.6g")
w = T[T.kind != "medium"].pivot_table(index=["dataset", "comparison"], columns="gene", values="log2fc")
print(w.round(2).to_string())
print("FMO3 down", int((w.FMO3 < 0).sum()), "of", int(w.FMO3.notna().sum()), "| FMO2 down", int((w.FMO2 < 0).sum()), "of",
      int(w.FMO2.notna().sum()), "| ACTA2 and SERPINE1 up", int(((w.ACTA2 > 0) & (w.SERPINE1 > 0)).sum()))
print(T[(T.kind == "medium") & (T.gene == "FMO3")][["comparison", "ratio"]].to_string())
