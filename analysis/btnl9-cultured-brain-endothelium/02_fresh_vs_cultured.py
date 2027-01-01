"""Fresh versus cultured human brain endothelial cell RNA, from two independent studies.

Fresh: Zhang et al. 2016 (GSE73721), endothelial cells immunopanned directly from surgical human cortex, two donors
(47 and 13 years old), FPKM. Cultured: GSE97575, primary human brain microvascular endothelial cells (HBMEC, one
sample) and two human stem-cell-derived brain microvascular endothelial-like samples (D-BMEC1 and UM-BMEC), FPKM from
rpkmforgenes (highest value over a gene's RefSeq transcripts).

For genes expressed in fresh endothelium (mean FPKM of the two donors at least 10), the change in culture is
log2(HBMEC + 1) - log2(fresh + 1); "lost" means a change of -2 or less (at least 4-fold lower). BTNL9 is placed in this
distribution, and the three marker panels (common.PANELS) are counted the same way.

    python3 analysis/btnl9-cultured-brain-endothelium/02_fresh_vs_cultured.py
"""
import gzip
import io
import re

import numpy as np
import pandas as pd

from common import CONTROLS, GENE, IN, PANELS, log, write

MIN_FRESH = 10.0
LOST_LFC = -2.0  # "lost": at least 4-fold lower in culture
G = IN / "geo"

raw = gzip.open(G / "GSE73721_Human_and_mouse_table.csv.gz").read().decode().replace("\r\n", "\n").replace("\r", "\n")
z = pd.read_csv(io.StringIO(raw))
endo = [c for c in z.columns if "endo" in c]
ctx = [c for c in z.columns if "whole cortex" in c]
assert endo == ["47 yo ctx endo", "13yo ctx endo"], endo
log("fresh endothelial columns", endo, "whole cortex", ctx, "genes", len(z))
z["sym"] = z.Gene.astype(str).str.upper()
z = z.groupby("sym")[endo + ctx].mean()

cult = []
for f, name in [("GSM2572306_HBMEC.txt.gz", "HBMEC"), ("GSM2572302_D-BMEC1.txt.gz", "D_BMEC1"),
                ("GSM2572305_UM-BMEC.txt.gz", "UM_BMEC")]:
    t = pd.read_csv(G / f, sep="\t", header=None, comment="#").iloc[:, :3]
    t.columns = ["sym", "transcript", "fpkm"]
    t["fpkm"] = pd.to_numeric(t.fpkm, errors="coerce")
    cult.append(t.groupby("sym").fpkm.max().rename(name))
c = pd.concat(cult, axis=1)
m = z.join(c, how="inner")
m["fresh"] = m[endo].mean(axis=1)
m["lfc"] = np.log2(m.HBMEC + 1) - np.log2(m.fresh + 1)
log("genes in both tables", len(m))

ex = m[m.fresh >= MIN_FRESH].copy()
ex["lost"] = ex.lfc <= LOST_LFC
out = ex.reset_index().rename(columns={"index": "gene", "sym": "gene"})
out = out.rename(columns={endo[0]: "fresh_47y", endo[1]: "fresh_13y"})
write(out[["gene", "fresh_47y", "fresh_13y", "fresh", "HBMEC", "D_BMEC1", "UM_BMEC", "lfc", "lost"]],
      "fresh_vs_cultured_expressed.tsv")

g = m.loc[GENE]
pct = float((ex.lfc < g.lfc).mean())
ages = [int(re.match(r"(\d+)\s?yo", c).group(1)) for c in endo]
summary = dict(n_genes_joined=len(m), n_fresh_donors=len(endo), fresh_age_1=ages[0], fresh_age_2=ages[1],
               n_stem_cell_samples=int(c.drop(columns="HBMEC").shape[1]), lost_fold=int(2 ** -LOST_LFC),
               min_fresh_fpkm=MIN_FRESH, n_expressed=len(ex), n_lost=int(ex.lost.sum()),
               frac_lost=float(ex.lost.mean()), btnl9_fresh_47y=float(g[endo[0]]), btnl9_fresh_13y=float(g[endo[1]]),
               btnl9_fresh_mean=float(g.fresh), btnl9_hbmec=float(g.HBMEC), btnl9_d_bmec1=float(g.D_BMEC1),
               btnl9_um_bmec=float(g.UM_BMEC), btnl9_lfc=float(g.lfc), btnl9_fold_drop=float(2 ** -g.lfc),
               btnl9_pct_below=pct, btnl9_cortex_min=float(g[ctx].min()), btnl9_cortex_max=float(g[ctx].max()))
write(pd.DataFrame([summary]), "fresh_vs_cultured_summary.tsv")
log(pd.Series(summary).to_string())

rows = []
for name, genes in list(PANELS.items()) + [("control", CONTROLS)]:
    for gg in genes:
        if gg not in m.index:
            rows.append(dict(panel=name, gene=gg, in_table=False))
            continue
        x = m.loc[gg]
        rows.append(dict(panel=name, gene=gg, in_table=True, fresh=float(x.fresh), HBMEC=float(x.HBMEC),
                         lfc=float(x.lfc), expressed=bool(x.fresh >= MIN_FRESH),
                         lost=bool(x.fresh >= MIN_FRESH and x.lfc <= LOST_LFC)))
panel = pd.DataFrame(rows)
write(panel, "fresh_vs_cultured_panels.tsv")
for name, df in panel.groupby("panel", sort=False):
    d = df[df.in_table & (df.expressed == True)]  # noqa: E712
    log(f"RNA panel {name}: expressed {len(d)}; lost {int(d.lost.sum())}", d[d.lost == True].gene.tolist())  # noqa: E712
