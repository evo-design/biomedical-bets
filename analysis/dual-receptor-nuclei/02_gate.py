"""How well does a DRD1 + DRD2 co-detection gate pick out the annotated D1/D2 hybrid spiny-neuron class?

GSE225158 (author labels): RXFP1 detection in hybrids and its purity; among spiny-neuron nuclei (celltype1 MSNs) with
at least one DRD1 and one DRD2 count ("dual"), the share labelled D1/D2-Hybrid (celltype2), per case and by UMI
quartile; the share of hybrids that pass the gate; RXFP1 and CASZ1 detection by gate group.
GSE293075 (author SPN singlets, no hybrid label): RXFP1 and CASZ1 detection in dual, D1-only and D2-only nuclei, by
region and sample.
GSE161045 (no labels): the same in spiny-like nuclei (300 to 6,500 genes, under 10% mitochondrial counts, a PPP1R1B,
PDE10A or RGS9 count and a GAD1, GAD2 or SLC32A1 count).
A gene is detected in a nucleus when it has at least one count.
The GSE225158 obs column "Case" is the donor number: its samples are C-<n> (caudate) and P-<n> (putamen), 22 samples
from 12 donors.
Outputs: results/gse225158_dual_labels.tsv, results/gse225158_cases.tsv (per donor),
results/gse225158_quartiles.tsv, results/gate_groups.tsv (all three datasets), results/gse293075_samples.tsv,
results/summary.tsv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
R.mkdir(exist_ok=True)
W = DATA / "dual-receptor-nuclei" / "work"
summ = {}
groups = []


def grp(ds, name, x, depth):
    groups.append(dict(dataset=ds, group=name, n=len(x), rxfp1_pos=int((x.RXFP1 > 0).sum()), rxfp1_frac=(x.RXFP1 > 0).mean(),
                       casz1_pos=int((x.CASZ1 > 0).sum()), casz1_frac=(x.CASZ1 > 0).mean(), median_depth=float(x[depth].median())))


# ---------------------------------------------------------------- GSE225158
d = pd.read_csv(W / "cells_GSE225158.tsv.gz", sep="\t", low_memory=False)
H = d.celltype2 == "D1/D2-Hybrid"
Rx = d.RXFP1 > 0
msn = d.celltype1 == "MSNs"
D = (d.DRD1 > 0) & (d.DRD2 > 0)
summ.update(gse225158_nuclei=len(d), gse225158_msn=int(msn.sum()), hybrids=int(H.sum()), hybrids_rxfp1=int((H & Rx).sum()),
            rxfp1_pos=int(Rx.sum()), rxfp1_pos_msn=int((msn & Rx).sum()), rxfp1_pos_nonmsn=int((~msn & Rx).sum()),
            rxfp1_pos_oligo=int((Rx & (d.celltype1 == "Oligos")).sum()),
            dual_msn=int((msn & D).sum()), dual_msn_hybrid=int((msn & D & H).sum()),
            dual_all=int(D.sum()), dual_all_hybrid=int((D & H).sum()),
            hybrids_pass_gate=int((H & D).sum()), hybrids_drd1=int((H & (d.DRD1 > 0)).sum()), hybrids_drd2=int((H & (d.DRD2 > 0)).sum()),
            hybrids_casz1=int((H & (d.CASZ1 > 0)).sum()),
            hybrids_d1_only=int((H & (d.DRD1 > 0) & (d.DRD2 == 0)).sum()),
            hybrids_d2_only=int((H & (d.DRD1 == 0) & (d.DRD2 > 0)).sum()),
            hybrids_neither=int((H & (d.DRD1 == 0) & (d.DRD2 == 0)).sum()))
print({k: v for k, v in summ.items()}, flush=True)
for name, sub in [("D1-only", msn & (d.DRD1 > 0) & (d.DRD2 == 0)), ("D2-only", msn & (d.DRD1 == 0) & (d.DRD2 > 0)),
                  ("dual", msn & D), ("hybrid label", H), ("other spiny", msn & ~H)]:
    grp("GSE225158", name, d[sub], "nCount_RNA")
lab = d[msn & D].celltype2.value_counts().rename_axis("celltype2").reset_index(name="n")
lab["frac"] = lab.n / lab.n.sum()
lab.to_csv(R / "gse225158_dual_labels.tsv", sep="\t", index=False, float_format="%.6g")
print(lab.to_string(), flush=True)
m = d[msn].copy()
m["dual"] = (m.DRD1 > 0) & (m.DRD2 > 0)
m["hyb"] = m.celltype2 == "D1/D2-Hybrid"
m["q"] = pd.qcut(m.nCount_RNA, 4, labels=False) + 1
q = m[m.dual].groupby("q").agg(n=("hyb", "size"), hybrid=("hyb", "sum"), frac=("hyb", "mean"))
q["median_umi"] = m[m.dual].groupby("q").nCount_RNA.median()
q2 = m.groupby("q").agg(n_msn=("dual", "size"), dual_frac=("dual", "mean"))
q = q.join(q2)
q.index.name = "umi_quartile"
q.to_csv(R / "gse225158_quartiles.tsv", sep="\t", float_format="%.6g")
print(q.to_string(), flush=True)
pc = m[m.dual].groupby("Case").agg(n=("hyb", "size"), hybrid=("hyb", "sum"), frac=("hyb", "mean"))
pc.to_csv(R / "gse225158_cases.tsv", sep="\t", float_format="%.6g")
summ.update(cases=len(pc), case_frac_max=float(pc.frac.max()), case_frac_min=float(pc.frac.min()))
print(pc.to_string(), flush=True)

# ---------------------------------------------------------------- GSE293075
b = pd.read_csv(W / "cells_GSE293075.tsv.gz", sep="\t", low_memory=False)
spn = b[(b.newannot == "SPN") & (b.doublet_status == "Singlet")].copy()
dual = spn[(spn.DRD1 > 0) & (spn.DRD2 > 0)]
summ.update(gse293075_spn=len(spn), gse293075_dual=len(dual), gse293075_dual_rxfp1=int((dual.RXFP1 > 0).sum()))
for name, sub in [("D1-only", spn[(spn.DRD1 > 0) & (spn.DRD2 == 0)]), ("D2-only", spn[(spn.DRD1 == 0) & (spn.DRD2 > 0)]),
                  ("dual", dual)]:
    grp("GSE293075", name, sub, "nCount_RNA")
for reg, s in dual.groupby("Brain_Region"):
    summ[f"gse293075_dual_{reg}"] = len(s)
    summ[f"gse293075_dual_rxfp1_{reg}"] = int((s.RXFP1 > 0).sum())
ps = spn.assign(dual=(spn.DRD1 > 0) & (spn.DRD2 > 0), dr=(spn.DRD1 > 0) & (spn.DRD2 > 0) & (spn.RXFP1 > 0)).groupby("orig.ident").agg(
    n=("dual", "size"), dual=("dual", "sum"), dual_rxfp1=("dr", "sum"), region=("Brain_Region", "first"))
ps["frac"] = ps.dual_rxfp1 / ps.dual
ps.to_csv(R / "gse293075_samples.tsv", sep="\t", float_format="%.6g")
summ.update(gse293075_samples=len(ps), gse293075_sample_frac_min=float(ps.frac.min()), gse293075_sample_frac_max=float(ps.frac.max()))
print(ps.to_string(), flush=True)

# ---------------------------------------------------------------- GSE161045
c = pd.read_csv(W / "cells_GSE161045.tsv.gz", sep="\t", low_memory=False)
el = c[(c.ngenes >= 300) & (c.ngenes <= 6500) & (c.mito < 0.10)]
sp = el[((el.PPP1R1B > 0) | (el.PDE10A > 0) | (el.RGS9 > 0)) & ((el.GAD1 > 0) | (el.GAD2 > 0) | (el.SLC32A1 > 0))]
dd = sp[(sp.DRD1 > 0) & (sp.DRD2 > 0)]
summ.update(gse161045_eligible=len(el), gse161045_spiny=len(sp), gse161045_dual=len(dd), gse161045_dual_rxfp1=int((dd.RXFP1 > 0).sum()))
for name, sub in [("D1-only", sp[(sp.DRD1 > 0) & (sp.DRD2 == 0)]), ("D2-only", sp[(sp.DRD1 == 0) & (sp.DRD2 > 0)]), ("dual", dd)]:
    grp("GSE161045", name, sub, "total")

g = pd.DataFrame(groups)
g.to_csv(R / "gate_groups.tsv", sep="\t", index=False, float_format="%.6g")
print(g.to_string(), flush=True)
pd.Series(summ).to_csv(R / "summary.tsv", sep="\t", header=["value"], float_format="%.6g")
print(pd.Series(summ).to_string(), flush=True)
