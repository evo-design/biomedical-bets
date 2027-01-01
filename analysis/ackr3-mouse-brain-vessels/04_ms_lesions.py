"""ACKR3 in endothelial nuclei of progressive multiple sclerosis white matter (Jakel et al. 2019; CELLxGENE Discover).

Endothelial nuclei are those the authors labeled "endothelial cell". For each donor, nuclei are pooled into one
pseudobulk profile (counts per million, CPM); donors with MS and control donors are compared with a two-sided
Mann-Whitney test. Pooled CPM (and the ACKR3 count behind it) is also reported for each lesion category (control white matter, normal-appearing white
matter, active, chronic active, chronic inactive, and remyelinated lesions).

    python3 analysis/ackr3-mouse-brain-vessels/04_ms_lesions.py
"""
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import mannwhitneyu

from common import GENE, IN, log, write

a = ad.read_h5ad(IN / "cellxgene" / "ms_white_matter.h5ad")
X = sp.csr_matrix(a.raw.X if a.raw is not None else a.X)
samp = X.data[:200000]
if samp.size and np.any(np.abs(samp - np.round(samp)) > 1e-6):
    raise ValueError("MS dataset: selected matrix is not raw integer counts")
var = a.raw.var if a.raw is not None else a.var
sym = var["feature_name"].astype(str).values
j = int(np.where(sym == GENE)[0][0])
obs = a.obs
tot = np.asarray(X.sum(axis=1)).ravel()
y = np.asarray(X[:, j].todense()).ravel()
ec = (obs["cell_type"].astype(str) == "endothelial cell").values
dis = obs["disease"].astype(str).values
don = obs["donor_id"].astype(str).values
les = obs["Lesion"].astype(str).values

rows = []
for group in ("normal", "multiple sclerosis"):
    ds = sorted(set(don[ec & (dis == group)]))
    for i, d in enumerate(ds, 1):
        m = ec & (dis == group) & (don == d)
        rows.append(dict(disease=group, donor_index=i, n_nuclei=int(m.sum()), ackr3_counts=int(y[m].sum()),
                         total_counts=float(tot[m].sum()), cpm=float(y[m].sum() / tot[m].sum() * 1e6),
                         pct_nuclei=float((y[m] > 0).mean() * 100)))
D = pd.DataFrame(rows)
write(D, "ms_ec_by_donor.tsv")
ms, ct = D[D.disease == "multiple sclerosis"], D[D.disease == "normal"]
summary = dict(n_ms_donors=len(ms), n_control_donors=len(ct), n_ms_nuclei=int(ms.n_nuclei.sum()),
               n_control_nuclei=int(ct.n_nuclei.sum()),
               ms_pooled_cpm=float(ms.ackr3_counts.sum() / ms.total_counts.sum() * 1e6),
               control_pooled_cpm=float(ct.ackr3_counts.sum() / ct.total_counts.sum() * 1e6),
               ms_donor_median=float(ms.cpm.median()), control_donor_median=float(ct.cpm.median()),
               mannwhitney_p=float(mannwhitneyu(ms.cpm, ct.cpm, alternative="two-sided").pvalue))
write(pd.DataFrame([summary]), "ms_ec_summary.tsv")
log(summary)

lrows = []
for lcat in ("Ctrl", "NAWM", "A", "CA", "CI", "RM"):
    m = ec & (les == lcat)
    lrows.append(dict(lesion=lcat, n_nuclei=int(m.sum()), n_donors=int(len(set(don[m]))), ackr3_counts=int(y[m].sum()),
                      cpm=float(y[m].sum() / tot[m].sum() * 1e6), pct_nuclei=float((y[m] > 0).mean() * 100)))
L = pd.DataFrame(lrows)
write(L, "ms_ec_by_lesion.tsv")
log(L.to_string())
