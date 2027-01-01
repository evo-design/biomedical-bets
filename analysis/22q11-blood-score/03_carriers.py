"""Step 3: the score in cohorts with known 22q11.2 deletion carriers.

Calibration: GSE59216 (whole blood, Illumina HT-12 v4: 30 carriers, 61 non-carriers; HT-12 v3: 16 and 5), from the
step 1 gene matrices, with and without quantile normalisation, and with median-centring of each sample.
Independent cohorts (no quantile normalisation as the primary setting; with it as a sensitivity check):
  GSE184790  purified peripheral blood T cells, RNA-seq FPKM (13 people with 22q11.2 deletion syndrome, 6 controls);
  GSE76922   lymphoblastoid cell lines, Cufflinks FPKM (5 with the deletion, 9 wild type).
For each cohort: AUC (carriers lower), carriers and non-carriers called by the primary rule (mean z < -3) and
the exploratory rule (re-standardised z < -3, with and without the global median check), and the AUC of every other
cytoband with >= 8 expressed genes (a locus-specificity control). Binned score counts for the figure (aggregate only).

Writes results/carrier_cohorts.tsv, other_band_auc.tsv and carrier_score_hist.tsv.
"""
import glob
import re

import numpy as np
import pandas as pd

from common import GEO, WORK, RES, THRESH, GLOBAL_QC, hgnc_bands, qnorm, region_scores, auc_lower

bands = hgnc_bands()
BINS = {"mean_z": np.round(np.arange(-3.0, 1.001, 0.1), 2), "restd": np.arange(-8.0, 4.01, 0.5)}


def evaluate(name, X, lab, norms, primary):
    rows, bandrows, hrows = [], [], []
    pos = list(lab.index[lab == "DEL"])
    hc = list(lab.index[lab == "HC"])
    for norm in norms:
        if norm == "qnorm":
            Xn = qnorm(X)
        elif norm == "median_centre":
            Xn = X - X.median(axis=0)
        else:
            Xn = X
        R = region_scores(Xn[pos + hc], hc, bands)
        reg, rs, gm, NB = R["reg"], R["rs"], R["gm"], R["NB"]
        a = auc_lower(reg[pos], reg[hc])
        nb_auc = {b: auc_lower(NB[b][pos], NB[b][hc]) for b in NB.columns}
        call = (rs < THRESH) & (gm > GLOBAL_QC)
        rows.append(dict(cohort=name, norm=norm, primary=norm == primary, n_del=len(pos), n_ctrl=len(hc),
                         n_genes=len(R["genes"]), auc=a,
                         del_primary=int((reg[pos] < THRESH).sum()), ctrl_primary=int((reg[hc] < THRESH).sum()),
                         del_rescaled=int((rs[pos] < THRESH).sum()), ctrl_rescaled=int((rs[hc] < THRESH).sum()),
                         del_rescaled_qc=int(call[pos].sum()), ctrl_rescaled_qc=int(call[hc].sum()),
                         median_reg_del=float(reg[pos].median()), median_reg_ctrl=float(reg[hc].median()),
                         median_rs_del=float(rs[pos].median()),
                         n_bands=len(nb_auc), n_bands_auc_ge=int(sum(v >= a for v in nb_auc.values())),
                         max_other_auc=float(max(nb_auc.values()))))
        for b, v in nb_auc.items():
            bandrows.append(dict(cohort=name, norm=norm, band=b, n_genes=int(bands.reindex(R["Z"].index).eq(b).sum()),
                                 auc=v))
        for grp, idx in (("carrier", pos), ("non-carrier", hc)):
            for score, s in (("mean_z", reg), ("restd", rs)):
                bins = BINS[score]
                h, _ = np.histogram(np.clip(s[idx], bins[0], bins[-1] - 1e-9), bins=bins)
                hrows.extend(dict(cohort=name, norm=norm, group=grp, score=score, bin_left=float(b), count=int(c))
                             for b, c in zip(bins[:-1], h))
        print(rows[-1], flush=True)
    return rows, bandrows, hrows


rows, bandrows, hrows = [], [], []

# GSE59216 calibration (gene matrices from step 1)
for stem, name in (("GSE59216-GPL10558", "GSE59216 HT-12 v4"), ("GSE59216-GPL6947", "GSE59216 HT-12 v3")):
    X = pd.read_parquet(WORK / "expr" / f"{stem}.parquet")
    lab = pd.read_csv(WORK / "labels" / f"{stem}.tsv", sep="\t", dtype=str).dropna(subset=["label"])
    lab = lab[lab.gsm.isin(X.columns)].set_index("gsm").label.map({"DEL22Q11": "DEL", "HC": "HC"})
    r, b, h = evaluate(name, X, lab, ["qnorm", "none", "median_centre"], "qnorm")
    rows += r; bandrows += b; hrows += h

# GSE184790: peripheral blood T cells, FPKM (columns named S<n>-Case or S<n>-Control)
x = pd.read_excel(GEO / "GSE184790" / "GSE184790_RajeN_RNAseq_22q11.2_FPKM.xlsx")
x = x.dropna(subset=["gene_short_name"])
cols = [c for c in x.columns if re.match(r"S\d+-(Case|Control)$", str(c))]
x["_m"] = x[cols].mean(axis=1)
X = x.sort_values("_m", ascending=False, kind="stable").drop_duplicates("gene_short_name")
X = np.log2(X.set_index("gene_short_name")[cols].astype(float) + 1)
X.index.name = None
lab = pd.Series({c: ("DEL" if c.endswith("Case") else "HC") for c in cols})
print("GSE184790", lab.value_counts().to_dict(), X.shape, flush=True)
r, b, h = evaluate("GSE184790 T cells", X, lab, ["none", "qnorm"], "none")
rows += r; bandrows += b; hrows += h

# GSE76922: lymphoblastoid cell lines, per-sample Cufflinks gene FPKM; genotype from the GEO sample records
meta = open(GEO / "GSE76922" / "gsm_meta.txt").read().split("^SAMPLE")
geno = {}
for blk in meta:
    t = re.search(r"!Sample_title = (\S+) RNA-Seq", blk)
    g = re.search(r"genotype: (.+)", blk)
    if t and g:
        geno[t.group(1)] = "DEL" if "22q11del" in g.group(1) else "HC"
mats, names = {}, {}
for f in sorted(glob.glob(str(GEO / "GSE76922" / "*_genes.fpkm_tracking.gz"))):
    cl = f.split("/")[-1].split("_")[1]
    d = pd.read_csv(f, sep="\t", usecols=["tracking_id", "gene_short_name", "FPKM"])
    d = d[d.gene_short_name.notna() & (d.gene_short_name != "-")]
    d = d.groupby("tracking_id").agg(FPKM=("FPKM", "sum"), sym=("gene_short_name", "first"))
    mats[cl] = d.FPKM
    names.update(d.sym.to_dict())
T = pd.DataFrame(mats).fillna(0)
T["_sym"] = [names[i] for i in T.index]
T["_m"] = T.drop(columns="_sym").mean(axis=1)
T = T.sort_values("_m", ascending=False, kind="stable").drop_duplicates("_sym").set_index("_sym").drop(columns="_m")
X = np.log2(T.astype(float) + 1)
X.index.name = None
missing = [c for c in X.columns if c not in geno]
if missing:
    raise RuntimeError(f"GSE76922: no genotype for {missing}")
lab = pd.Series({c: geno[c] for c in X.columns})
print("GSE76922", lab.value_counts().to_dict(), X.shape, flush=True)
r, b, h = evaluate("GSE76922 lymphoblastoid lines", X, lab, ["none", "qnorm"], "none")
rows += r; bandrows += b; hrows += h

pd.DataFrame(rows).to_csv(RES / "carrier_cohorts.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(bandrows).sort_values(["cohort", "norm", "band"]).to_csv(RES / "other_band_auc.tsv", sep="\t",
                                                                      index=False, float_format="%.6g")
pd.DataFrame(hrows).to_csv(RES / "carrier_score_hist.tsv", sep="\t", index=False)
