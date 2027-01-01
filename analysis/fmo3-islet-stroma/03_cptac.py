"""FMO3 protein co-variation across CPTAC pancreatic proteomes (tumor-adjacent normal tissue and tumors).

    python3 analysis/fmo3-islet-stroma/03_cptac.py

Reads the harmonized BCM proteome (log2 reference-intensity normalized gene abundance). For each specimen group, FMO3
is compared with marker panels and single proteins by Spearman correlation and by a rank-partial correlation that
removes each specimen's proteome median and coverage. A panel score is the mean percentile rank of its proteins measured
in at least 75% of specimens. P values of partial correlations use n - 2 - k degrees of freedom for k covariates.
Writes results/cptac_associations.tsv and results/cptac_partial.tsv.
"""
import io
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, rankdata, spearmanr
from scipy.stats import t as student_t

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
R = A / "results"
R.mkdir(exist_ok=True)
Z = DATA / "fmo3-islet-stroma" / "dl" / "cptac" / "Proteome_BCM_GENCODE_v34_harmonized_v1.zip"
P = "Proteome_BCM_GENCODE_v34_harmonized_v1/"
PANELS = {"fibroblast": ["COL1A1", "COL3A1", "DCN", "LUM", "FBLN1", "CFD"], "mural": ["MCAM", "CSPG4", "MYH11", "NOTCH3"],
          "vascular": ["VWF", "EMCN", "CDH5"], "acinar": ["CPA1", "CPA2", "PNLIP", "CEL"], "beta": ["PCSK1", "PDX1"],
          "other_endocrine": ["GCG", "SST", "PPY"],
          "pan_endocrine": ["CHGA", "CHGB", "SCG2", "SCG3", "SCG5", "PCSK2", "PTPRN"]}
SINGLES = ["PCSK1", "INS", "IAPP", "GCG", "SST", "CHGA", "PCSK2", "DCN", "COL1A1", "PDGFRB"]

z = zipfile.ZipFile(Z)
ann = pd.read_csv(io.BytesIO(z.read(P + "README/Gene_annotation_and_representable_isoform_mapping_table.txt")), sep="\t",
                  low_memory=False)
sym = ann[["gene", "gene_name"]].drop_duplicates().set_index("gene")["gene_name"].to_dict()


def load(kind):
    df = pd.read_csv(io.BytesIO(z.read(P + f"PDAC_proteomics_gene_abundance_log2_reference_intensity_normalized_{kind}.txt")),
                     sep="\t", index_col=0)
    df.index = [sym.get(i, sym.get(i.split(".")[0], i)) for i in df.index]
    return df[~df.index.duplicated(keep="first")]


assoc, part = [], []
for kind in ["Normal", "Tumor"]:
    df = load(kind)
    cov, med = df.notna().sum(0), df.median(0)

    def resid(v):
        ok = v.notna()
        y = rankdata(v[ok])
        Xd = np.column_stack([np.ones(ok.sum()), rankdata(med[ok]), rankdata(cov[ok])])
        out = pd.Series(np.nan, index=v.index)
        out[ok] = y - Xd @ np.linalg.lstsq(Xd, y, rcond=None)[0]
        return out

    def score(genes):
        gs = [g for g in genes if g in df.index and df.loc[g].notna().mean() >= 0.75]
        return (df.loc[gs].rank(axis=1, pct=True).mean(0, skipna=True) if gs else None), gs

    f = df.loc["FMO3"]
    rf = resid(f)
    feats = [("panel:" + k, *score(v)) for k, v in PANELS.items()] + [(g, df.loc[g] if g in df.index else None, [g])
                                                                      for g in SINGLES]
    for name, v, gs in feats:
        if v is None or (f.notna() & v.notna()).sum() < 10:
            continue
        ok = f.notna() & v.notna()
        rv = resid(v)
        ok2 = rf.notna() & rv.notna()
        assoc.append(dict(group=kind, feature=name, proteins=",".join(gs), n=int(ok.sum()),
                          spearman=spearmanr(f[ok], v[ok])[0], rank_partial=pearsonr(rf[ok2], rv[ok2])[0]))

    # Is the PCSK1 association explained by islet (endocrine) content? Pan-endocrine score without PCSK1.
    endo, _ = score(["CHGA", "CHGB", "SCG2", "SCG3", "SCG5", "PCSK2", "GCG", "SST"])
    p1 = df.loc["PCSK1"]
    ok = f.notna() & p1.notna() & endo.notna()

    def partial(x, y, extra):
        Xd = np.column_stack([np.ones(int(ok.sum())), rankdata(med[ok]), rankdata(cov[ok])] + [rankdata(e) for e in extra])
        rx = rankdata(x) - Xd @ np.linalg.lstsq(Xd, rankdata(x), rcond=None)[0]
        ry = rankdata(y) - Xd @ np.linalg.lstsq(Xd, rankdata(y), rcond=None)[0]
        r = pearsonr(rx, ry)[0]
        dof = len(rx) - Xd.shape[1] - 1   # n - 2 - k for k covariates besides the intercept
        return r, float(2 * student_t.sf(abs(r) * np.sqrt(dof / (1 - r ** 2)), dof))

    for label, x, y, extra in [("FMO3~PCSK1", f[ok], p1[ok], []),
                               ("FMO3~PCSK1 | endocrine content", f[ok], p1[ok], [endo[ok]]),
                               ("PCSK1~endocrine content", p1[ok], endo[ok], [])]:
        r, p = partial(x, y, extra)
        part.append(dict(group=kind, test=label, n=int(ok.sum()), r=r, p=p))

pd.DataFrame(assoc).to_csv(R / "cptac_associations.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(part).to_csv(R / "cptac_partial.tsv", sep="\t", index=False, float_format="%.6g")
print(pd.DataFrame(assoc).round(3).to_string())
print(pd.DataFrame(part).round(4).to_string())
