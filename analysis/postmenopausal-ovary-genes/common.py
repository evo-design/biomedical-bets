"""Shared paths, donor table, and per-gene age models for analysis/postmenopausal-ovary-genes."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA as _DATA  # noqa: E402

SLUG = "postmenopausal-ovary-genes"
DATA = _DATA / SLUG
GTEX = DATA / "gtex"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
TPM_GCT = GTEX / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz"
OVARY_TPM = DATA / "ovary_tpm.tsv.gz"     # written by 01_extract.py (ovary columns of the GTEx TPM table)

AGE_MID = {"20-29": 25.0, "30-39": 35.0, "40-49": 45.0, "50-59": 55.0, "60-69": 65.0, "70-79": 75.0}
BRACKETS = list(AGE_MID)
# Named genes: those in the top NAMED_K by age t in donors 20-49 under all three models (chosen in 02_models.py from
# donors 20-49 only, so their slopes after 50 are a test, not a selection criterion).
NAMED_K = 15

# Follicle markers: z-scored log2(TPM + 1), averaged per donor.
FOLLICLE = {"oocyte": ["FIGLA", "ZP3", "GDF9", "BMP15", "SOHLH1", "NOBOX", "ZP2", "OOEP"],
            "granulosa": ["AMH", "FSHR", "INHA", "CYP19A1", "FOXL2"],
            "theca": ["CYP17A1", "LHCGR", "STAR"]}

# Ten cell-compartment marker composites used as covariates in the compartment-adjusted model.
COMPARTMENTS = {
    "granulosa": ["AMH", "FSHR", "CYP19A1", "FOXL2", "INHA", "INHBB", "GJA1", "NR5A2", "SERPINE2", "HSD17B1", "FST", "TNNI3"],
    "theca": ["CYP17A1", "STAR", "CYP11A1", "LHCGR", "INSL3", "HSD3B2", "PTCH1", "GLI1", "FDX1", "NR5A1"],
    "oocyte": ["ZP1", "ZP2", "ZP3", "GDF9", "BMP15", "FIGLA", "NOBOX", "DDX4", "SYCP3", "OOEP", "NLRP5", "PADI6"],
    "cortical stroma": ["DCN", "LUM", "COL1A1", "COL1A2", "COL3A1", "PDGFRA", "TCF21", "ARX", "NR2F2", "OSR2", "APOD", "CFD"],
    "medulla and smooth muscle": ["ACTA2", "MYH11", "TAGLN", "RGS5", "MCAM", "CNN1", "DES", "NOTCH3", "PDGFRB"],
    "endothelium": ["PECAM1", "CDH5", "VWF", "CLDN5", "KDR", "FLT1", "ERG", "PLVAP", "ENG"],
    "lymphatic endothelium": ["LYVE1", "PROX1", "PDPN", "CCL21", "MMRN1"],
    "surface epithelium": ["KRT19", "KRT18", "KRT8", "UPK3B", "MSLN", "CDH1", "EPCAM", "WT1"],
    "macrophages": ["CD68", "CD163", "C1QA", "C1QB", "C1QC", "CSF1R", "TYROBP", "AIF1", "MS4A6A"],
    "lymphocytes": ["CD3D", "CD3E", "CD2", "PTPRC", "NKG7", "GNLY", "CD79A", "MS4A1", "IL7R"],
}
MODELS = ["cov", "nocov", "comp"]
MODEL_LABEL = {"cov": "technical covariates", "nocov": "no covariates", "comp": "covariates and compartments"}


def donors():
    """Ovary samples with complete covariates (RIN, ischemic time, Hardy scale, center), one per donor."""
    sa = pd.read_csv(GTEX / "GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt", sep="\t", low_memory=False)
    sp = pd.read_csv(GTEX / "GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt", sep="\t")
    cols = pd.read_csv(OVARY_TPM, sep="\t", nrows=0).columns[2:]
    ov = sa[sa.SMTSD == "Ovary"].set_index("SAMPID").loc[list(cols)].copy()
    ov["SUBJID"] = ["-".join(s.split("-")[:2]) for s in ov.index]
    ov = ov.join(sp.set_index("SUBJID"), on="SUBJID")
    ov["age_mid"] = ov.AGE.map(AGE_MID)
    ov = ov[ov[["SMRIN", "SMTSISCH", "DTHHRDY", "SMCENTER", "age_mid"]].notna().all(axis=1)]
    assert ov.SUBJID.is_unique, "more than one ovary sample per donor"
    return ov.sort_index()


def load_tpm(ov):
    t = pd.read_csv(OVARY_TPM, sep="\t", index_col=0)
    sym = t.pop("Description")
    return t[ov.index], sym


def design(df, model, comp=None):
    """Design matrix; column 1 is age (bracket midpoint)."""
    cols = [np.ones(len(df)), df.age_mid.values.astype(float)]
    if model in ("cov", "comp"):
        cols += [df.SMRIN.values.astype(float), df.SMTSISCH.values.astype(float)]
        cols += [(df.DTHHRDY.values == lv).astype(float) for lv in sorted(df.DTHHRDY.unique())[1:]]
        cols += [(df.SMCENTER.values == lv).astype(float) for lv in sorted(df.SMCENTER.unique())[1:]]
    if model == "comp":
        bc = df.SMGEBTCH.value_counts()
        bt = df.SMGEBTCH.where(df.SMGEBTCH.isin(bc[bc >= 5].index), "OTHER")
        cols += [(bt.values == lv).astype(float) for lv in sorted(bt.unique())[1:]]
        cols += [comp.loc[df.index, c].values for c in comp.columns]
    X = np.column_stack(cols)
    keep = [0, 1] + [i for i in range(2, X.shape[1]) if X[:, i].std() > 0]
    return X[:, keep]


def age_t(Y, X):
    """Per-gene OLS t statistic of the age coefficient. Y: genes x samples (log2 TPM + 1)."""
    Yt = Y.T
    beta, *_ = np.linalg.lstsq(X, Yt, rcond=None)
    res = Yt - X @ beta
    dof = X.shape[0] - np.linalg.matrix_rank(X)
    xtxi = np.linalg.pinv(X.T @ X)
    se = np.sqrt((res ** 2).sum(0) / dof * xtxi[1, 1])
    return beta[1] / se, beta[1], dof


def zscore_rows(lg):
    return lg.sub(lg.mean(axis=1), axis=0).div(lg.std(axis=1) + 1e-9, axis=0)


def compartment_scores(lg, sym):
    """Mean z-score of each compartment's marker genes (log2 TPM + 1; first matching gene ID per symbol)."""
    first = pd.Series(sym.index, index=sym.values)
    first = first[~first.index.duplicated()]
    out = {}
    for k, genes in COMPARTMENTS.items():
        ids = [first[g] for g in genes if g in first.index and first[g] in lg.index]
        if len(ids) < 3:
            raise RuntimeError(f"compartment {k} has only {len(ids)} marker genes")
        out[k] = zscore_rows(lg.loc[ids]).mean(axis=0)
    return pd.DataFrame(out)
