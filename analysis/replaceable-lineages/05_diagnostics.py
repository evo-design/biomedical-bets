"""Step 05 (exploratory diagnostics): is each solid cancer's best gene made by the tumour cells?

For candidate genes in their TCGA cohorts: positive fraction (log2 EB++ >= 8) in all tumours and in tumours with
ABSOLUTE purity >= 0.5, Spearman correlation with purity (all over tumours with an EB++ value for the gene), and, in pancreatic adenocarcinoma, Spearman correlation with
three acinar (normal exocrine pancreas) genes, PRSS1, CPA1 and CELA3A. Also the CLDN18 gene-level proxy in PAAD and STAD
and the melanocyte genes in SKCM primaries (01) and metastases (06).
Writes results/tumor_intrinsic.tsv.
"""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from common import RES, TCGA_EXPR, TCGA_SAMPLES, DIAG_GENES, EBPP_ALIAS, TUMOUR_THR

CHECK = [("BRCA", "BTN1A1"), ("BRCA", "KLK2"), ("BRCA", "P2RX2"), ("PRAD", "KLK2"), ("PRAD", "FOLH1"),
         ("PRAD", "STEAP1"), ("OV", "DPEP3"), ("OV", "AMHR2"), ("OV", "SLC38A8"), ("UCEC", "TNFRSF18"),
         ("UCEC", "CLDN22"), ("TGCT", "S1PR2"), ("THCA", "TSHR"), ("THCA", "TPO"), ("THCA", "SLC5A5"), ("SKCM", "TYR"),
         ("SKCM", "PMEL"), ("SKCM", "MLANA"), ("PAAD", "CUZD1"), ("PAAD", "KISS1R"), ("PAAD", "CLDN18"),
         ("STAD", "CLDN18"), ("STAD", "MUCL3"), ("STAD", "ATP4B"), ("STAD", "VSIG1"), ("DLBC", "CXCR5"),
         ("DLBC", "MS4A1"), ("DLBC", "CD19"), ("UCEC", "PTPRC"), ("PAAD", "PTPRC")]
ACINAR = ["PRSS1", "CPA1", "CELA3A"]


def main():
    X = pd.read_parquet(TCGA_EXPR)
    use = [g for g in DIAG_GENES if g in X.columns] + [a for g, a in EBPP_ALIAS.items() if g not in X.columns]
    X = X[use].rename(columns={v: k for k, v in EBPP_ALIAS.items()})
    missing = [g for g in DIAG_GENES if g not in X.columns]
    assert not missing, missing
    si = pd.read_parquet(TCGA_SAMPLES).set_index("sample")
    X = X.join(si[["cancer_type", "sample_type_code", "purity"]], how="left")
    rows = []
    for ct, g in CHECK:
        for code in (["01", "06"] if ct == "SKCM" else ["01"]):
            M = X[(X["cancer_type"] == ct) & (X["sample_type_code"] == code)]
            assert len(M) > 0, (ct, code)
            pur = M["purity"]
            v = M[g].notna()   # EB++ has no value for some genes in some sequencing batches; those tumours are left out
            if not v.all():
                print(f"{ct} {code} {g}: {int((~v).sum())} of {len(M)} tumours without an EB++ value, left out",
                      flush=True)
            ok = pur.notna() & v
            rho = spearmanr(M.loc[ok, g], pur[ok]).statistic if ok.sum() > 10 else np.nan
            hp = M[(pur >= 0.5) & v]
            r = dict(cohort=ct, code=code, gene=g, n=len(M), n_measured=int(v.sum()),
                     frac_pos=(M.loc[v, g] >= TUMOUR_THR).mean(),
                     frac_pos_purity_ge0_5=(hp[g] >= TUMOUR_THR).mean() if len(hp) else np.nan,
                     n_purity_ge0_5=len(hp), n_with_purity=int(ok.sum()), median_log2=M[g].median(),
                     spearman_vs_purity=rho)
            if ct == "PAAD":
                for a in ACINAR:
                    r["spearman_vs_" + a] = spearmanr(M[g], M[a]).statistic
            rows.append(r)
    # per-tumour values in pancreatic adenocarcinoma, for the figure
    paad = X[(X["cancer_type"] == "PAAD") & (X["sample_type_code"] == "01")]
    paad = paad[["purity", "CUZD1", "KISS1R", "CLDN18", "PTPRC"] + ACINAR].sort_index()
    paad.index.name = "sample"
    paad.to_csv(RES / "paad_tumours.tsv", sep="\t", float_format="%.5f")
    res = pd.DataFrame(rows)
    res.to_csv(RES / "tumor_intrinsic.tsv", sep="\t", index=False, float_format="%.6f")
    print(res.to_string())


if __name__ == "__main__":
    main()
