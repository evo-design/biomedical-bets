"""Step 2. SCLC cell lines: DepMap 24Q4 RNA (TPM) and CCLE quantitative proteomics (Nusinow et al. 2020).

SCLC lines are DepMap models with OncotreeCode SCLC. As a sensitivity check, the broader selection "Oncotree subtype
contains 'Small Cell Lung' or code SCLC" is also reported; it also captures 15 non-small-cell lung cancer models
("Non-Small Cell Lung Cancer" contains the substring), so it is not used for the page.

Reads   PUBLIC/data/depmap_24q4/{Model.csv, OmicsExpressionProteinCodingGenesTPMLogp1.csv}
        DATA/lems-antigen-window/dl/ccle_prot/protein_quant_current_normalized.csv.gz
Writes  results/lines.tsv           TPM per SCLC line (ModelID, CCLE name)
        results/lines_summary.json  medians, per-line ratio, detection, rank correlations, the broader selection
        results/proteomics.tsv      per gene: SCLC lines with a quantified protein value
        results/proteomics_lines.tsv  per SCLC proteomics line: protein quantified (CACNA1A, DLL3, ASCL1, SEZ6) and TPM
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
RES.mkdir(exist_ok=True)
DM = PUBLIC / "data" / "depmap_24q4"
PROT = DATA / "lems-antigen-window" / "dl" / "ccle_prot" / "protein_quant_current_normalized.csv.gz"
GENES = ["CACNA1A", "DLL3", "ASCL1", "NEUROD1", "INSM1", "SEZ6", "NCAM1", "CACNA2D1", "CD276", "TACSTD2"]
PSEUDO = 0.1  # TPM pseudocount for per-line ratios (keeps any line with DLL3 = 0; the lowest DLL3 in 24Q4 is 0.24 TPM)

model = pd.read_csv(DM / "Model.csv")
sclc = model[model["OncotreeCode"].astype(str) == "SCLC"]
broad = model[model["OncotreeSubtype"].astype(str).str.contains("Small Cell Lung", case=False)
              | (model["OncotreeCode"].astype(str) == "SCLC")]

head = pd.read_csv(DM / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", nrows=0).columns
cols = {c: c.split(" ")[0] for c in head[1:] if c.split(" ")[0] in GENES}
if sorted(cols.values()) != sorted(GENES):
    raise RuntimeError(f"genes missing from DepMap expression: {set(GENES) - set(cols.values())}")
ex = pd.read_csv(DM / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", usecols=[head[0]] + list(cols), index_col=0)
ex = ex.rename(columns=cols)[GENES]
tpm_all = 2 ** ex - 1


def summarise(models):
    tpm = tpm_all.loc[tpm_all.index.intersection(models["ModelID"])].sort_index()
    r = (tpm["CACNA1A"] + PSEUDO) / (tpm["DLL3"] + PSEUDO)
    s = {"n_models": int(len(models)), "n_lines": int(len(tpm)),
         "median": {g: float(tpm[g].median()) for g in GENES},
         "ratio_median": float(r.median()), "ratio_q1": float(r.quantile(0.25)), "ratio_q3": float(r.quantile(0.75)),
         "spearman_dll3": float(spearmanr(tpm["CACNA1A"], tpm["DLL3"]).statistic),
         "spearman_ascl1": float(spearmanr(tpm["CACNA1A"], tpm["ASCL1"]).statistic)}
    for t in (1, 5, 10):
        s[f"cacna1a_ge{t}"] = int((tpm["CACNA1A"] >= t).sum())
        s[f"dll3_ge{t}"] = int((tpm["DLL3"] >= t).sum())
    return tpm, s


tpm, out = summarise(sclc)
_, out_broad = summarise(broad)
out["broad_selection"] = out_broad
names = model.set_index("ModelID")["CCLEName"]
tab = tpm.copy()
tab.insert(0, "CCLEName", names.reindex(tab.index).values)
tab.index.name = "ModelID"
tab.to_csv(RES / "lines.tsv", sep="\t", float_format="%.4f")

# CCLE proteomics: a line counts as quantified for a gene if any of its TMT channels has a value for that gene.
pq = pd.read_csv(PROT)
ccle_sclc = set(sclc["CCLEName"].dropna())
qcols = [c for c in pq.columns if "_TenPx" in c and not c.endswith("_Peptides")]
by_line = {}
for c in qcols:
    by_line.setdefault(c.split("_TenPx")[0], []).append(c)
prot_lines = sorted(n for n in by_line if n in ccle_sclc)
broad_lines = sorted(n for n in by_line if n in set(broad["CCLEName"].dropna()))
prow = []
for g in ["CACNA1A", "DLL3", "SEZ6", "CACNA2D1", "NCAM1", "ASCL1", "CD276", "TACSTD2"]:
    rows = pq[pq["Gene_Symbol"].astype(str) == g]
    n_q = n_qb = 0
    if len(rows):
        n_q = sum(int(rows[by_line[n]].notna().any(axis=None)) for n in prot_lines)
        n_qb = sum(int(rows[by_line[n]].notna().any(axis=None)) for n in broad_lines)
    prow.append({"gene": g, "protein_rows": int(len(rows)), "sclc_lines": len(prot_lines), "sclc_quantified": n_q,
                 "broad_lines": len(broad_lines), "broad_quantified": n_qb})
P = pd.DataFrame(prow)
P.to_csv(RES / "proteomics.tsv", sep="\t", index=False)
out["proteomics_sclc_lines"] = prot_lines
# per line, protein quantified and RNA level, to compare protein detection with RNA in the same lines
tpm_by_name = tab.reset_index().drop_duplicates("CCLEName").set_index("CCLEName")
plr = []
for n in prot_lines:
    r = {"CCLEName": n}
    for g in ["CACNA1A", "DLL3", "ASCL1", "SEZ6"]:
        rows = pq[pq["Gene_Symbol"].astype(str) == g]
        r[f"{g}_quantified"] = bool(len(rows)) and bool(rows[by_line[n]].notna().any(axis=None))
        r[f"{g}_tpm"] = float(tpm_by_name.loc[n, g]) if n in tpm_by_name.index else np.nan
    plr.append(r)
PL = pd.DataFrame(plr)
PL.to_csv(RES / "proteomics_lines.tsv", sep="\t", index=False, float_format="%.4f")
hi = PL[PL.CACNA1A_tpm >= 10]
out["proteomics_n_with_rna"] = int(PL.CACNA1A_tpm.notna().sum())
out["proteomics_cacna1a_rna_ge10"] = int(len(hi))
out["proteomics_cacna1a_rna_ge10_cacna1a_quantified"] = int(hi.CACNA1A_quantified.sum())
out["proteomics_cacna1a_rna_ge10_dll3_quantified"] = int(hi.DLL3_quantified.sum())
out["proteomics_cacna1a_quantified_lines"] = PL.loc[PL.CACNA1A_quantified, "CCLEName"].tolist()
out["proteomics_cacna1a_quantified_tpm"] = [float(x) for x in PL.loc[PL.CACNA1A_quantified, "CACNA1A_tpm"]]
out["proteomics_broad_lines"] = broad_lines
json.dump(out, open(RES / "lines_summary.json", "w"), indent=1, sort_keys=True)
print(f"SCLC lines {out['n_lines']} of {out['n_models']} models: CACNA1A {out['median']['CACNA1A']:.2f}, "
      f"DLL3 {out['median']['DLL3']:.2f} TPM, ratio {out['ratio_median']:.2f} "
      f"(IQR {out['ratio_q1']:.2f}-{out['ratio_q3']:.2f}); broad selection {out_broad['n_lines']} lines, "
      f"ratio {out_broad['ratio_median']:.2f}")
print(P.to_string(index=False))
