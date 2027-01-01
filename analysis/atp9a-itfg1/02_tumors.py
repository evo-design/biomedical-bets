"""Step 2: ATP9A, ATP9B, and ITFG1 in CPTAC tumors and adjacent normal tissue.

Per tumor cohort (3 RNA + 3 protein components as covariates): ATP9A RNA against ITFG1 protein given ITFG1 RNA (the
forward model), the same with ATP9B RNA also adjusted, ATP9B RNA against ITFG1 protein (with and without ATP9A RNA),
the reverse model (ITFG1 RNA against ATP9A protein given ATP9A RNA), and ATP9A-ITFG1 protein coupling after both RNAs.
Transcriptome scans: every expressed RNA against ITFG1 protein given ITFG1 RNA (median over the ten cohorts, ranked
over transcripts tested in all ten) and against ATP9A protein given ATP9A RNA (cohorts with ATP9A protein in at least
25 tumors). Protein-side scan: ATP9A RNA against every protein given that protein's RNA (median over cohorts, proteins
measured in at least 7 cohorts). Adjacent normal and tumor proteomes: ATP9A-ITFG1 and ATP9B-ITFG1 protein coupling
adjusted for 3 protein components (all cases with protein data; sets with at least 25 cases).
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import pandas as pd

import coabund as cb
from common import CLIENT, FLIPPASE, PARALOG, write_tsv

F, C, B = FLIPPASE, CLIENT, PARALOG
arms = cb.arm_map()


def g(df, k):
    return df[k].values.astype(float) if k in df else np.full(len(df), np.nan)


rows, fwd, rev, prot = [], {}, {}, {}
for c in cb.COHORTS:
    r, p = cb.cptac_cohort(c, "Tumor")
    X = cb.cptac_covariates(r, p)
    models = {
        "forward": (g(p, C), g(r, F), [g(r, C)]),
        "forward_adj_ATP9B": (g(p, C), g(r, F), [g(r, C), g(r, B)]),
        "paralog": (g(p, C), g(r, B), [g(r, C)]),
        "paralog_adj_ATP9A": (g(p, C), g(r, B), [g(r, C), g(r, F)]),
        "reverse": (g(p, F), g(r, C), [g(r, F)]),
        "PP_both_RNAs": (g(p, C), g(p, F), [g(r, C), g(r, F)]),
    }
    for name, (y, x, adj) in models.items():
        n, rho = cb.pcor(y, x, adj, X)
        rows.append([c, name, n, rho])
    rf, _ = cb.cptac_filters(r, p)
    fwd[c], _ = cb.scan_rna(p[C].values, r[C].values, rf, X, cb.CPTAC_RNA_MIN, exclude=[C])
    if F in p and p[F].notna().sum() >= 25:
        rev[c], _ = cb.scan_rna(p[F].values, r[F].values, rf, X, cb.CPTAC_RNA_MIN, exclude=[F])
    prot[c] = cb.scan_proteins(r[F].values, p, r, X, min_cov=0.7, min_n=30, exclude=[F])
    print(c, flush=True)
write_tsv(pd.DataFrame(rows, columns=["cohort", "model", "n", "rho"]), "tumor_models.tsv")


def summarize(scans, gene, min_cohorts=None, label=""):
    M = pd.DataFrame(scans)
    M = M.dropna() if min_cohorts is None else M.dropna(thresh=min_cohorts)
    med = M.median(axis=1).sort_values(ascending=False, kind="mergesort")
    out = pd.DataFrame({"gene": med.index, "median_rho": med.values, "rank": np.arange(1, len(med) + 1),
                        "tested": len(med), "cohorts": M.shape[1], "arm": [arms.get(x) for x in med.index]})
    write_tsv(out, f"scan_{label}.tsv")
    per = M.reset_index().rename(columns={"index": "gene"})
    write_tsv(per.sort_values("gene"), f"scan_{label}_per_cohort.tsv")
    return out


s_f = summarize(fwd, F, label="ITFG1prot_by_rna")
s_r = summarize(rev, C, label="ATP9Aprot_by_rna")
s_p = summarize(prot, C, min_cohorts=7, label="ATP9Arna_by_protein")
print(s_f.head(5).to_string(index=False))
print(s_f[s_f.gene.isin([F, B])].to_string(index=False))
print(s_r[s_r.gene == C].to_string(index=False), "reverse cohorts", s_r.cohorts.iloc[0])
print(s_p[s_p.gene.isin([C, "TFRC", "SLC2A1", "ITGB1"])].to_string(index=False))

# per-cohort rank of ATP9A among all transcripts for ITFG1 protein
pc_rows = []
for c, s in fwd.items():
    s = s.dropna().sort_values(ascending=False, kind="mergesort")
    for gene in [F, B]:
        if gene in s.index:
            pc_rows.append([c, gene, float(s[gene]), int(s.index.get_loc(gene)) + 1, len(s)])
write_tsv(pd.DataFrame(pc_rows, columns=["cohort", "rna", "rho", "rank", "tested"]), "forward_rank_by_cohort.tsv")


# ------------------------------------------------------------------ protein coupling in tumors and adjacent normals
def protein_components(b, skip, k=3):
    z = b.loc[:, b.notna().mean() >= 0.7]
    z = z.drop(columns=[s for s in skip if s in z.columns]).rank(pct=True)
    z = (z - z.mean()).fillna(0).values
    return np.linalg.eigh(z @ z.T)[1][:, ::-1][:, :k]


pp_rows = []
for kind in ["Tumor", "Normal"]:
    for c in cb.COHORTS:
        if kind == "Normal" and c not in cb.NORMALS:
            continue  # GBM and BRCA have no adjacent normal proteome
        b = cb.read_cptac_protein(c, kind)
        if len(b) < 25 or C not in b:
            continue
        P3 = protein_components(b, [F, B, C])
        for partner in [F, B]:
            if partner not in b:
                continue
            n, rho = cb.pcor(g(b, C), g(b, partner), [], P3)
            n0, rho0 = cb.pcor(g(b, C), g(b, partner), [], None)
            pp_rows.append([kind, c, partner, n, rho, rho0])
write_tsv(pd.DataFrame(pp_rows, columns=["tissue", "cohort", "partner", "n", "rho_3_components", "rho_raw"]),
          "protein_coupling.tsv")
print(pd.DataFrame(pp_rows).to_string())
