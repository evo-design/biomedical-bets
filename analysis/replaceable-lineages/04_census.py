"""Step 04: the death-weighted census of lineage antigens.

For each vital-tissue set (STRICT: every HPA single-cell type outside the candidate lineages and the placenta; CORE:
lung, heart, liver, kidney, nervous system, gut and stomach epithelium, marrow progenitors, vessels and mesothelium),
stomach vital or replaceable, vital ceiling T in {1, 2, 5, 10, 20}, with or without the bulk-tissue check:
  - a gene passes the vital filter if its maximum over vital single-cell types is <= T (and, with the bulk check, its
    maximum consensus nTPM over vital bulk tissues is <= T);
  - it qualifies for a lineage if it also reaches >= 10 in that lineage's cell types (thyroid and cervix: bulk tissue)
    and >= 5 x its vital maximum (floored at 1);
  - calibration: the most lenient T at which all 7 negative controls fail; it passes if >= 4 of 5 positive controls
    qualify;
  - coverage of a cancer = fraction of its TCGA tumours with log2(EB++ + 1) >= 7, 8 or 9 for the best single
    qualifying gene ("best") or for any qualifying gene ("any"), among tumours with an EB++ value for the best gene
    (EB++ has no value for some genes in some sequencing batches; n_measured counts them); CLL and B-ALL take 1.0 and myeloma 0.95 when their
    lineage has a qualifying gene (literature retention), Hodgkin lymphoma 0;
  - covered deaths = sum over cancers of ACS 2026 deaths x coverage (B-cell share of non-Hodgkin lymphoma 0.85).
Writes results/calibration.tsv, coverage_by_site.tsv, census_summary.tsv, genes_primary.tsv, control_genes.tsv and
pancreas_cell_types.tsv (single-cell nCPM of CUZD1, KISS1R and CLDN18 in acinar, duct and islet cells).
"""
import numpy as np
import pandas as pd

from common import (INTER, RES, TCGA_EXPR, TCGA_SAMPLES, LINEAGE_CT, GASTRIC, EXCLUDED, CORE, BULK_DISP, BULK_EXCL,
                    BULK_CORE, LIN_BULK, TGRID, LIN_MIN, LIN_RATIO, TUMOUR_THRS, CONTROLS_POS, CONTROLS_NEG,
                    CALIB_MIN_POS, COHORT, SITES, load_deaths, site_deaths)


def main():
    genes = pd.read_csv(INTER / "surface_genes.tsv", sep="\t", index_col=0)
    S = pd.read_parquet(INTER / "hpa_sc_surface.parquet")
    B = pd.read_parquet(INTER / "hpa_tissue_surface.parquet")
    gm = pd.read_csv(RES / "tcga_gene_map.tsv", sep="\t").set_index("sym")["tcga"]
    genes["tcga"] = gm.reindex(genes.index)

    ALL_CT, ALL_T = list(S.columns), list(B.columns)
    DISP = sorted({c for v in LINEAGE_CT.values() for c in v})
    for c in DISP + EXCLUDED + CORE:
        assert c in ALL_CT, c
    for t in BULK_DISP + BULK_EXCL + BULK_CORE:
        assert t in ALL_T, t
    STRICT = [c for c in ALL_CT if c not in DISP and c not in EXCLUDED]
    BULK_STRICT = [t for t in ALL_T if t not in BULK_DISP and t not in BULK_EXCL]
    print("cell types: lineage", len(DISP), "| STRICT vital", len(STRICT), "| CORE vital", len(CORE),
          "| bulk STRICT vital", len(BULK_STRICT))

    def vital_sets(vset, stom):
        scv = STRICT if vset == "STRICT" else CORE
        bkv = BULK_STRICT if vset == "STRICT" else BULK_CORE
        if stom:
            scv = [c for c in scv if c not in GASTRIC]
            bkv = [t for t in bkv if t != "stomach"]
        return scv, bkv

    def evaluate(vset, stom, T, use_bulk=True):
        scv, bkv = vital_sets(vset, stom)
        vsc, vbk = S[scv].max(axis=1), B[bkv].max(axis=1)
        passv = (vsc <= T) & ((vbk <= T) | (not use_bulk))
        passv &= vsc.notna() & vbk.notna()
        return vsc, vbk, passv

    def lineage_expr(lin):
        if lin == "stomach":
            return S[GASTRIC].max(axis=1), "sc"
        if lin in LIN_BULK:
            return B[LIN_BULK[lin]], "bulk"
        return S[LINEAGE_CT[lin]].max(axis=1), "sc"

    def lineage_qual(lin, vsc, vbk, passv):
        lx, kind = lineage_expr(lin)
        ref = vbk if kind == "bulk" else vsc
        q = passv & (lx >= LIN_MIN) & (lx >= LIN_RATIO * np.maximum(ref.fillna(np.inf), 1.0))
        return q, lx

    # ------------------------------------------------------------------ calibration
    cal, chosen = [], {}
    for vset in ["STRICT", "CORE"]:
        for stom in [False, True]:
            for use_bulk in [True, False]:
                best = None
                for T in TGRID:
                    vsc, vbk, passv = evaluate(vset, stom, T, use_bulk)
                    neg_fail = {g: bool(not passv[g]) for g in CONTROLS_NEG}
                    pos_q = {g: bool(lineage_qual(lin, vsc, vbk, passv)[0][g]) for g, lin in CONTROLS_POS.items()}
                    allneg = all(neg_fail.values())
                    cal.append(dict(vset=vset, stomach_replaceable=stom, use_bulk=use_bulk, T=T, all_neg_fail=allneg,
                                    n_neg_fail=sum(neg_fail.values()), n_pos_qualify=sum(pos_q.values()),
                                    neg_fail=";".join(f"{k}:{int(v)}" for k, v in neg_fail.items()),
                                    pos_qualify=";".join(f"{k}:{int(v)}" for k, v in pos_q.items()),
                                    pos_vital_sc_max=";".join(f"{k}:{vsc[k]:.1f}" for k in CONTROLS_POS),
                                    pos_vital_bulk_max=";".join(f"{k}:{vbk[k]:.1f}" for k in CONTROLS_POS)))
                    if allneg:
                        best = T
                chosen[(vset, stom, use_bulk)] = best
    cal = pd.DataFrame(cal)
    cal["calibrated_T"] = [chosen[(r.vset, r.stomach_replaceable, r.use_bulk)] for r in cal.itertuples()]
    cal["calibration_pass"] = (cal["T"] == cal["calibrated_T"]) & (cal["n_pos_qualify"] >= CALIB_MIN_POS)
    cal.to_csv(RES / "calibration.tsv", sep="\t", index=False)
    print(cal[cal["T"] == cal["calibrated_T"]][["vset", "stomach_replaceable", "use_bulk", "T", "n_neg_fail",
                                                  "n_pos_qualify", "pos_qualify"]].to_string())

    # ------------------------------------------------------------------ TCGA retention
    X = pd.read_parquet(TCGA_EXPR)
    si = pd.read_parquet(TCGA_SAMPLES).set_index("sample")

    def cohort_matrix(key):
        types, codes = COHORT[key]
        s = si[si["cancer_type"].isin(types) & si["sample_type_code"].isin(codes)].index
        return X.loc[[x for x in s if x in X.index]]

    cohorts = {k: cohort_matrix(k) for k in COHORT}
    for k, m in cohorts.items():
        print(f"cohort {k}: {len(m)} tumours")
    D = load_deaths(2026)
    TOTAL = D["All sites"]

    rows_cov, rows_sum = [], []
    for vset in ["STRICT", "CORE"]:
        for stom in [False, True]:
            for T in TGRID:
                for use_bulk in [True, False]:
                    vsc, vbk, passv = evaluate(vset, stom, T, use_bulk)
                    qual = {}
                    for lab, row, lin, coh in SITES:
                        if lin not in qual:
                            q, _ = lineage_qual(lin, vsc, vbk, passv)
                            qual[lin] = [g for g in q.index[q.values] if isinstance(genes.loc[g, "tcga"], str)]
                    for thr in TUMOUR_THRS:
                        tot_best = tot_any = organ = 0.0
                        for lab, row, lin, coh in SITES:
                            if lin == "stomach" and not stom:
                                continue      # stomach counted only when treated as replaceable
                            deaths = site_deaths(D, row)
                            organ += deaths
                            qg = qual[lin]
                            if coh.startswith("lit:"):
                                f_best = float(coh[4:]) if qg else 0.0
                                f_any, best_g, n = f_best, (qg[0] if qg else ""), 0
                                nm = 0
                            else:
                                M = cohorts[coh]
                                n = len(M)
                                if qg:
                                    # EB++ leaves some genes without a value in some samples (whole sequencing
                                    # batches); a gene's positive share counts only tumours with a value for it
                                    V = M[[genes.loc[g, "tcga"] for g in qg]].to_numpy(dtype=float)
                                    has = ~np.isnan(V)
                                    pos = V >= thr
                                    nhas = has.sum(axis=0)
                                    fr = np.where(nhas > 0, pos.sum(axis=0) / np.maximum(nhas, 1), 0.0)
                                    j = int(np.argmax(fr))
                                    f_best, best_g = float(fr[j]), qg[j]
                                    # "any" over the tumours with a value for the best gene, so that any >= best
                                    nm = int(nhas[j])
                                    f_any = float(pos[has[:, j]].any(axis=1).mean()) if nm else 0.0
                                    if f_best > 0 and nm < n:
                                        print(f"{vset} stomach_repl={stom} T={T} bulk={use_bulk} thr={thr} {lab}: "
                                              f"best gene {best_g} has an EB++ value in {nm} of {n} tumours", flush=True)
                                else:
                                    f_best = f_any = 0.0
                                    best_g = ""
                                    nm = n
                            tot_best += deaths * f_best
                            tot_any += deaths * f_any
                            rows_cov.append(dict(vset=vset, stomach_replaceable=stom, T=T, use_bulk=use_bulk, thr=thr,
                                                 site=lab, deaths=deaths, n_tumours=n, n_measured=nm,
                                                 n_qual_genes=len(qg),
                                                 best_gene=best_g, frac_best=f_best, frac_any=f_any,
                                                 qual_genes=",".join(qg[:40])))
                        rows_sum.append(dict(vset=vset, stomach_replaceable=stom, T=T, use_bulk=use_bulk, thr=thr,
                                             calibrated_T=chosen[(vset, stom, use_bulk)], organ_deaths=organ,
                                             organ_share=100 * organ / TOTAL, deaths_best=tot_best,
                                             share_best=100 * tot_best / TOTAL, deaths_any=tot_any,
                                             share_any=100 * tot_any / TOTAL))
    cov = pd.DataFrame(rows_cov)
    cov.to_csv(RES / "coverage_by_site.tsv", sep="\t", index=False, float_format="%.6f")
    summ = pd.DataFrame(rows_sum)
    summ.to_csv(RES / "census_summary.tsv", sep="\t", index=False, float_format="%.6f")
    print(summ[summ["T"] == summ["calibrated_T"]].to_string())

    # gene-level table at the strict primary setting (STRICT, stomach vital, bulk check on)
    T = chosen[("STRICT", False, True)]
    vsc, vbk, passv = evaluate("STRICT", False, T)
    scv, bkv = vital_sets("STRICT", False)
    tab = pd.DataFrame({"vital_sc_max": vsc, "vital_sc_argmax": S[scv].idxmax(axis=1), "vital_bulk_max": vbk,
                        "vital_bulk_argmax": B[bkv].idxmax(axis=1), "pass_vital": passv, "tcga": genes["tcga"]})
    for lin in ["B", "plasma", "prostate", "breast", "ovary", "uterus", "cervix", "testis", "thyroid", "melanocyte",
                "pancreas", "stomach"]:
        q, lx = lineage_qual(lin, vsc, vbk, passv)
        tab["lin_" + lin] = lx.round(2)
        tab["qual_" + lin] = q
    tab.index.name = "sym"
    tab.sort_index().to_csv(RES / "genes_primary.tsv", sep="\t", float_format="%.3f")
    # single-cell expression of the control genes and of the genes discussed on the page (for the figures)
    show = list(CONTROLS_POS) + CONTROLS_NEG + ["CUZD1", "KISS1R", "CLDN18", "TSHR", "BTN1A1", "TYR", "CXCR5"]
    ctl = []
    for g in show:
        lin =CONTROLS_POS.get(g, {"ERBB2": "breast", "MSLN": "ovary", "FOLR1": "ovary", "FOLH1": "prostate",
                                   "CA9": "stomach", "GUCY2C": "stomach", "EPCAM": "breast", "CUZD1": "pancreas",
                                   "KISS1R": "pancreas", "CLDN18": "stomach", "TSHR": "thyroid", "BTN1A1": "breast",
                                   "TYR": "melanocyte", "CXCR5": "B"}.get(g))
        lx, kind = lineage_expr(lin)
        for stom in (False, True):
            scv, bkv = vital_sets("STRICT", stom)
            ctl.append(dict(gene=g, lineage=lin, stomach_replaceable=stom, lineage_max=lx[g], lineage_kind=kind,
                            vital_sc_max=S.loc[g, scv].max(), vital_sc_argmax=S.loc[g, scv].idxmax(),
                            vital_bulk_max=B.loc[g, bkv].max(), vital_bulk_argmax=B.loc[g, bkv].idxmax(),
                            vital_sc_above_20=";".join(sorted(c for c in scv if S.loc[g, c] > TGRID[-1])),
                            control=("positive" if g in CONTROLS_POS else "negative" if g in CONTROLS_NEG else "other")))
    pd.DataFrame(ctl).to_csv(RES / "control_genes.tsv", sep="\t", index=False, float_format="%.3f")
    # single-cell expression (nCPM) of the pancreatic genes discussed on the page in each pancreatic cell type
    panc = S.loc[["CUZD1", "KISS1R", "CLDN18"], LINEAGE_CT["pancreas"]]
    panc.index.name = "gene"
    panc.to_csv(RES / "pancreas_cell_types.tsv", sep="\t", float_format="%.3f")


if __name__ == "__main__":
    main()
