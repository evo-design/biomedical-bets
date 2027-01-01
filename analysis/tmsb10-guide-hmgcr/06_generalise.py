"""Do promoter seed matches knock down the matched gene in genome-wide Perturb-seq?

For every perturbation (guide pair) and every measured gene with a MANE Select TSS, take the strongest seed match of
either guide near that TSS (05_seed_scan_all.py). Window: seed of 12 nt or more with an NGG PAM at TSS +50..+300.
Distal control: the same seed rule 1-3 kb from the TSS (pairs that also have a 12-nt NGG seed within 1 kb are
removed). Excluded: the intended target and genes whose TSS lies within 10 kb of the intended target's TSS. A pair is
a hit when the matched gene's value ranks in the bottom 1% of all perturbations for that gene.

  k562    K562 genome-wide normalized pseudobulk (Replogle et al. 2022; z-scores against non-targeting cells)
  hct116  HCT116 X-Atlas/Orion pseudobulk (07_xaira_pseudobulk.py): log2(CPM + 1) against all non-targeting cells,
          perturbations with at least 20 cells, genes with at least 0.1 UMI per non-targeting cell

Outputs (results/): gen_<mode>_summary.tsv, gen_<mode>_strata.tsv, gen_<mode>_window_tuples.tsv; for k562 also
gen_k562_robustness.tsv. Control tuples go to DATA/tmsb10-guide-hmgcr/work/.
usage: python3 -I 06_generalise.py k562|hct116
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
sys.path.insert(0, str(A))
from paths import DATA  # noqa: E402
import seedlib as sl  # noqa: E402

DL = DATA / "tmsb10-guide-hmgcr" / "dl"
WORK = DATA / "tmsb10-guide-hmgcr" / "work"
RES = A / "results"
mode = sys.argv[1]
mane = sl.mane_select(DL / "mane" / "MANE.GRCh38.v1.5.summary.txt.gz").drop_duplicates("ens").set_index("ens")


def percentiles(X):
    return (stats.rankdata(X, axis=0, method="average") / X.shape[0]).astype(np.float32)


def load_hits(lib, perts, genes_ens):
    cols = ["pert", "guide", "ens", "rel", "PAM", "seed_len", "mm_2to20"]
    chunks = []
    for ch in pd.read_csv(WORK / "seed_hits_all.tsv.gz", sep="\t", usecols=["library"] + cols, chunksize=2_000_000):
        ch = ch[(ch.library == lib) & (ch.seed_len >= 10)]
        chunks.append(ch[cols])
    h = pd.concat(chunks, ignore_index=True)
    return h[h.pert.isin(set(perts)) & h.ens.isin(set(genes_ens))].reset_index(drop=True)


def analyze(X, perts, genes_ens, genes_sym, target_of, hits, out, hartman_pairs=None, hartman_sym=None, pair_alias=None):
    gi = {e: i for i, e in enumerate(genes_ens)}
    pi = {p: i for i, p in enumerate(perts)}
    P = percentiles(X)
    h = hits.copy()
    h["tgt"] = h.pert.map(target_of)
    n0 = len(h)
    h = h[h.tgt.isin(mane.index) & (h.ens != h.tgt)]
    tc = mane.loc[h.tgt, ["chrom", "tss"]].values
    oc = mane.loc[h.ens, ["chrom", "tss"]].values
    near = (tc[:, 0] == oc[:, 0]) & (np.abs(tc[:, 1].astype(np.int64) - oc[:, 1].astype(np.int64)) <= 10000)
    h = h[~near].copy()
    print(f"seed hits on measured genes {n0}; after target and 10-kb exclusion {len(h)}", flush=True)
    h["ngg"] = h.PAM.str[1:] == "GG"

    def tuples(sub):
        sub = sub.sort_values(["seed_len", "mm_2to20", "rel"], ascending=[False, True, True]).drop_duplicates(["pert", "ens"])
        r = np.array([pi[p] for p in sub.pert], dtype=np.int64)
        c = np.array([gi[e] for e in sub.ens], dtype=np.int64)
        return sub.assign(pct=P[r, c] if len(sub) else [], val=X[r, c] if len(sub) else [])

    s12 = h[(h.seed_len >= 12) & h.ngg]
    near1k = set(map(tuple, s12[s12.rel.abs() <= 1000][["pert", "ens"]].values))
    win = tuples(s12[s12.rel.between(50, 300)])
    ctl = s12[s12.rel.between(-3000, -1000) | s12.rel.between(1000, 3000)]
    ctl = tuples(ctl[[tuple(x) not in near1k for x in ctl[["pert", "ens"]].values]])
    kw, nw = int((win.pct <= 0.01).sum()), len(win)
    kc, nc = int((ctl.pct <= 0.01).sum()), len(ctl)
    res = dict(n_perturbations=len(perts), n_genes=len(genes_ens), window_n=nw, window_k_pct1=kw, window_rate=kw / nw,
               control_n=nc, control_k_pct1=kc, control_rate=kc / nc, rate_ratio=(kw / nw) / (kc / nc),
               fisher_p_window_vs_control=stats.fisher_exact([[kw, nw - kw], [kc, nc - kc]], alternative="greater")[1],
               expected_at_control_rate=nw * kc / nc, excess=kw - nw * kc / nc,
               window_hit_perturbations=int(win[win.pct <= 0.01].pert.nunique()),
               window_hit_genes=int(win[win.pct <= 0.01].ens.nunique()))
    res["decision"] = ("generalises" if (res["rate_ratio"] >= 3 and res["fisher_p_window_vs_control"] < 0.001 and kw >= 5)
                       else "does not generalise" if (res["rate_ratio"] < 1.5 or res["fisher_p_window_vs_control"] > 0.05)
                       else "weak")
    rows = []
    wall = h[h.rel.between(50, 300)]
    for lab, lo, hi in [("10", 10, 10), ("11", 11, 11), ("12", 12, 12), ("13", 13, 13), ("14-16", 14, 16), ("17-20", 17, 20)]:
        for pam, m in (("NGG", wall.ngg), ("NAG", ~wall.ngg)):
            s = wall[m].sort_values(["seed_len", "mm_2to20"], ascending=[False, True]).drop_duplicates(["pert", "ens"])
            s = tuples(s[s.seed_len.between(lo, hi)])
            rows.append(("seed length", lab, pam, len(s), int((s.pct <= 0.01).sum())))
    for lab, lo, hi in [("-1000..-301", -1000, -301), ("-300..-51", -300, -51), ("-50..+49", -50, 49), ("+50..+300", 50, 300),
                        ("+301..+1000", 301, 1000)]:
        s = tuples(s12[s12.rel.between(lo, hi)])
        rows.append(("position", lab, "NGG", len(s), int((s.pct <= 0.01).sum())))
    rows.append(("position", "1-3 kb control", "NGG", nc, kc))
    strata = pd.DataFrame(rows, columns=["stratum", "bin", "PAM", "n_pairs", "k_pct1"])
    strata["rate_pct1"] = strata.k_pct1 / strata.n_pairs

    # phenocopy: correlation of the perturbation's profile with the off-target gene's own knockdown profile
    var = np.nanvar(X, axis=0)
    top = np.argsort(-var, kind="stable")[:2000]
    rows_of = {}
    for p in perts:
        rows_of.setdefault(target_of.get(p), []).append(pi[p])
    win = win.copy()
    win["off_sym"] = [genes_sym[gi[e]] for e in win.ens]
    win["tgt_sym"] = win.tgt.map(mane.symbol)
    pr = []
    for r in win.itertuples():
        if r.pct > 0.01 or r.ens not in rows_of:
            pr.append(np.nan)
            continue
        prof = X[rows_of[r.ens]][:, top].mean(axis=0)
        keep = np.array([genes_ens[j] not in (r.ens, r.tgt) for j in top])
        pr.append(float(np.corrcoef(X[pi[r.pert], top][keep], prof[keep])[0, 1]))
    win["phenocopy_r"] = pr
    if hartman_pairs is not None:
        win["in_hartman_candidates"] = [((pair_alias or {}).get(p, p), e) in hartman_pairs for p, e in zip(win.pert, win.ens)]
        hit = win[win.pct <= 0.01]
        res["hits_in_hartman_candidates"] = int(hit.in_hartman_candidates.sum())
        pc = hit[hit.phenocopy_r >= 0.3]
        res["phenocopy_hits_r03"] = int(len(pc))
        res["phenocopy_hits_r03_not_in_hartman"] = int((~pc.in_hartman_candidates).sum())
        res["phenocopy_evaluable"] = int(hit.phenocopy_r.notna().sum())
    if hartman_sym is not None:
        win["in_hartman_seed_hits"] = [(t, o) in hartman_sym for t, o in zip(win.tgt_sym, win.off_sym)]
    win.sort_values(["val", "pert", "ens"]).to_csv(RES / f"gen_{out}_window_tuples.tsv", sep="\t", index=False, float_format="%.6g")
    ctl.sort_values(["pert", "ens"]).to_csv(WORK / f"gen_{out}_control_tuples.tsv", sep="\t", index=False, float_format="%.6g")
    strata.to_csv(RES / f"gen_{out}_strata.tsv", sep="\t", index=False, float_format="%.6g")
    pd.Series(res).to_csv(RES / f"gen_{out}_summary.tsv", sep="\t", header=False)
    print(pd.Series(res).to_string())
    print(strata.to_string())
    return win, ctl


if mode == "k562":
    import anndata as ad
    B = ad.read_h5ad(DL / "gwps" / "K562_gwps_normalized_bulk_01.h5ad")
    perts_all = B.obs_names.astype(str).values
    ctrl = np.array(["non-targeting" in p for p in perts_all])
    X = np.asarray(B.X, dtype=np.float32)[~ctrl]
    perts = perts_all[~ctrl]
    genes_ens = (B.var["gene_id"] if "gene_id" in B.var else B.var_names).astype(str).values  # var_names are Ensembl IDs
    genes_sym = B.var["gene_name"].astype(str).values
    print(B.shape, "non-targeting", int(ctrl.sum()), flush=True)
    lib = pd.read_csv(DL / "lib" / "sgrna_replogle.csv")
    target_of = dict(zip(lib["unique sgRNA pair ID"], lib["ensembl gene id"]))
    alias = dict(zip(lib["unique sgRNA pair ID"], lib.sgID_A + "|" + lib.sgID_B))
    hc = pd.read_csv(DL / "hartman" / "replogle_k562_2kb_filt_no_lfc_cutoff_off_target_candidates.csv.gz",
                     usecols=["guide_id", "offtarget_ensembl"])
    hs = pd.read_csv(DL / "hartman" / "K562_seed_hits.tsv", sep="\t")
    hits = load_hits("K562", perts, genes_ens)
    win, ctl = analyze(X, perts, genes_ens, genes_sym, target_of, hits, "k562",
                       set(zip(hc.guide_id, hc.offtarget_ensembl)), set(zip(hs.guide.str.split(" ").str[0], hs.gene)), alias)
    # robustness: weak-global perturbations; within-perturbation comparison
    obs = B.obs.copy()
    obs.index = obs.index.astype(str)
    ad_deg = obs.loc[~ctrl, "anderson_darling_counts"]
    med = float(ad_deg.median())
    rob = [("median_AD_DEG_count", med)]
    for lab, keepf in [("weak", lambda d: obs.loc[d.pert, "anderson_darling_counts"].values < med),
                       ("strong", lambda d: obs.loc[d.pert, "anderson_darling_counts"].values >= med)]:
        ww, cc = win[keepf(win)], ctl[keepf(ctl)]
        kw, nw, kc, nc = int((ww.pct <= .01).sum()), len(ww), int((cc.pct <= .01).sum()), len(cc)
        rob += [(f"{lab}_window_k", kw), (f"{lab}_window_n", nw), (f"{lab}_control_k", kc), (f"{lab}_control_n", nc),
                (f"{lab}_fisher_p", stats.fisher_exact([[kw, nw - kw], [kc, nc - kc]], alternative="greater")[1])]
    both = sorted(set(win.pert) & set(ctl.pert))
    wm, cm = win.groupby("pert").pct.median(), ctl.groupby("pert").pct.median()
    d = np.array([(wm[p], cm[p]) for p in both])
    rob += [("paired_n", len(both)), ("paired_window_lower", int((d[:, 0] < d[:, 1]).sum())),
            ("paired_median_window", float(np.median(d[:, 0]))), ("paired_median_control", float(np.median(d[:, 1]))),
            ("paired_wilcoxon_p", float(stats.wilcoxon(d[:, 0], d[:, 1], alternative="less").pvalue))]
    pd.DataFrame(rob, columns=["key", "value"]).to_csv(RES / "gen_k562_robustness.tsv", sep="\t", index=False, float_format="%.6g")
    print(pd.DataFrame(rob).to_string())
elif mode == "hct116":
    pb = np.load(WORK / "xaira_pb.npy", mmap_mode="r")
    pt = pd.read_csv(WORK / "xaira_pert.tsv", sep="\t")
    G = pd.read_csv(WORK / "xaira_genes.tsv", sep="\t")
    ctrl_all = (pt.gene_target == "Non-Targeting").values
    ntc = np.asarray(pb[ctrl_all].sum(axis=0), dtype=np.float64)
    ntc_tot, ntc_cells = pt.total_umis[ctrl_all].sum(), pt.n_cells[ctrl_all].sum()
    expr = (ntc / ntc_cells) >= 0.1
    keep = (pt.n_cells.values >= 20) & ~ctrl_all
    print("HCT116 perturbations with >=20 cells:", int(keep.sum()), "; expressed genes", int(expr.sum()), flush=True)
    Xc = np.asarray(pb[np.where(keep)[0]][:, expr], dtype=np.float64)
    tot = pt.total_umis.values[keep]
    X = np.log2((Xc / tot[:, None] * 1e6 + 1) / ((ntc[expr] / ntc_tot) * 1e6 + 1)).astype(np.float32)
    perts = pt.perturbation.values[keep]
    lib = pd.read_csv(DL / "lib" / "xaira_guide_library.csv")
    target_of = dict(zip(lib.id_ab, lib.target_gene_id))
    hc = pd.read_csv(DL / "hartman" / "xaira_hct116_2kb_filt_no_lfc_cutoff_off_target_candidates.csv.gz",
                     usecols=["guide_id", "offtarget_ensembl"])
    sym2ens = dict(zip(G.gene_name, G.ensembl_id))
    hp = set(zip(hc.guide_id, hc.offtarget_ensembl.map(lambda x: sym2ens.get(x, x))))
    genes_ens = G.ensembl_id.values[expr]
    hits = load_hits("HCT116", perts, genes_ens)
    analyze(X, perts, genes_ens, G.gene_name.values[expr], target_of, hits, "hct116", hp, None, None)
else:
    raise SystemExit("usage: 06_generalise.py k562|hct116")
