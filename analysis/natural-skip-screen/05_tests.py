"""Step 05. Calibration of natural skipping against ASO-targeted exons, sensitivity analyses, clinical exons, the
DMD Becker/Duchenne comparison and the CFTR deletion screen.

Background: in-frame internal coding exons of disease genes other than the 14 positives.
Tests: one-sided Fisher exact test (positives more often flagged than background), exact (Clopper-Pearson) 95%
interval for the positive share; one-sided Mann-Whitney tests as stated per table.

Outputs (results/): calibration.tsv, positives.tsv, background_summary.tsv, clinical_exons.tsv, dmd_test.tsv,
cftr.tsv, negative_set.tsv, background_exons.tsv.gz (for figures)
"""
import numpy as np
import pandas as pd
from scipy.stats import binomtest, fisher_exact, mannwhitneyu, spearmanr

from common import (BIG, DMD_EXONS, LOW_PSI, NEG_PSI, POWER_READS, RES, pos_frame, read_tsv, write_tsv)

KEY = ["transcript_id", "exon_number"]


def calib(label, P, B, flag):
    kp, n_p = int(P[flag].sum()), len(P)
    kb, n_b = int(B[flag].sum()), len(B)
    orr, p = fisher_exact([[kp, n_p - kp], [kb, n_b - kb]], alternative="greater")
    ci = binomtest(kp, n_p).proportion_ci(method="exact")
    return dict(analysis=label, flag=flag, pos_k=kp, pos_n=n_p, pos_frac=kp / n_p, pos_ci_low=ci.low,
                pos_ci_high=ci.high, bg_k=kb, bg_n=n_b, bg_frac=kb / n_b, odds_ratio=orr, p_one_sided=p,
                max_enrichment=ci.high / (kb / n_b))


def main():
    A = read_tsv(BIG / "exon_annot.tsv.gz", usecols=["transcript_id", "gene", "in_frame", "disease_gene"])
    write_tsv(pd.DataFrame({"quantity": ["n_transcripts_with_internal_exons", "n_internal_coding_exons",
                                         "n_inframe_exons", "n_disease_genes", "n_inframe_disease_exons"],
                            "value": [A.transcript_id.nunique(), len(A), int(A.in_frame.sum()),
                                      A.loc[A.disease_gene, "gene"].nunique(),
                                      int((A.in_frame & A.disease_gene).sum())]}), RES / "exon_counts.tsv")
    E = read_tsv(BIG / "exon_psi.tsv.gz")
    pos = pos_frame()
    # positives in literature numbering (COL7A1 = MANE exon N+1) and as first numbered (MANE exon = literature N)
    pos_lit = pos.merge(E, on=["gene", "exon_number"], how="left", validate="1:1")
    if pos_lit.transcript_id.isna().any() or not pos_lit.in_frame.all():
        raise SystemExit("a positive exon is missing or not in frame")
    pos_raw = pos.assign(exon_number=pos.lit_exon).merge(E, on=["gene", "exon_number"], how="left")
    ifd = E[E.in_frame & E.disease_gene].copy()
    lit_keys = set(map(tuple, pos_lit[KEY].values))
    raw_keys = set(map(tuple, pos_raw[KEY].values))
    in_lit = ifd[KEY].apply(tuple, axis=1).isin(lit_keys)
    in_raw = ifd[KEY].apply(tuple, axis=1).isin(raw_keys)
    B = ifd[~in_lit]
    Braw = ifd[~in_raw]
    print(f"in-frame internal exons of disease genes: {len(ifd)}; background: {len(B)}")

    rows = [calib("main", pos_lit, B, "robust"),
            calib("detected only", pos_lit, B, "detected"),
            calib("rule as worded (PSI only)", pos_lit, B, "robust_written"),
            calib("tissues only (no cell lines)", pos_lit, B, "robust_tis"),
            calib("COL7A1 as first numbered (MANE 73, 80, 105)", pos_raw, Braw, "robust"),
            calib("COL7A1 as first numbered, detected only", pos_raw, Braw, "detected"),
            calib("background with >= 10 P/LP truncating variants", pos_lit, B[B.plp_trunc >= 10], "robust"),
            calib("background with >= 1 P/LP truncating variant", pos_lit, B[B.plp_trunc >= 1], "robust"),
            calib("positives with experimental bypass evidence", pos_lit[pos_lit.bypass_tested], B, "robust")]
    # leave-one-out over positives (robust share and p)
    for i in range(len(pos_lit)):
        r = calib(f"leave out {pos_lit.gene[i]} {pos_lit.lit_exon[i]}", pos_lit.drop(index=i), B, "robust")
        rows.append(r)
    C = pd.DataFrame(rows)
    write_tsv(C, RES / "calibration.tsv", float_format="%.10g")
    print(C[["analysis", "pos_k", "pos_n", "bg_k", "bg_n", "bg_frac", "odds_ratio", "p_one_sided"]].head(9).to_string())

    cols = ["gene", "lit_exon", "exon_number", "kind", "bypass_tested", "refseq", "coding_len", "S_total", "I_total",
            "S_n2", "pooled_psi", "max_psi_50", "max_psi_tissue", "detected", "robust", "robust_written",
            "robust_tis", "plp_trunc"]
    write_tsv(pos_lit[cols], RES / "positives.tsv", float_format="%.10g")

    # how common near-zero skipping is: well-covered exons with pooled PSI < 0.1%
    pw_p = pos_lit[pos_lit.I_total >= POWER_READS]
    pw_b = B[B.I_total >= POWER_READS]
    S = pd.DataFrame([dict(set="positives", n=len(pos_lit), powered=len(pw_p), low=int((pw_p.pooled_psi < LOW_PSI).sum())),
                      dict(set="background", n=len(B), powered=len(pw_b), low=int((pw_b.pooled_psi < LOW_PSI).sum()))])
    S["low_frac"] = S.low / S.powered
    mw = mannwhitneyu(pos_lit.max_psi_50, B.max_psi_50, alternative="greater")
    S["mwu_max_psi_p_greater"] = [mw.pvalue, np.nan]
    S["median_max_psi_50"] = [pos_lit.max_psi_50.median(), B.max_psi_50.median()]
    S["median_pooled_psi"] = [pos_lit.pooled_psi.median(), B.pooled_psi.median()]
    write_tsv(S, RES / "background_summary.tsv", float_format="%.10g")
    print(S.to_string())
    write_tsv(B[KEY + ["gene", "pooled_psi", "max_psi_50", "I_total", "detected", "robust"]].sort_values(KEY),
              RES / "background_exons.tsv.gz", float_format="%.10g")

    # negative set: exons with a pathogenic in-frame indel or >= 3 pathogenic missense variants
    neg = (ifd.plp_inframe >= 1) | (ifd.plp_missense >= 3)
    a, b = ifd[neg & ~in_lit], ifd[~neg & ~in_lit]
    mw = mannwhitneyu(a.max_psi_50, b.max_psi_50, alternative="less")
    N = pd.DataFrame([dict(n_neg=len(a), n_other=len(b), neg_frac_ge10=(a.max_psi_50 >= NEG_PSI).mean(),
                           other_frac_ge10=(b.max_psi_50 >= NEG_PSI).mean(), mwu_p_less=mw.pvalue,
                           neg_robust=a.robust.mean(), other_robust=b.robust.mean())])
    write_tsv(N, RES / "negative_set.tsv", float_format="%.10g")
    print(N.to_string())

    # clinical exons: COL7A1 under both numberings, DMD in skeletal muscle, USH2A
    T = read_tsv(BIG / "exon_tissue_psi.tsv.gz")
    rows = []
    col = E[E.gene == "COL7A1"].set_index("exon_number")
    for lit in (73, 80, 105):
        for mane, numbering in ((lit + 1, "literature"), (lit, "first numbered")):
            r = col.loc[mane]
            rows.append(dict(gene="COL7A1", exon=lit if numbering == "literature" else lit - 1, mane_exon=mane,
                             numbering=numbering, tissue="all", S=int(r.S_total), I=r.I_total, psi=r.pooled_psi,
                             coding_len=int(r.coding_len), in_frame=bool(r.in_frame)))
    dmd = E[E.gene == "DMD"].set_index("exon_number")
    for ex in DMD_EXONS:
        t = T[(T.transcript_id == dmd.loc[ex, "transcript_id"]) & (T.exon_number == ex) & (T.smtsd == "Muscle - Skeletal")]
        rows.append(dict(gene="DMD", exon=ex, mane_exon=ex, numbering="literature", tissue="Muscle - Skeletal",
                         S=int(t.S.sum()), I=float(t.I.sum()), psi=float(t.S.sum() / (t.S.sum() + t.I.sum())),
                         coding_len=int(dmd.loc[ex, "coding_len"]), in_frame=bool(dmd.loc[ex, "in_frame"])))
    u = E[(E.gene == "USH2A") & (E.exon_number == 13)].iloc[0]
    rows.append(dict(gene="USH2A", exon=13, mane_exon=13, numbering="literature", tissue="all", S=int(u.S_total),
                     I=u.I_total, psi=u.pooled_psi, coding_len=int(u.coding_len), in_frame=bool(u.in_frame)))
    for g, ex in (("KCNH2", 6), ("NF1", 17)):
        u = E[(E.gene == g) & (E.exon_number == ex)].iloc[0]
        rows.append(dict(gene=g, exon=ex, mane_exon=ex, numbering="literature", tissue="all", S=int(u.S_total),
                         I=u.I_total, psi=u.pooled_psi, coding_len=int(u.coding_len), in_frame=bool(u.in_frame)))
    CL = pd.DataFrame(rows)
    write_tsv(CL, RES / "clinical_exons.tsv", float_format="%.10g")
    print(CL.to_string())

    # DMD natural experiment: muscle skip PSI of the exon carrying each Becker-only or Duchenne-only variant
    V = read_tsv(RES / "dmd_variants.tsv")
    m = T[(T.transcript_id == dmd.transcript_id.iloc[0]) & (T.smtsd == "Muscle - Skeletal")][
        ["exon_number", "S", "I", "psi"]].sort_values("exon_number")
    write_tsv(m, RES / "dmd_muscle_psi.tsv", float_format="%.10g")
    m = m[["exon_number", "psi"]]
    V = V.merge(m, on="exon_number", how="left").merge(
        dmd.reset_index()[["exon_number", "in_frame"]], on="exon_number", how="left")
    V["psi"] = V.psi.fillna(0.0)
    rows = []
    for sub, d in (("all internal exons", V), ("in-frame exons", V[V.in_frame]), ("out-of-frame exons", V[~V.in_frame])):
        b, q = d[d.label == "Becker"].psi, d[d.label == "Duchenne"].psi
        # exon-level version (variants in one exon share its skip share): across exons with any labeled variant,
        # does the Becker-only fraction rise with the exon's skip share?
        g = d.groupby("exon_number").agg(nb=("label", lambda s: int((s == "Becker").sum())), n=("label", "size"),
                                         psi=("psi", "first"))
        rho = spearmanr(g.psi, g.nb / g.n)
        rows.append(dict(subset=sub, n_becker=len(b), n_duchenne=len(q), n_exons_becker=d[d.label == "Becker"].exon_number.nunique(),
                         median_becker=b.median(), median_duchenne=q.median(), mean_becker=b.mean(), mean_duchenne=q.mean(),
                         mwu_p_greater=mannwhitneyu(b, q, alternative="greater").pvalue, n_exons=len(g),
                         exon_spearman_rho=rho.statistic,
                         exon_spearman_p_greater=rho.pvalue / 2 if rho.statistic > 0 else 1 - rho.pvalue / 2))
    D = pd.DataFrame(rows)
    write_tsv(D, RES / "dmd_test.tsv", float_format="%.10g")
    print(D.to_string())

    # CFTR: the 13 in-frame (symmetrical) internal exons against a published deletion screen, in which only the
    # isoforms lacking exon 23 or 24 (and the 25-26 pair) responded to modulators
    cf = E[(E.gene == "CFTR") & E.in_frame].sort_values("exon_number")[
        ["exon_number", "coding_len", "S_total", "I_total", "pooled_psi", "max_psi_50", "max_psi_tissue", "robust"]].copy()
    cf["responsive_deletion"] = cf.exon_number.isin([23, 24])
    k = [[int((cf.robust & cf.responsive_deletion).sum()), int((cf.robust & ~cf.responsive_deletion).sum())],
         [int((~cf.robust & cf.responsive_deletion).sum()), int((~cf.robust & ~cf.responsive_deletion).sum())]]
    cf["fisher_p_two_sided"] = fisher_exact(k)[1]
    write_tsv(cf, RES / "cftr.tsv", float_format="%.10g")
    print(cf.to_string())


if __name__ == "__main__":
    main()
