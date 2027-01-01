#!/usr/bin/env python3
"""Step 3: collect every number shown on the page into numbers.json (rounded as displayed).
Effects are aligned to the allele that raises pulse pressure at each signal (signal 1: rs494144 T, the reference allele;
signal 2: rs2289125 C, the alternative allele) and expressed as z = beta / SE."""
import json
from pathlib import Path

import pandas as pd

A = Path(__file__).resolve().parent
RES = A / "results"


def r(x, n):
    return round(float(x), n)


def sig(x, n=2):
    return float(f"{x:.{n}g}")


def main():
    ot = json.loads((RES / "ot_nox4.json").read_text())
    ld = pd.read_csv(RES / "ld.tsv", sep="\t")
    prot = pd.read_csv(RES / "ukbppp_proteins.tsv", sep="\t")
    co = pd.read_csv(RES / "pp_coloc_ot.tsv", sep="\t")
    cl = pd.read_csv(RES / "pp_clpp.tsv", sep="\t")  # one row per pair of sets with at least one shared variant
    nq = pd.read_csv(RES / "nox4_qtl_sets.tsv", sep="\t")
    S = ot["signals"]
    n = {}
    flip = {1: -1.0, 2: 1.0}  # sign that aligns the reported (alternative-allele) effect to the PP-raising allele
    for s in (1, 2):
        for k in ("pp", "mertk"):
            x = S[f"s{s}_{k}"]
            n[f"s{s}_{k}_p"] = sig(x["p"])
            n[f"s{s}_{k}_z_aligned"] = r(flip[s] * x["beta"] / x["se"], 1)
            n[f"s{s}_{k}_pip"] = r(x["pip"], 2)
            n[f"s{s}_{k}_sign_reported"] = 1 if x["beta"] > 0 else -1
        n[f"s{s}_concordant"] = int(n[f"s{s}_pp_sign_reported"] == n[f"s{s}_mertk_sign_reported"])
    n["n_signals_concordant"] = n["s1_concordant"] + n["s2_concordant"]
    n["pp_n"] = int(S["s1_pp"]["n"])
    n["ukbppp_n_mertk"] = int(S["s1_mertk"]["n"])
    n["rs564699_pp_pip"] = r(ot["rs564699_pp"]["pip"], 2)
    n["rs564699_mertk_pip"] = r(ot["rs564699_mertk"]["pip"], 2)
    n["rs564699_mertk_p"] = sig(ot["rs564699_mertk"]["p"])
    n["rs564699_pp_p"] = sig(ot["rs564699_pp"]["p"])
    n["pp_sets_in_window"] = ot["pp_sets_in_window"]
    n["mertk_sets_in_window"] = ot["mertk_sets_in_window"]
    n["n_sets_window"] = ot["n_sets_window"]
    n["window_flank_kb"] = 500
    # proteins: signal 1 (lead rs494144) and signal 2 (rs2289125), lead-variant rows
    for s, rs in ((1, "rs494144"), (2, "rs2289125")):
        x = prot[prot.rsid == rs]
        n[f"s{s}_n_proteins"] = int(x.protein.nunique())
        for t in x.itertuples():
            n[f"s{s}_{t.protein.lower()}_p"] = sig(t.p)
            n[f"s{s}_{t.protein.lower()}_z_aligned"] = r(flip[s] * t.reportedBeta / t.reportedStandardError, 1)
    n["s1_sema_trio_max_p"] = sig(prot[(prot.rsid == "rs494144") & prot.protein.isin(["SEMA3F", "SEMA4C", "CLEC4G"])].p.max())
    # colocalisation H4 with pulse pressure
    for s in (1, 2):
        y = co[(co.signal == s) & (co.projectId == "UKB_PPP_EUR")]
        for t in y.itertuples():
            n[f"s{s}_h4_{t.traitFromSource.split(':')[0].lower()}"] = r(t.h4, 3)
            n[f"s{s}_clpp_{t.traitFromSource.split(':')[0].lower()}"] = r(t.clpp, 2)
        n[f"s{s}_h4_ukbppp_min"] = r(y.h4.min(), 2)
    n["s1_h4_mertk_2dp"] = r(n["s1_h4_mertk"], 2)
    n["s2_h4_mertk_2dp"] = r(n["s2_h4_mertk"], 2)
    for s in (1, 2):
        hh = co[(co.signal == s) & co.traitFromSource.fillna("").str.contains("height", case=False)]
        n[f"s{s}_h4_height_max"] = r(hh.h4.max(), 3)
    z = co[(co.signal == 2) & (co.gene == "NOX4")]
    n["s2_h4_nox4_max"] = r(z.h4.max(), 3)
    n["s1_n_nox4_coloc_rows"] = int(((co.signal == 1) & (co.gene == "NOX4")).sum())
    # Circulating-protein credible sets outside UK Biobank PPP that contain a lead variant. These come from GWAS Catalog
    # top hits fine-mapped with PICS (Koprulu et al. 2026, a meta-analysis that includes UK Biobank); the catalog
    # records give no effect allele ("?"), so their signs are not used for direction and they are reported apart.
    sw = pd.read_csv(RES / "sets_with_leads.tsv", sep="\t")
    gc = sw[(sw.projectId == "GCST") & sw.traitFromSource.fillna("").str.startswith("Circulating")]
    n["gcst_protein_studies"] = sorted(gc.studyId.unique())
    km = gc[(gc.traitFromSource == "Circulating MERTK levels") & (gc.rsid == "rs494144")].iloc[0]
    n["koprulu_mertk_n"] = int(km.nSamples)
    n["koprulu_mertk_s1_p"] = sig(km.pValueMantissa * 10 ** km.pValueExponent)
    kc = co[(co.signal == 1) & (co.studyId == km.studyId)].iloc[0]
    n["koprulu_mertk_s1_h4"] = r(kc.h4, 3)
    n["koprulu_mertk_s1_platform_sign_vs_pp"] = int(kc.betaRatioSignAverage)
    n["n_gcst_mertk_sets_s2"] = int(((gc.traitFromSource == "Circulating MERTK levels") & (gc.rsid == "rs2289125")).sum())
    # protein and pulse-pressure credible sets led elsewhere in the window (results/window_sets.tsv)
    ws = pd.read_csv(RES / "window_sets.tsv", sep="\t")
    sig_ids = {S[k]["credibleSetId"] for k in ("s1_pp", "s2_pp", "s1_mertk", "s2_mertk")}
    om = ws[(ws.protein == "MERTK") & ~ws.id.isin(sig_ids)]
    n["mertk_other_sets"] = int(len(om))
    n["mertk_other_lead_positions"] = sorted(om.lead_position.astype(int).tolist())
    n["mertk_other_sets_sharing_pp_variant"] = int((om.shared_any_pp > 0).sum())
    # pulse-pressure sets other than the two signals, and whether they share a variant with any MERTK set
    third = ws[(ws.protein == "pulse pressure") & ~ws.id.isin(sig_ids)]
    n["pp_other_sets"] = int(len(third))
    n["pp_other_lead_positions"] = sorted(third.lead_position.astype(int).tolist())
    n["pp_other_sets_sharing_mertk_variant"] = int((third.shared_any_mertk > 0).sum())
    # SEMA3F and SEMA4C sets led at a MERTK lead outside the two signals
    sm = ws[ws.protein.isin(["SEMA3F", "SEMA4C"]) & ws.lead_position.isin(om.lead_position)]
    n["sema_sets_at_other_mertk_lead"] = sorted(sm.protein.tolist())
    n["sema_other_mertk_lead_position"] = sorted(set(sm.lead_position.astype(int)))
    n["sema_other_mertk_lead_shares_pp"] = int((sm.shared_any_pp > 0).sum())
    # CLEC4G set that does not contain rs494144: its lead and overlap with the second MERTK set
    c2 = ws[(ws.protein == "CLEC4G") & (ws.shared_s1_pp == 0) & (ws.shared_s1_mertk == 0)]
    if len(c2) != 1:
        raise SystemExit(f"expected one CLEC4G set outside signal 1, found {len(c2)}")
    c2 = c2.iloc[0]
    n["clec4g_set2_lead_position"] = int(c2.lead_position)
    n["clec4g_set2_p"] = sig(10 ** c2.top_log10p)
    n["clec4g_set2_clpp_s2_mertk"] = r(c2.clpp_s2_mertk, 2)
    n["clec4g_set2_shared_s2_pp"] = int(c2.shared_s2_pp)
    # NOX4 molecular QTLs containing rs2289125
    nr = nq[nq.beta_rs2289125.notna()].copy()
    n["n_nox4_qtl_sets"] = ot["n_nox4_qtl_sets"]
    n["n_nox4_qtl_with_rs2289125"] = int(len(nr))
    n["n_nox4_qtl_s1_clpp_ge001"] = ot["n_nox4_qtl_sets_clpp_s1_ge001"]
    # NOX4 QTL sets sharing at least one variant with the first pulse-pressure set (pp_clpp.tsv lists only such pairs)
    s1_shared = cl[(cl.signal == 1) & (cl.n_shared > 0)].credibleSetId_o
    n["n_nox4_qtl_s1_any_shared_variant"] = int(nq.id.isin(s1_shared).sum())
    aorta = nr[nr.studyId.str.contains("tx_artery_aorta_enst00000393282")].iloc[0]
    n["nox4_aorta_tx_beta"] = r(aorta.beta_rs2289125, 2)
    n["nox4_aorta_tx_p"] = sig(aorta.p_rs2289125)
    n["nox4_aorta_tx_clpp"] = r(aorta.clpp_pp_s2, 2)
    up = nr[nr.studyId.str.contains("txrev_artery_aorta")].iloc[0]
    n["nox4_aorta_upstream_beta"] = r(up.beta_rs2289125, 2)
    n["nox4_aorta_upstream_p"] = sig(up.p_rs2289125)
    n["n_nox4_down"] = int((nr.beta_rs2289125 < 0).sum())
    n["n_nox4_up"] = int((nr.beta_rs2289125 > 0).sum())
    n["nox4_best_clpp"] = r(ot["nox4_best_s2"]["clpp"], 2)
    n["nox4_qtl_s2_clpp_min"] = r(nr.clpp_pp_s2.min(), 2)   # weakest CLPP among the sets containing rs2289125
    # linkage disequilibrium
    def ldv(a, b, k):
        x = ld[((ld.variant1 == a) & (ld.variant2 == b)) | ((ld.variant1 == b) & (ld.variant2 == a))]
        return float(x[k].iloc[0])
    n["r2_rs564699_rs2289125"] = r(ldv("rs564699", "rs2289125", "r2"), 3)
    n["r2_rs494144_rs2289125"] = r(ldv("rs494144", "rs2289125", "r2"), 3)
    n["dprime_rs564699_rs2289125"] = r(ldv("rs564699", "rs2289125", "d_prime"), 2)
    n["dprime_rs494144_rs2289125"] = r(ldv("rs494144", "rs2289125", "d_prime"), 2)
    n["r2_rs494144_rs564699"] = r(ldv("rs494144", "rs564699", "r2"), 2)
    pos = ot["lead_positions"]
    n["signal_distance_kb"] = r((pos["rs2289125"] - pos["rs494144"]) / 1000, 0)
    nx = ot["nox4_location"]
    n["rs2289125_from_nox4_start_kb"] = r((nx[2] - pos["rs2289125"]) / 1000, 0)
    n["rs494144_from_nox4_start_kb"] = r((nx[2] - pos["rs494144"]) / 1000, 0)
    (A / "numbers.json").write_text(json.dumps(n, indent=1, sort_keys=True) + "\n")
    print(json.dumps(n, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
