#!/usr/bin/env python3
"""Step 3: collect every number shown on the page into numbers.json (rounded as displayed)."""
import json
from pathlib import Path

import pandas as pd

A = Path(__file__).resolve().parent
RES = A / "results"


def r(x, n):
    return round(float(x), n)


def main():
    ot = json.loads((RES / "ot_locus.json").read_text())
    hpa = json.loads((RES / "hpa.json").read_text())
    gk = pd.read_csv(RES / "gwas_sets.tsv", sep="\t")
    d = pd.read_csv(RES / "direction_c3orf85.tsv", sep="\t")
    lv = pd.read_csv(RES / "lead_variant_effects.tsv", sep="\t")
    pips = pd.read_csv(RES / "locus_pips.tsv", sep="\t")

    ratio = d.traitFromSource.str.contains("percentage", case=False)
    lg = lv[lv.studyType == "gwas"]
    lg_ratio = lg.traitFromSource.str.contains("percentage", case=False)
    lg_b = lg[lg.reportedBeta.notna()]
    lg_b_ratio = lg_b.traitFromSource.str.contains("percentage", case=False)
    largest = gk.sort_values("nSamples", ascending=False).iloc[0]
    exon = ot["best_pair_C3orf85"]["studyId"].split("_")[-2:]
    gw = pips[pips.track == "gwas"]

    n = {
        "window_flank_kb": 500,
        "n_sets_window": ot["n_sets_window"],
        "n_qtl_sets_window": ot["n_qtl_sets_window"],
        "n_qtl_genes_window": ot["n_qtl_genes_window"],
        "n_qtl_genes_sharing_variants": ot["n_qtl_genes_sharing_variants"],
        "n_gwas_sets_c3orf85_top_any_trait": ot["n_gwas_sets_c3orf85_top_any_trait"],
        "n_sets": ot["n_sets"],
        "n_traits": ot["n_traits"],
        "n_publications": int(gk.publicationFirstAuthor.nunique()),
        "largest_n": int(largest.nSamples),
        "largest_author": str(largest.publicationFirstAuthor),
        "largest_l2g_c3orf85": r(largest.L2G_C3orf85, 2),
        "l2g_c3orf85_min": r(ot["l2g_C3orf85_min"], 2),
        "l2g_c3orf85_max": r(ot["l2g_C3orf85_max"], 2),
        "l2g_c3orf85_median": r(ot["l2g_C3orf85_median"], 2),
        "l2g_morc1_min": r(ot["l2g_MORC1_min"], 2),
        "l2g_morc1_max": r(ot["l2g_MORC1_max"], 2),
        "l2g_morc1_median": r(ot["l2g_MORC1_median"], 2),
        "l2g_second_morc1_sets": int(ot["second_l2g_counts"].get("MORC1", 0)),
        "l2g_linc00488_sets_scored": ot["l2g_LINC00488_n"],
        "n_hdl_sets_window": ot["n_hdl_sets_window"],
        "n_hdl_sets_near": ot["n_hdl_sets_near"],
        "n_hdl_sets_near_c3orf85_top": ot["n_hdl_sets_near_c3orf85_top"],
        "n_hdl_sets_near_other_top": len(ot["hdl_sets_near_other_top"]),
        "n_hdl_sets_near_other_top_with_lead": sum(x["has_lead"] for x in ot["hdl_sets_near_other_top"]),
        "hdl_sets_near_other_top_genes": sorted({str(x["topL2G"]) for x in ot["hdl_sets_near_other_top"]}),
        "l2g_biotypes_window": ot["l2g_biotypes_window"],
        "clpp_c3orf85": r(ot["max_clpp_C3orf85"], 4),
        "clpp_c3orf85_3dp": r(ot["max_clpp_C3orf85"], 3),
        "clpp_linc00488": r(ot["max_clpp_LINC00488"], 4),
        "clpp_linc00488_3dp": r(ot["max_clpp_LINC00488"], 3),
        "clpp_morc1": r(ot["max_clpp_MORC1"], 4),
        "clpp_morc1_sig": float(f"{ot['max_clpp_MORC1']:.2g}"),
        "clpp_ratio_c3orf85_linc00488": r(ot["max_clpp_C3orf85"] / ot["max_clpp_LINC00488"], 1),
        "clpp_ratio_c3orf85_morc1": int(round(ot["max_clpp_C3orf85"] / ot["max_clpp_MORC1"])),
        "clpp_pairs_ge001_c3orf85": int(pd.read_csv(RES / "clpp_gene_max.tsv", sep="\t").set_index("qtlGene").loc["C3orf85", "n_pairs_ge001"]),
        "clpp_threshold": 0.01,
        "n_c3orf85_qtl_sets": ot["n_c3orf85_qtl_sets"],
        "n_c3orf85_qtl_sets_clpp_ge001": ot["n_c3orf85_qtl_sets_clpp_ge001"],
        "best_c3orf85_qtl_n_shared": int(ot["best_pair_C3orf85"]["n_shared"]),
        "exon_start": int(exon[0]),
        "exon_end": int(exon[1]),
        "h4_c3orf85_max": r(ot["h4_max_C3orf85"], 2),
        "h4_c3orf85_min": r(ot["h4_min_C3orf85"], 2),
        "h4_linc00488_max": r(ot["h4_max_LINC00488"], 2),
        "h4_linc00488_min": r(ot["h4_min_LINC00488"], 2),
        "h4_morc1_max": r(ot["h4_max_MORC1"], 2),
        "h4_n_sets_ge08_c3orf85": ot["h4_n_sets_ge08_C3orf85"],
        "h4_n_sets_ge08_linc00488": ot["h4_n_sets_ge08_LINC00488"],
        "h4_n_sets_morc1": ot["h4_n_sets_MORC1"],
        "h4_n_sets_ge08_morc1": ot["h4_n_sets_ge08_MORC1"],
        "h4_threshold": 0.8,
        "n_genes_h4_ge08": len(ot["genes_h4_ge08"]),
        "direction_n": ot["direction_n"],
        "direction_opposite": ot["direction_opposite"],
        "direction_same": ot["direction_same"],
        "direction_same_ratio_trait": int(((d.direction > 0) & ratio).sum()),
        "direction_n_nonratio": int((~ratio).sum()),
        "direction_opposite_nonratio": int(((d.direction < 0) & ~ratio).sum()),
        "direction_linc_n": ot["direction_linc_n"],
        "direction_linc_opposite": ot["direction_linc_opposite"],
        "lead_in_n_gwas_sets": ot["lead_in_n_gwas_sets"],
        "lead_n_with_beta": int(len(lg_b)),
        "lead_n_with_beta_nonratio": int((~lg_b_ratio).sum()),
        "lead_beta_positive_nonratio": int(((lg_b.reportedBeta > 0) & ~lg_b_ratio).sum()),
        "lead_beta_negative_ratio": int(((lg_b.reportedBeta < 0) & lg_b_ratio).sum()),
        "lead_beta_c3orf85_exon": r(ot["lead_beta_in_best_C3orf85_qtl"], 2),
        "lead_beta_linc00488": r(ot["lead_beta_in_best_LINC00488_qtl"], 2),
        "lead_position": 109146351,
        "gwas_top_set_n_variants": int(len(gw)),
        "gwas_top_set_span_kb": r((gw.position.max() - gw.position.min()) / 1000, 1),
        "c3orf85_start": ot["c3orf85_start"],
        "c3orf85_end": ot["c3orf85_end"],
        "linc00488_start": ot["LINC00488_location"][1],
        "linc00488_gap_kb": int(round((ot["LINC00488_location"][1] - ot["c3orf85_end"]) / 1000)),
        "morc1_end": ot["MORC1_location"][2],
        "hpa_n_somatic_types": hpa["n_somatic_types"],
        "hpa_c3orf85_tau": r(hpa["C3orf85_tau"], 2),
        "hpa_c3orf85_tau_3dp": r(hpa["C3orf85_tau"], 3),
        "hpa_c3orf85_enterocytes": r(hpa["C3orf85_enterocytes_ncpm"], 0),
        "hpa_c3orf85_second": r(hpa["C3orf85_top2_ncpm"], 0),
        "hpa_c3orf85_colonocytes": r(hpa["C3orf85_top3_ncpm"], 0),
        "hpa_c3orf85_fold": r(hpa["C3orf85_fold_top1_top2"], 1),
        "hpa_morc1_enterocytes": r(hpa["MORC1_enterocytes_ncpm"], 1),
        "hpa_morc1_top": r(hpa["MORC1_top1_ncpm"], 0),
        "hpa_morc1_thymocytes": r(hpa["MORC1_top2_ncpm"], 0),
        "hpa_morc1_spermatids": r(hpa["MORC1_germ_top_ncpm"], 0),
        "hpa_morc1_tau": r(hpa["MORC1_tau"], 2),
    }
    bg = gk[gk.id == ot["best_pair_C3orf85"]["credibleSetId_g"]].iloc[0]
    n["best_gwas_author"] = str(bg.publicationFirstAuthor)
    n["best_gwas_n"] = int(bg.nSamples)
    n["best_gwas_trait"] = str(bg.traitFromSource)
    c3q = pd.read_csv(RES / "c3orf85_qtl_sets.tsv", sep="\t")
    n["clpp_c3orf85_next_qtl_set"] = float(f"{c3q.max_clpp.iloc[1]:.2g}")
    n["c3orf85_morc1_gap_bp"] = int(ot["c3orf85_start"] - ot["MORC1_location"][2])
    n["n_sets_dropped"] = int(ot["n_gwas_sets_c3orf85_top_any_trait"] - ot["n_sets"])
    # our CLPP against the platform's own CLPP for the same pairs
    pr = pd.read_csv(RES / "clpp_pairs.tsv", sep="\t")
    co = pd.read_csv(RES / "ot_coloc_qtl.tsv", sep="\t")
    mm = pr.merge(co, left_on=["credibleSetId_g", "credibleSetId_q"], right_on=["gwas", "other"], suffixes=("", "_ot"))
    n["clpp_pairs_compared"] = int(len(mm))
    # LINC00488 direction: the sets not scored as opposite (same sign, or no reported GWAS effect at the top variant)
    bl = pr[pr.qtlGene == "LINC00488"].sort_values(["clpp", "credibleSetId_q"], ascending=[False, True])
    bl = bl.groupby("credibleSetId_g").head(1)
    assert int((bl.direction < 0).sum()) == n["direction_linc_opposite"]
    n["direction_linc_same"] = int((bl.direction > 0).sum())
    n["direction_linc_same_ratio_trait"] = int(((bl.direction > 0)
                                                & bl.traitFromSource.str.contains("percentage", case=False)).sum())
    n["direction_linc_undetermined"] = int(bl.direction.isna().sum())
    n["clpp_max_abs_diff_vs_platform"] = float(f"{(mm.clpp - mm.clpp_ot).abs().max():.1g}")
    assert len(mm) == len(co), (len(mm), len(co))
    assert n["hpa_c3orf85_second"] == r(hpa["C3orf85_top2_ncpm"], 0)
    (A / "numbers.json").write_text(json.dumps(n, indent=1, sort_keys=True) + "\n")
    print(json.dumps(n, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
