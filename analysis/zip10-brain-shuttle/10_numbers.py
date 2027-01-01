"""Merge the per-step number files into numbers.json (keyed by the script that produced them), with the derived values
quoted in the web text."""
import json

import pandas as pd

from common import HERE, RES, ZIP10, write_json

STEPS = {"01_surface_universe": "n01_surface.json", "02_hpa": "n02_hpa.json", "04c_brain_snrna": "n04_brain_snrna.json",
         "06_census_pb": "n06_census.json", "07_rank": "n07_rank.json", "07b_census_leaveout": "n07b_leaveout.json",
         "08_sinks": "n08_sinks.json", "09_protein": "n09_protein.json",
         "09b_microvessel_proteomes": "n09b_microvessel.json"}


def main():
    out = {}
    for step, f in STEPS.items():
        out[step] = json.load(open(RES / f))
    r, b, c = out["07_rank"], out["04c_brain_snrna"], out["06_census_pb"]["adult_nucleus"]
    h, s, m = out["02_hpa"], out["08_sinks"], out["09b_microvessel_proteomes"]
    za = r["zip10_rank_abundance"]
    ta = r["tfrc_rank_abundance"]
    ng = r["n_genes_abundance"]
    cohorts = ["yang", "garcia_c1", "garcia_c2_control", "garcia_c2_hd", "gse310554"]
    out["derived"] = {
        "zip10_rank_abundance_best": min(za.values()), "zip10_rank_abundance_worst": max(za.values()),
        "tfrc_rank_abundance_best": min(ta.values()), "tfrc_rank_abundance_worst": max(ta.values()),
        "n_datasets": len(za),
        "n_datasets_zip10_above_tfrc": sum(za[d] < ta[d] for d in za),
        "zip10_worst_top_pct": max(100 * za[d] / ng[d] for d in za),
        "n_genes_min": min(ng.values()), "n_genes_max": max(ng.values()),
        "auroc_abundance_min": min(r["auroc_abundance_union"].values()),
        "auroc_abundance_max": max(r["auroc_abundance_union"].values()),
        "hpa_zip10_over_tfrc_brain": h["zip10_brain_ec_mean"] / h["tfrc_brain_ec_mean"],
        "hpa_zip10_brain_over_peri_ec_max": h["zip10_brain_ec_mean"] / h["zip10_peri_ec_max"],
        "census_zip10_over_tfrc_brain": s["census_zip10_brain"] / s["census_tfrc_brain"],
        "census_frac_donors_zip10_gt_tfrc": c["zip10_gt_tfrc"] / c["n_brain_donors"],
        "snrna_donors_zip10_gt_tfrc": sum(b[k]["zip10_gt_tfrc"] for k in cohorts),
        "snrna_donors_total": sum(b[k]["n_donors"] for k in cohorts),
        "snrna_donors_multi_sample": sum(b[k]["n_donors_multi_sample"] for k in cohorts),
        "snrna_samples_total": sum(b[k]["n_samples"] for k in cohorts),
        "snrna_zip10_ec_over_other_min": min(b[k]["zip10_ec_over_other"] for k in cohorts),
        "snrna_zip10_ec_over_other_max": max(b[k]["zip10_ec_over_other"] for k in cohorts),
        "zhou_zip10_pct_of_tfr1": 100 * m["zhou2025"]["zip10_over_tfr1_median"],
        "zhou_insr_pct_of_tfr1": 100 * m["zhou2025"]["insr_over_tfr1_median"],
        "zhou_igf1r_pct_of_tfr1": 100 * m["zhou2025"]["igf1r_over_tfr1_median"],
        "ogata_zip10_pct_of_tfr1": 100 * m["ogata2024"]["zip10_over_tfr1_ratio_of_means"],
        "ogata_zip10_pct_of_tfr1_min": 100 * m["ogata2024"]["zip10_over_tfr1_per_fraction_min"],
        "ogata_zip10_pct_of_tfr1_max": 100 * m["ogata2024"]["zip10_over_tfr1_per_fraction_max"],
        "ogata_insr_pct_of_tfr1": 100 * m["ogata2024"]["insr_over_tfr1"],
        "ogata_igf1r_pct_of_tfr1": 100 * m["ogata2024"]["igf1r_over_tfr1"],
    }
    # Values read from result tables.
    cc = pd.read_csv(RES / "census_adult_cell_genes.tsv", sep="\t").set_index("symbol")
    cn = pd.read_csv(RES / "census_adult_nucleus_genes.tsv", sep="\t").set_index("symbol")
    hg = pd.read_csv(RES / "hpa_genes.tsv", sep="\t").set_index("symbol")
    zs = pd.read_csv(RES / "zhou2025_selected.tsv", sep="\t").set_index("symbol")
    yc = r["sensitivity"]["yang_control"]
    # Census nuclei composite ranking: the genes ranked above ZIP10 and the best-ranked shuttle receptor.
    rc = pd.read_csv(RES / "rank_census_nuc_composite_max.tsv", sep="\t")
    zr = int(rc.loc[rc["symbol"] == ZIP10, "rank"].iloc[0])
    out["derived"].update({
        "census_nuc_composite_above_zip10": rc.loc[rc["rank"] < zr, "symbol"].tolist(),
        "census_nuc_composite_best_shuttle_rank": int(rc.loc[rc["shuttle"], "rank"].min()),
    })
    out["derived"].update({
        "census_nuc_zip10_peri_max": float(cn.loc[ZIP10, "peri_max"]),
        "census_nuc_zip10_peri_argmax": cn.loc[ZIP10, "peri_argmax"],
        "census_cell_zip10_peri_max": float(cc.loc[ZIP10, "peri_max"]),
        "census_cell_zip10_peri_argmax": cc.loc[ZIP10, "peri_argmax"],
        "yang_control_zip10_top_pct": 100 * yc["zip10_rank_abundance"] / yc["n_genes"],
        # RNA (HPA brain endothelium) relative to TfR1, divided by protein (Zhou median per-sample ratio) relative to TfR1
        "rna_over_protein_vs_tfr1": {g: float(hg.loc[g, "brain_ec_mean"] / hg.loc["TFRC", "brain_ec_mean"]
                                              / zs.loc[g, "median_over_tfr1"]) for g in (ZIP10, "INSR", "IGF1R")},
    })
    # Zhou et al. 2025 by age group (Development: fetal to infant; Adult: child and adult; Elderly: over 60 years)
    zp = pd.read_csv(RES / "zhou2025_per_sample.tsv", sep="\t")
    zg = {}
    for g, x in zp.groupby("age_group"):
        zg[g] = {"n": int(len(x)), "zip10_pct_of_tfr1": float(100 * x.zip10_over_tfr1.median()),
                 "n_zip10_above_insr": int((x.ZIP10 > x.INSR).sum()), "n_zip10_above_igf1r": int((x.ZIP10 > x.IGF1R).sum())}
    out["derived"]["zhou_by_age_group"] = zg
    write_json(out, HERE / "numbers.json")
    print(json.dumps(out["derived"], indent=1))


if __name__ == "__main__":
    main()
