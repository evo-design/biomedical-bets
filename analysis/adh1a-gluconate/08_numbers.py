"""Step 8: collect every number shown on the page into numbers.json (rounded as displayed)."""
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import HERE, RES, SPLICE  # noqa: E402


def r(x, n=2):
    return round(float(x), n)


def main():
    prof = json.load(open(RES / "profile_summary.json"))
    meta = pd.read_csv(RES / "profile_meta.tsv", sep="\t").set_index("key")
    glu = pd.read_csv(RES / "gluconate_cohorts.tsv", sep="\t").set_index("cohort")
    ms = json.load(open(RES / "metsim_summary.json"))
    reg = json.load(open(RES / "region_summary.json"))
    gene = json.load(open(RES / "gene.json"))
    ot = json.load(open(RES / "ot_summary.json"))
    studies = pd.read_csv(RES / "studies.tsv", sep="\t")

    def cohort(c):
        x = glu.loc[c]
        d = dict(beta=r(x["beta"]), beta_sd=r(x["beta_sd"]), se_sd=r(x["se_sd"], 3), z=r(x["z"]),
                 p=float(f"{x['p']:.2g}"), n=int(x["n"]))
        if c not in ("Tahir_JHS",):
            d.update(z_expected=r(x["z_expected"], 1), obs_over_exp=r(x["obs_over_exp"]))
        if c.startswith("GCKD"):   # ratio across the rounding interval of the reported frequency (0.02)
            d.update(obs_over_exp_range=[r(x["obs_over_exp_lo_f"]), r(x["obs_over_exp_hi_f"])])
        return d

    num = dict(
        splice=dict(
            clsa=dict(cohort("CLSA"), beta3=r(glu.loc["CLSA", "beta"], 3), eaf_pct=r(100 * glu.loc["CLSA", "eaf"], 1)),
            gckd_plasma=cohort("GCKD_plasma"), gckd_urine=cohort("GCKD_urine"), yang_eur=cohort("Yang_EUR"),
            tahir_jhs=cohort("Tahir_JHS"), wang_brain=cohort("Wang_brain"),
            metsim=dict(beta=r(ms["A"]["gluconate"]["beta"]), p=ms["A"]["gluconate"]["p"],
                        rank=ms["A"]["gluconate"]["rank"], next_p=ms["A"]["next"]["p"],
                        maf_pct=r(100 * ms["A"]["gluconate"]["maf"], 2), n=ms["A"]["gluconate"]["n"]),
        ),
        gly294=dict(metsim=dict(beta=r(ms["B"]["gluconate"]["beta"]), se=r(ms["B"]["gluconate"]["se"]),
                                p=ms["B"]["gluconate"]["p"], rank=ms["B"]["gluconate"]["rank"],
                                next_p=ms["B"]["next"]["p"], next_metabolite=ms["B"]["next"]["metabolite"],
                                maf_pct=r(100 * ms["B"]["gluconate"]["maf"], 1), n=ms["B"]["gluconate"]["n"]),
                    ot_pip=r(ot["gly294"]["pip"], 1), ot_sets=ot["gly294_sets"]),
        metsim=dict(n_metabolites=ms["B"]["n_metabolites"], bonferroni=float(f"{ms['B']['bonferroni']:.2g}"),
                    n_below_bonferroni_gly294=ms["B"]["n_below_bonferroni"],
                    n_below_bonferroni_splice=ms["A"]["n_below_bonferroni"],
                    adh1b_gluconate_p=ms["ADH1B"]["gluconate"]["p"]),
        region=dict(clsa_n=reg["clsa_gluconate_ADH"]["n_variants"], gckd_urine_n=reg["gckd_urine_gluconate_ADH"]["n_variants"],
                    clsa_lead=reg["clsa_gluconate_ADH"]["lead_rsid"], gckd_lead=reg["gckd_urine_gluconate_ADH"]["lead_rsid"],
                    clsa_common_z=r(reg["clsa_gluconate_ADH"]["top_common"]["z_abs"]),
                    clsa_adh1b_z=r(reg["clsa_gluconate_ADH"]["adh1b"]["z"]),
                    clsa_adh1b_p=r(reg["clsa_gluconate_ADH"]["adh1b"]["p"]),
                    gckd_urine_adh1b_z=r(reg["gckd_urine_gluconate_ADH"]["adh1b"]["z"]),
                    gckd_urine_adh1b_p=r(reg["gckd_urine_gluconate_ADH"]["adh1b"]["p"])),
        gene=dict(exon7_len=gene["exon7_len"], donor_offset=gene["splice_allele_donor_offset"],
                  codon=gene["gly_codon_number"], nad_flanking=gene["nad_flanking"], n_exons=gene["n_exons"],
                  mouse_perc_id=[r(gene["mouse_orthologs"][g][0]["perc_id"], 1) for g in ("ADH1A", "ADH1B", "ADH1C")],
                  ensembl_release=gene["ensembl_release"],
                  hpa_liver_ntpm=r(gene["hpa_top"][0][1], 1), hpa_next_ntpm=r(gene["hpa_top"][1][1], 1),
                  hpa_next_tissue=gene["hpa_top"][1][0], hpa_liver_over_next=round(gene["hpa_liver_over_next"])),
        ot=dict(splice_sets=ot["splice_sets"], by_class=ot["splice_by_class"],
                gluconate_publications=ot["splice_gluconate_publications"],
                gluconate_min_p_exponent=ot["splice_gluconate_min_p_exponent"],
                protein_beta=r(ot["protein"]["beta"], 3), protein_p_exponent=ot["protein"]["p_exponent"],
                protein_p_mantissa=ot["protein"]["p_mantissa"], protein_n=ot["protein"]["n"],
                sqtl_beta=r(ot["sqtl"]["beta"]), sqtl_p_mantissa=r(ot["sqtl"]["p_mantissa"], 1),
                sqtl_p_exponent=ot["sqtl"]["p_exponent"], sqtl_n=ot["sqtl"]["n"],
                vitd_beta_min=r(ot["splice_vitd_beta_range"][0], 2),
                protein_p=float(f"{ot['protein']['p_mantissa']:.1g}e{ot['protein']['p_exponent']}"),
                sqtl_p=float(f"{ot['sqtl']['p_mantissa']:.2g}e{ot['sqtl']['p_exponent']}"),
                gluconate_min_p=float(f"1e{ot['splice_gluconate_min_p_exponent']}")),
        profile=dict(
            studies=prof["studies"], a_rows=prof["a_rows"], a_absent=prof["a_absent"],
            csf_files_absent=prof["a_absent_by_cohort"].get("Reus_CSF", 0) + prof["a_absent_by_cohort"].get("Wang_CSF", 0),
            alditol_blood_z={k: r(meta.loc[k, "blood_z"]) for k in ["mannitol/sorbitol", "arabitol/xylitol", "ribitol",
                                                                     "erythritol", "threitol"]},
            alditol_max_abs_blood_z=r(prof["alditol_max_abs_blood_z"]),
            alditol_max_abs_bu_z=r(meta.loc[["mannitol/sorbitol", "arabitol/xylitol", "ribitol", "erythritol",
                                             "threitol"], "blood_urine_z"].abs().max()),
            sugar_max_abs_bu_z=r(meta.loc[["glucose", "mannose", "xylose", "arabinose"], "blood_urine_z"].abs().max()),
            aldonate_bu_z={k: r(meta.loc[k, "blood_urine_z"]) for k in ["gulonate", "mannonate", "arabonate/xylonate",
                                                                        "ribonate", "lyxonate", "erythronate",
                                                                        "threonate", "galactonate"]},
            aldose_bu_z={k: r(meta.loc[k, "blood_urine_z"]) for k in ["mannose", "xylose", "arabinose", "glucose"]},
            gluconate_bu_z=r(meta.loc["gluconate", "blood_urine_z"], 1),
            gluconate_blood_z=r(meta.loc["gluconate", "blood_z"], 1),
            n_aldonates_falling=len(prof["aldonates_falling"]), n_aldonates=prof["n_aldonates_tested"],
            aldose_route=prof["aldose_route"], alditol_route=prof["alditol_route"],
            precursor_ratio=r(prof["precursor_max_ratio_sig"]),
            clsa_alditol_ci_upper_max=r(max(v[2] for k, v in prof["clsa_ci"].items() if k != "gluconate")),
            clsa_alditol_ci_upper_min=r(min(v[2] for k, v in prof["clsa_ci"].items() if k != "gluconate")),
            clsa_gluconate_ci=[r(x) for x in prof["clsa_ci"]["gluconate"]],
            adh1b_rows=prof["adh1b_rows"], adh1b_max_abs_z=r(prof["adh1b_max_abs_z"]),
        ),
        n_cohorts_splice_gluconate=int(len(glu)),
    )
    pr = pd.read_csv(RES / "profile_rows.tsv", sep="\t")
    b1 = pr[(pr["variant"] == "ADH1B") & (pr["cohort"] == "CLSA") & (pr["key"] == "gluconate")].iloc[0]
    num["adh1b_his48_clsa_pct"] = r(100 * b1["eaf"], 1)
    num["studies_by_cohort"] = {k: int(v) for k, v in studies.groupby("cohort").size().items()}
    # the liver splicing credible sets: the splice allele's posterior probability and the variant that leads the sets
    oc = pd.read_csv(RES / "ot_classified.tsv", sep="\t")
    sq = oc[(oc["variantId"] == f"{SPLICE[1]}_{SPLICE[2]}_{SPLICE[4]}_{SPLICE[3]}")
            & (oc["class"] == "ADH1A splicing (liver)")]
    leads = sorted(set(sq["leadVariantId"]))
    if len(sq) == 0 or len(leads) != 1:
        raise SystemExit(f"expected splicing sets with one shared lead variant, found {leads}")
    lead_pos = int(leads[0].split("_")[1])
    reg_clsa = pd.read_csv(RES / "region_clsa_gluconate_ADH.tsv", sep="\t").set_index("base_pair_location")
    num["ot"]["sqtl_splice_pip"] = sorted({r(x) for x in sq["pip"]})
    num["ot"]["sqtl_lead"] = leads[0]
    num["ot"]["sqtl_lead_rsid"] = str(reg_clsa.loc[lead_pos, "rsid"])
    num["ot"]["sqtl_lead_clsa_rank"] = int(reg_clsa.loc[lead_pos, "rank"])
    num["ot"]["sqtl_lead_distance_kb"] = round(abs(SPLICE[2] - lead_pos) / 1000)
    with open(HERE / "numbers.json", "w") as fo:
        json.dump(num, fo, indent=1, sort_keys=True)
    print(json.dumps(num, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
