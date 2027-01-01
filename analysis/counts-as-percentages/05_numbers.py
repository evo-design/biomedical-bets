"""Collect every number shown on the page into numbers.json (rounded as displayed), from results/ and adjudication.tsv.

Inputs : results/preserve1.json, results/scan_summary.json, results/flagged.tsv, results/strata.tsv,
         results/samples.tsv, adjudication.tsv
Outputs: numbers.json, results/confirmed_records.tsv
"""
import csv
import datetime as dt
import json
import re
import statistics

from common import A, RES, NCT_INDEX, wilson


def r1(x):
    return round(x + 0.0, 1)


def main():
    p1 = json.load(open(RES / "preserve1.json"))
    sc = json.load(open(RES / "scan_summary.json"))
    flagged = list(csv.DictReader(open(RES / "flagged.tsv"), delimiter="\t"))
    samples = list(csv.DictReader(open(RES / "samples.tsv"), delimiter="\t"))
    adj = list(csv.DictReader(open(A / "adjudication.tsv"), delimiter="\t"))
    strata = list(csv.DictReader(open(RES / "strata.tsv"), delimiter="\t"))

    # the adjudication must cover exactly the seeded samples in results/samples.tsv
    key = lambda r: (r["sample"], r["k"], r["nct"], r["idx"])
    if sorted(map(key, adj)) != sorted(map(key, samples)):
        raise SystemExit("adjudication.tsv does not match results/samples.tsv")

    c = sc["counts"]
    ts = p1["api_data_timestamp"][:10]
    a_tr, a_pl = p1["arms"]["trilaciclib"], p1["arms"]["placebo"]

    # ------------------------------------------------------------------ PRESERVE 1
    pres = dict(
        n_trilaciclib=a_tr["N"], n_placebo=a_pl["N"], sum_trilaciclib=a_tr["sum"], sum_placebo=a_pl["sum"],
        values_trilaciclib=a_tr["values"], values_placebo=a_pl["values"],
        n_values=p1["n_values"], n_match_table_s2=p1["n_match_table_s2"],
        pr_labelled_trilaciclib=a_tr["pr_as_labelled"], pr_labelled_placebo=a_pl["pr_as_labelled"],
        pr_count_pct_trilaciclib=r1(a_tr["pr_count_over_N"]), pr_count_pct_placebo=r1(a_pl["pr_count_over_N"]),
        crpr_labelled_trilaciclib=a_tr["crpr_as_labelled"], crpr_labelled_placebo=a_pl["crpr_as_labelled"],
        crpr_count_pct_trilaciclib=r1(a_tr["crpr_count_over_N"]), crpr_count_pct_placebo=r1(a_pl["crpr_count_over_N"]),
        sd_labelled_trilaciclib=a_tr["sd_as_labelled"], sd_count_pct_trilaciclib=r1(a_tr["sd_count_over_N"]),
        sd_labelled_placebo=a_pl["sd_as_labelled"], sd_count_pct_placebo=r1(a_pl["sd_count_over_N"]),
        dcr_labelled_trilaciclib=a_tr["dcr_as_labelled"], dcr_labelled_placebo=a_pl["dcr_as_labelled"],
        confirmed_crpr_trilaciclib=a_tr["confirmed_crpr"], confirmed_crpr_placebo=a_pl["confirmed_crpr"],
        confirmed_orr_trilaciclib=r1(a_tr["confirmed_orr"]), confirmed_orr_placebo=r1(a_pl["confirmed_orr"]),
        registry_orr_trilaciclib=a_tr["registry_orr"], registry_orr_placebo=a_pl["registry_orr"],
        overstatement_crpr_trilaciclib=r1(a_tr["crpr_as_labelled"] - a_tr["crpr_count_over_N"]),
        overstatement_crpr_placebo=r1(a_pl["crpr_as_labelled"] - a_pl["crpr_count_over_N"]),
        overstatement_pr_trilaciclib=r1(a_tr["gap_pr_labelled_vs_count"]),
        overstatement_pr_placebo=r1(a_pl["gap_pr_labelled_vs_count"]),
        overstatement_range_low=round(min(a_tr["crpr_as_labelled"] - a_tr["crpr_count_over_N"],
                                          a_pl["crpr_as_labelled"] - a_pl["crpr_count_over_N"])),
        overstatement_range_high=round(max(a_tr["crpr_as_labelled"] - a_tr["crpr_count_over_N"],
                                           a_pl["crpr_as_labelled"] - a_pl["crpr_count_over_N"])),
        gap_vs_confirmed_trilaciclib=r1(a_tr["gap_crpr_labelled_vs_confirmed"]),
        gap_vs_confirmed_placebo=r1(a_pl["gap_crpr_labelled_vs_confirmed"]),
        unit=p1["bor_unit"], results_first_submitted=p1["results_first_submitted"],
        first_qc_comments_posted=p1["first_qc_comments_posted"], results_qc_date=p1["results_qc_date"],
        results_first_posted=p1["results_first_posted"], last_update_posted=p1["last_update_posted"],
        unchanged_since_first_post=p1["unchanged_since_first_post"],
        years_public=r1(p1["years_public_at_data_timestamp"]),
        record_sha256=p1["record_sha256"], api_data_timestamp=p1["api_data_timestamp"],
        sap_exclusive_printed_page=p1["sap"]["passages"]["exclusive"]["printed_page"],
        sap_tabulation_printed_page=p1["sap"]["passages"]["tabulation"]["printed_page"],
        rounding_band=p1["a1_sum_test"]["trilaciclib"]["max_rounding_gap"],
        rounding_band_low=100 - p1["a1_sum_test"]["trilaciclib"]["max_rounding_gap"],
        rounding_band_high=100 + p1["a1_sum_test"]["trilaciclib"]["max_rounding_gap"],
        trilaciclib_records_with_results=p1["trilaciclib_records_with_results"],
        trilaciclib_other_outcomes=p1["trilaciclib_other_n_outcomes"],
        trilaciclib_other_records=p1["trilaciclib_other_n_records"],
        trilaciclib_other_participant_unit=p1["trilaciclib_other_n_participant_unit"],
    )
    assert pres["sum_trilaciclib"] == pres["n_trilaciclib"] and pres["sum_placebo"] == pres["n_placebo"]

    # ------------------------------------------------------------------ registry scan
    fl = [r for r in adj if r["sample"] == "flagged"]
    un = [r for r in adj if r["sample"] == "unflagged"]
    conf = [r for r in fl if r["result"].startswith("confirmed")]
    fp = [r for r in fl if r["result"] == "false_positive"]
    unclear_f = [r for r in fl if r["result"] == "unclear"]
    lo, hi = wilson(len(conf), len(fl))
    confirmed_ncts = sorted({r["nct"] for r in conf} | {NCT_INDEX})
    status = {r["nct"]: r["result"] for r in fl}
    status[NCT_INDEX] = "confirmed_external"
    fmeta = {r["nct"]: r for r in flagged}
    assert set(status) == set(fmeta), "every flagged study must be read"

    def strat(pred):
        rows = [fmeta[n] for n in fmeta if pred(fmeta[n])]
        return len(rows), sum(status[r["nct"]].startswith("confirmed") for r in rows)

    bor_f, bor_c = strat(lambda r: r["bor_like"] == "1")
    oth_f, oth_c = strat(lambda r: r["bor_like"] == "0")
    c3_f, c3_c = strat(lambda r: r["ncat3"] == "1")
    c2_f, c2_c = strat(lambda r: r["ncat3"] == "0")
    neo_f, neo_c = strat(lambda r: "Neoplasms" in r["branches"].split(";"))
    sv = {(s["stratum"], s["value"]): s for s in strata}
    bor_scanned = int(sv[("bor_like", "1")]["scanned_measures"])
    oth_scanned = int(sv[("bor_like", "0")]["scanned_measures"])
    neo_scanned = int(sv[("branch", "Neoplasms")]["scanned_measures"])
    c3_scanned = int(sv[("ncat>=3", "1")]["scanned_measures"])
    c2_scanned = int(sv[("ncat>=3", "0")]["scanned_measures"])
    assert bor_f == int(sv[("bor_like", "1")]["strict_measures"])

    # how long the confirmed records have been public, and whether they were updated later
    end = dt.date.fromisoformat(ts)
    crow = []
    for n in confirmed_ncts:
        m = fmeta[n]
        first = dt.date.fromisoformat(m["results_first_posted"])
        last = dt.date.fromisoformat(m["last_update_posted"])
        crow.append(dict(nct=n, title=m["title"], unit=m["unit"], bor_like=m["bor_like"], ncat3=m["ncat3"],
                         branches=m["branches"], results_first_posted=m["results_first_posted"],
                         last_update_posted=m["last_update_posted"], years_public=round((end - first).days / 365.25, 2),
                         updated_after_results=int(last > first), n_result_refs=m["n_result_refs"],
                         reading=status[n]))
    with open(RES / "confirmed_records.tsv", "w") as f:
        cols = list(crow[0])
        f.write("\t".join(cols) + "\n")
        for r in crow:
            f.write("\t".join(str(r[k]) for k in cols) + "\n")
    yrs = [r["years_public"] for r in crow]

    scan = dict(
        studies=c["studies_downloaded"], outcome_measures=c["outcome_measures_total"], pages=sc["pages"],
        pct_participant_measures=c["P_measures"], studies_with_pct_measure=c["studies_with_P_measure"],
        scanned_measures=c["P_scanned_measures"], scanned_trials=c["P_scanned_studies"],
        scanned_measures_wordboundary=c["P_scanned_measures_wordboundary"],
        flagged_wordboundary=c["P_strict_measures_wordboundary"],
        flagged_measures=c["P_strict_measures"], flagged_studies=c["P_strict_studies"],
        flagged_others=c["P_strict_studies"] - 1, lenient_measures=c["P_lenient_measures"],
        lenient_only=c["P_lenient_measures"] - c["P_strict_measures"],
        other_pct_units_flagged=c["Pany_nonP_strict_measures"],
        index_flagged=sc["C1_index_flagged"],
        count_blocks=c["C2_cnt_blocks_evaluable"], count_blocks_sum_N=c["C2_cnt_blocks_all_sumN"],
        count_blocks_sum_N_pct=r1(100 * sc["C2_share"]),
        pct_blocks=c["C3_P_blocks_evaluable"], pct_blocks_sum_100=c["C3_P_blocks_all_100"],
        pct_blocks_sum_100_pct=r1(100 * sc["C3_share"]),
        pct_blocks_sum_N=c["P_blocks_evaluable_all_sumN"],
        pct_blocks_sum_N_pct=round(100 * sc["P_blocks_all_sumN_share"], 2),
        decoy_flags={k: v for k, v in sc["decoy_strict_P_measures"].items()},
        decoy_mean=round(sc["decoy_mean"], 2), decoy_ratio=round(sc["C4_ratio"], 2),
        decoy_min=min(sc["decoy_strict_P_measures"].values()), decoy_max=max(sc["decoy_strict_P_measures"].values()),
        read_flags=len(fl), confirmed_flags=len(conf), false_positive_flags=len(fp), unclear_flags=len(unclear_f),
        confirmed_external=sum(r["result"] == "confirmed_external" for r in fl),
        confirmed_internal=sum(r["result"] == "confirmed_internal" for r in fl),
        precision_pct=r1(100 * len(conf) / len(fl)), precision_lo_pct=r1(100 * lo), precision_hi_pct=r1(100 * hi),
        confirmed_records=len(confirmed_ncts),
        confirmed_per_1000_trials=r1(1000 * len(confirmed_ncts) / c["P_scanned_studies"]),
        confirmed_per_1000_measures=round(1000 * len(confirmed_ncts) / c["P_scanned_measures"], 2),
        trials_per_confirmed=round(c["P_scanned_studies"] / len(confirmed_ncts)),
        unflagged_read=len(un), unflagged_genuine=sum(r["result"] == "genuine_percent" for r in un),
        unflagged_unclear=sum(r["result"] == "unclear" for r in un),
        unflagged_missed=sum(r["result"] == "count_error_missed" for r in un),
        unflagged_other_error=sum(r["result"] == "other_error" for r in un),
        bor_flags=bor_f, bor_confirmed=bor_c, bor_scanned=bor_scanned,
        bor_flags_per_1000=r1(1000 * bor_f / bor_scanned),
        other_flags=oth_f, other_confirmed=oth_c, other_scanned=oth_scanned,
        other_flags_per_1000=round(1000 * oth_f / oth_scanned, 2),
        bor_rate_ratio=round((bor_f / bor_scanned) / (oth_f / oth_scanned)),
        ncat3_flags=c3_f, ncat3_confirmed=c3_c, ncat3_scanned=c3_scanned,
        ncat2_flags=c2_f, ncat2_confirmed=c2_c, ncat2_scanned=c2_scanned,
        neoplasm_flags=neo_f, neoplasm_confirmed=neo_c, neoplasm_scanned=neo_scanned,
        confirmed_years_median=r1(statistics.median(yrs)), confirmed_years_min=r1(min(yrs)),
        confirmed_years_max=r1(max(yrs)),
        confirmed_updated_after_results=sum(r["updated_after_results"] for r in crow),
        confirmed_with_result_refs=sum(int(r["n_result_refs"]) > 0 for r in crow),
        sample_seed=20261224,
    )
    assert scan["confirmed_records"] == scan["confirmed_flags"] + 1
    # confirmed flags whose arms all have N = 1, where a value of 1 could be a count or a proportion on a 0-1 scale
    def arm_ns(nct):
        ns = [int(x) for x in re.findall(r"N (\d+)\)", fmeta[nct]["values"])]
        assert ns, f"no arm N parsed for {nct}"
        return ns
    n1 = sorted(r["nct"] for r in conf if all(n == 1 for n in arm_ns(r["nct"])))
    scan.update(confirmed_n1_records=n1, confirmed_n1=len(n1), confirmed_without_n1=len(conf) - len(n1),
                precision_without_n1_pct=r1(100 * (len(conf) - len(n1)) / len(fl)),
                ncat3_confirmed_without_n1=c3_c - sum(fmeta[n]["ncat3"] == "1" for n in n1))

    out = dict(preserve1=pres, scan=scan, data_timestamp=ts)
    with open(A / "numbers.json", "w") as f:
        json.dump(out, f, indent=1, sort_keys=True, ensure_ascii=False)
        f.write("\n")
    print(json.dumps(out, indent=1, sort_keys=True, ensure_ascii=False))


if __name__ == "__main__":
    main()
