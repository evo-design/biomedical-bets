#!/usr/bin/env python3
"""Step 11: collect the numbers quoted on the page into numbers.json.

Reads only results/ (written by steps 2 to 10) and writes numbers.json next to this script. Nothing is computed
here except shares, sums, and rounding of values already in results/, and the numbers for all conditions together
(adjudication.pooled), which pooled.py computes from results/adjudication_summary.json; long identifiers (file
hashes) are left out.
"""
import csv
import json

from common import A, RES
from pooled import pooled


def load(name):
    return json.loads((RES / name).read_text())


def tsv(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def pct(x):
    return None if x is None else round(100 * x, 4)


def main():
    fs = load("frame_sizes.json")
    out = {"registry": dict(data_timestamp=fs["data_timestamp"], api_version=fs["api_version"],
                            records_with_results=fs["records_with_results"], seed=fs["seed"],
                            development_fraction=fs["development_fraction"],
                            development_random_draw=fs["development_random_draw"],
                            listed_development_records=fs["listed_development_records"],
                            listed_records_in_frames=fs["listed_records_in_frames"])}
    for fr in ("primary", "secondary"):
        f = fs[fr]
        out[fr] = dict(records=f["records"], screenable=f["screenable"], development=f["development"],
                       validation=f["validation"], development_by_source=f["development_by_source"],
                       development_share=round(f["development"]["records"] / f["records"], 4))

    # ------------------------------------------------------------------ screen
    summ = load("all/summary.json")
    out["screen"] = dict(rules_version=summ["rules_version"], frozen_at=summ["frozen_at"],
                         records_screened=summ["records_screened"], flags=summ["flags"])
    counts = {}
    for r in tsv(RES / "all" / "flag_counts.tsv"):
        counts.setdefault(r["frame"], {}).setdefault(r["split"], {})[r["rule"]] = int(r["records_flagged"])
    out["screen"]["records_flagged"] = counts
    flags = tsv(RES / "all" / "flags.tsv")
    val = [f for f in flags if f["split"] == "validation"]
    by = {}
    for f in flags:
        k = by.setdefault(f["frame"], {}).setdefault(f["split"], {})
        k[f["tier"]] = k.get(f["tier"], 0) + 1
    out["screen"]["flags_by_tier"] = by
    out["screen"]["validation_flags"] = len(val)

    # ------------------------------------------------------------------ simulation and tests
    sim = load("sim_summary.json")
    out["simulation"] = {k: sim[k] for k in ("seed", "trials", "correct_records", "correct_km_cells",
                                             "correct_time_cells", "correct_hr_cells", "correct_records_flagged",
                                             "correct_flags_by_rule", "cox_printed", "cox_not_estimable")}
    out["simulation"]["cox_flags"] = sum(sim["cox_flags_by_rule"].values())
    out["simulation"]["cox_wald"] = out["simulation"]["cox_profile"] = sim["cox_printed"] // 2
    planted = {}
    for r in tsv(RES / "sim_planted.tsv"):
        n = int(r["planted"])
        planted.setdefault(r["error"], {})[r["arm_size"]] = dict(
            planted=n, impossible=round(int(r["detected_impossible"]) / n, 4),
            impossible_or_inconsistent=round(int(r["detected_impossible_or_inconsistent"]) / n, 4),
            any=round(int(r["detected_any"]) / n, 4))
    out["simulation"]["planted"] = planted
    ut = load("unit_tests.json")
    out["unit_tests"] = dict(status=ut["status"], checks=ut["checks"])

    # ------------------------------------------------------------------ adjudication
    adj = load("adjudication_summary.json")
    a = {k: adj[k] for k in ("validation_screenable", "flags_read", "records_read", "disputed_items")}
    for fr in ("primary", "secondary", "both"):
        p = adj["ppv"][fr]
        r = adj["rates"][fr]
        a[fr] = dict(records=p["records"], a=p["a"]["k"], ab=p["ab"]["k"], b=p["ab"]["k"] - p["a"]["k"],
                     c=p["records"] - p["ab"]["k"],
                     ppv_a=p["a"]["p"], ppv_a_ci=p["a"]["ci"], ppv_ab=p["ab"]["p"], ppv_ab_ci=p["ab"]["ci"],
                     b_by_type=p["b_by_type"], flags=p["flags"], by_rule=p["by_rule"],
                     secondary_tier_records=p["secondary_tier_records"],
                     screenable=r["screenable"], flag_share=round(p["records"] / r["screenable"], 6),
                     rate_a=r["a"]["p"], rate_a_ci=r["a"]["ci"],
                     rate_ab=r["ab"]["p"], rate_ab_ci=r["ab"]["ci"],
                     rate_a_per_1000=round(1000 * r["a"]["p"], 4), rate_ab_per_1000=round(1000 * r["ab"]["p"], 4),
                     rate_a_per_1000_ci=[round(1000 * x, 4) for x in r["a"]["ci"]],
                     rate_ab_per_1000_ci=[round(1000 * x, 4) for x in r["ab"]["ci"]])
    a["kappa"] = {k: dict(kappa=v["kappa"], ci=v["ci"], items=v["items"], records=v["records"],
                          agreement=v["agreement"]) for k, v in adj["kappa"].items()}
    a["kappa_error_tier"] = adj["kappa_error_tier"]["three_categories"]
    o = adj["open_reading"]
    a["open"] = {}
    for fr in ("primary", "secondary"):
        x = o[fr]
        a["open"][fr] = dict(read=x["read"], pool=x["pool"], reported_figures=x["reported_figures"],
                             reported_records=x["reported_records"],
                             miss_a=x["miss_a"]["k"], miss_a_p=x["miss_a"]["p"], miss_a_ci=x["miss_a"]["ci"],
                             miss_ab=x["miss_ab"]["k"], miss_ab_p=x["miss_ab"]["p"], miss_ab_ci=x["miss_ab"]["ci"],
                             estimate=x["estimate"], confirmed_figures=x["confirmed_figures"],
                             confirmed_figures_a=x["confirmed_figures_a"],
                             records_with_rule_target=x["records_with_rule_target"],
                             total_a_per_1000=[round(1000 * t, 4) for t in x["estimate"]["a"]["total_rate"]])
    h = o["hidden"]
    a["open"]["hidden"] = dict(n=h["n"], confirmed=h["confirmed_by_flag_reading"], found=h["sensitivity"]["k"],
                               sensitivity=h["sensitivity"]["p"], sensitivity_ci=h["sensitivity"]["ci"],
                               any_report=h["any_report_among_confirmed"])
    # three confirmed held-out cancer records quoted as examples (cells as printed), and the largest attainable
    # Kaplan-Meier value below 100% for the printed N of the first
    flags = tsv(RES / "adjudication_flags.tsv")
    ex = {}
    for nct, rule in (("NCT00450801", "range"), ("NCT01730937", "greenwood"), ("NCT02178956", "hr_info")):
        f = next(f for f in flags if f["nct"] == nct and f["rule"] == rule and f["final"] == "a")
        ex[nct] = dict(rule=rule, cells=f["cells"].split(" ; ")[0])
    n = int(ex["NCT00450801"]["cells"].rsplit("N=", 1)[1])
    ex["NCT00450801"]["largest_below_one"] = (n - 1) / n
    a["examples"] = ex
    # cancer and other conditions together: rates (Wilson) and the miss-adjusted total stratified by frame
    a["pooled"] = pooled(adj)
    out["adjudication"] = a

    # ------------------------------------------------------------------ consequences and cases
    out["consequence"] = load("consequence_summary.json")
    out["cases"] = load("cases.json")
    (A / "numbers.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(f"numbers.json: {len(json.dumps(out))} bytes")


if __name__ == "__main__":
    main()
