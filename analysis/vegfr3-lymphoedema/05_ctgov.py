#!/usr/bin/env python3
"""Pool lymphatic adverse events from randomised trials on ClinicalTrials.gov, and read NCT00827372.

    python3 -I analysis/vegfr3-lymphoedema/05_ctgov.py

Reads the study records saved by 02_fetch_ctgov.py and writes to analysis/vegfr3-lymphoedema/results/:
  ctgov_trials.tsv    one row per eligible trial: affected and at-risk counts in exposed and comparator arms
  ctgov_pool.json     Mantel-Haenszel risk ratio with Greenland-Robins 95% CI, counts, term tallies, leave-one-out
                      and a sensitivity analysis without trials whose registered conditions mention breast cancer
  ctgov_groups_set_aside.tsv  adverse-event groups set aside as not concurrent randomized arms, with the reason
  nct00827372.json    posted primary outcome of the pazopanib lymphoedema study

Trial selection: allocation RANDOMIZED with posted results, and an intervention (name or other names) matching one
of ten VEGFR3-active drugs by generic name, brand name or development code (for example BIBF 1120 for nintedanib). Trials of eye formulations (eye drops, ophthalmic or intravitreal use) are set aside,
since they give no systemic exposure, and so are trials open to children only, since the claim concerns adults.

Adverse-event groups that are not concurrent randomized arms are set aside, by their title: run-in, lead-in,
screening, all-enrolled, induction, nonrandomized, phase 1, dose-finding, part 1 and safety run-in cohorts;
crossover, switch, second-course, open-label-period and after-unblinding groups; aggregate groups ("ITT All",
"treated at any time", "for > 1 year"); repeat listings at a later data cutoff (OS update, survival follow-up, or a
later cutoff date in the title); and groups whose allocation stayed blinded. In multi-cohort studies whose
VEGFR3-active cohorts were not randomized against the others, only the randomized cohorts are used (NCT03994601,
NCT02048371, NCT00096200, NCT01371981, NCT05007106; the last three then have no randomized comparison).

The remaining groups are classified by regular expression on their title and description, matching generic names,
brand names and development codes: exposed = names a VEGFR3-active drug and none of the excluded drugs (other
VEGF-pathway drugs including ranibizumab; cabozantinib, whose label also names RET; mTOR inhibitors; BCR-ABL
inhibitors; RET-selective inhibitors); comparator = names none of either list. A drug named only as what a placebo
matches ("placebo matching pazopanib", "lenvatinib-matching placebo") does not count as exposure. Trials need at least one group of each kind.
People at risk are the groups' serious-event denominators; people affected are approximated, per group, by the
largest count over lymphatic terms in the serious and other tables. Lymphatic terms: lymphoedema, chylothorax,
chylous, chyluria, lymphorrhoea, lymphangiectasia (not chylomicron, lymphocele, lymphadenopathy, lymphoma).
"""
import gzip
import json
import math
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "vegfr3-lymphoedema" / "ctgov"
OUT = Path(__file__).resolve().parent / "results"
V3 = ["sunitinib", "sorafenib", "pazopanib", "regorafenib", "axitinib", "lenvatinib", "fruquintinib", "tivozanib",
      "vandetanib", "nintedanib"]
EXCL = ["bevacizumab", "ramucirumab", "aflibercept", "cabozantinib", "apatinib", "anlotinib", "cediranib", "motesanib",
        "linifanib", "dovitinib", "brivanib", "famitinib", "surufatinib", "donafenib", "sitravatinib", "vorolanib",
        "rivoceranib", "ponatinib", "dasatinib", "imatinib", "nilotinib", "sirolimus", "everolimus", "temsirolimus",
        "selpercatinib", "pralsetinib"]
# brand names and development codes of the ten drugs, used only to classify adverse-event groups
V3_ALIASES = [r"sutent", r"su-?11248", r"nexavar", r"bay ?43-?9006", r"votrient", r"gw-?786034", r"stivarga",
              r"bay ?73-?4506", r"inlyta", r"ag-?013736", r"lenvima", r"e-?7080", r"fruzaqla", r"hmpl-?013",
              r"fotivda", r"av-?951", r"caprelsa", r"zd-?6474", r"ofev", r"vargatef", r"bibf ?1120"]
EXCL_ALIASES = [r"ranibizumab", r"lucentis", r"avastin", r"eylea", r"zaltrap", r"cyramza", r"cabometyx", r"cometriq",
                r"xl-?184", r"dasat[ai]nib", r"sprycel", r"gleevec", r"glivec", r"tasigna", r"iclusig", r"afinitor",
                r"rad-?001", r"torisel", r"rapamune", r"retevmo", r"loxo-?292", r"gavreto", r"blu-?667",
                r"sapanisertib", r"mln-?0128", r"tak-?228", r"ink-?128",  # sapanisertib, a dual mTORC1/2 inhibitor
                r"tki-?258"]  # dovitinib
RV3G = re.compile("|".join(V3 + V3_ALIASES), re.I)  # generic names, brand names and development codes
REX = re.compile("|".join(EXCL + EXCL_ALIASES), re.I)
_D = "(?:" + "|".join(V3 + V3_ALIASES) + ")"
# a VEGFR3-active drug named only as what a placebo imitates
_PAREN = r"(?:\s*\([^()]{0,80}\))?"  # a parenthesis after the drug, e.g. "(Nexavar, BAY43-9006)" or "(ZD6474)"
_DOSE_BEFORE = r"(?:\d+(?:\.\d+)?\s*mg\s+)?"
_DOSE_AFTER = r"(?:\s*\d+(?:\.\d+)?\s*mg)?"
# "placebo matching (with|to|that of) sorafenib", "placebo (for pazopanib)", "matching placebo of 150 mg nintedanib",
# "placebo soft gelatine capsule identical to those containing nintedanib",
# "sorafenib (Nexavar, BAY43-9006) matching placebo", "vandetanib 100 mg matching placebo", "fruquintinib placebo"
PLACEBO_MATCH = re.compile(r"placebo(?:\s+soft gelatin)?\s*(?:tablets?|capsules?)?\s*\(?\s*(?:for|matching|matched|to match|"
                           r"that matches|identical to|of)(?:\s+(?:to|with|that of))?\s+(?:the\s+)?" + _DOSE_BEFORE + _D
                           + _PAREN
                           + r"|placebo[^.;]{0,60}?\b(?:identical to|matching)(?:\s+(?:those containing|that of))?\s+"
                           + r"(?:the\s+)?" + _D + _PAREN
                           + r"|matching\s+placebo\s+(?:of|for|to)\s+" + _DOSE_BEFORE + _D + _PAREN
                           + r"|" + _D + _PAREN + _DOSE_AFTER + r"[\s-]*(?:(?:matching|matched|match)[\s-]+)?placebo", re.I)
# adverse-event groups that are not concurrent randomized arms (matched on the group title)
NOT_ARM = re.compile(r"cross-?over|crossed over|switch|second course|2nd course|run-?in|lead-?in|screening|all enrolled|"
                     r"enrolled participants|prior to randomi|non-?randomi|not randomi|induction|\bITT All\b|at any time|"
                     r">\s*1 year|OS update|survival follow|follow-up period|after unblinding|"
                     r"open[- ]label(?: (?:period|phase|only|treatment)|\))|\bOOL\b|phase[- ]?(?:1|I)\b|phase[- ]?1b|"
                     r"dose[- ]level|dose[- ]finding|dose[- ]escalation|^\s*part 1[ab]?\b|^\s*blinded\s*$|interim", re.I)
CUTOFF_DATE = re.compile(r"(\d{1,2})([A-Z][a-z]{2})(\d{4})")
EYE = re.compile(r"eye ?drop|ophthalmic|intravitreal", re.I)
# multi-cohort studies in which only some cohorts were randomized: keep the randomized cohorts' groups
# NCT03994601: part 2C randomized BMS-986288 with nivolumab, cohort 1, against regorafenib, cohort 2; cohort 3 holds
#   crossovers from regorafenib
# NCT02048371: regorafenib was randomized against placebo only in cohorts A and B; cohorts C to E were single-arm
# NCT00096200: arms A and B (both sorafenib) were randomized; arm C holds crossovers from arm A to arm B
# NCT01371981: arms A and B randomized bortezomib; sorafenib (arm C) was assigned by FLT3-ITD status
# NCT05007106: only cohort A1 (cervical cancer) was randomized; the lenvatinib cohorts were assigned by cancer type
RANDOMIZED_PART = {"NCT03994601": re.compile(r"^Treatment 2C: Cohort [12]\b"),
                   "NCT02048371": re.compile(r"^Cohort [AB]: "),
                   "NCT00096200": re.compile(r"^Arm [AB]$"),
                   "NCT01371981": re.compile(r"^Arm [AB]$"),
                   "NCT05007106": re.compile(r"^Cohort A1 ")}
RL = re.compile(r"lymphoedema|lymphedema|chylothorax|chylous|chyl|lymphorrh|lymphangiectas", re.I)
RLX = re.compile(r"chylomicron|lymphocele|lymphadeno|lymphoma", re.I)


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return 0.0


def mh(df):
    """Mantel-Haenszel risk ratio with the Greenland-Robins 95% confidence interval."""
    a, n1, c, n0 = df.exp_affected, df.exp_n, df.comp_affected, df.comp_n
    N = n1 + n0
    R_, S_ = (a * n0 / N).sum(), (c * n1 / N).sum()
    Pgr = ((n1 * n0 * (a + c) - a * c * N) / N ** 2).sum()
    rr, se = R_ / S_, math.sqrt(Pgr / (R_ * S_))
    return rr, math.exp(math.log(rr) - 1.96 * se), math.exp(math.log(rr) + 1.96 * se)


def load(f):
    return json.loads(gzip.decompress(f.read_bytes()))


def pazopanib_study():
    d = load(D / "studies" / "NCT00827372.json.gz")
    ps, rs = d["protocolSection"], d["resultsSection"]
    om = rs["outcomeMeasuresModule"]["outcomeMeasures"][0]
    res = {"title": ps["identificationModule"]["briefTitle"], "enrolled": ps["designModule"]["enrollmentInfo"]["count"],
           "primary_outcome": om["title"], "param": om["paramType"], "dispersion": om["dispersionType"],
           "unit": om["unitOfMeasure"], "timepoints": []}
    for c in om["classes"]:
        m = c["categories"][0]["measurements"][0]
        res["timepoints"].append({"title": c["title"], "mean": float(m["value"]), "sd": float(m["spread"])})
    flow = rs["participantFlowModule"]
    res["recruitment_details"] = flow["recruitmentDetails"]
    per = flow["periods"][0]
    res["completed"] = int(next(m for m in per["milestones"] if m["type"] == "COMPLETED")["achievements"][0]["numSubjects"])
    res["withdrawn_adverse_event"] = int(next(w for w in per["dropWithdraws"] if w["type"] == "Adverse Event")["reasons"][0]["numSubjects"])
    nums = re.findall(r"(\d+) patients at Cycle 2", res["recruitment_details"])
    res["n_cycle2"] = int(nums[0])
    return res


def main():
    OUT.mkdir(exist_ok=True)
    rows, term_tally, n_cand, eye, child_only, set_aside = [], {}, 0, [], [], []
    for f in sorted((D / "studies").glob("NCT*.json.gz")):
        d = load(f)
        ps = d["protocolSection"]
        nct = ps["identificationModule"]["nctId"]
        alloc = ps.get("designModule", {}).get("designInfo", {}).get("allocation")
        if alloc != "RANDOMIZED" or not d.get("hasResults"):
            continue
        ivs = ps.get("armsInterventionsModule", {}).get("interventions", [])
        txt = " ".join(i.get("name", "") + " " + " ".join(i.get("otherNames", [])) for i in ivs)
        if not RV3G.search(txt):
            continue
        n_cand += 1
        ae = d.get("resultsSection", {}).get("adverseEventsModule", {})
        groups = ae.get("eventGroups", [])
        idm = ps["identificationModule"]
        about = " ".join([idm.get("briefTitle", ""), idm.get("officialTitle", ""), txt]
                         + [i.get("description", "") for i in ivs] + [g.get("title") or "" for g in groups])
        if EYE.search(about):
            eye.append(nct)
            continue
        if ps.get("eligibilityModule", {}).get("stdAges") == ["CHILD"]:
            child_only.append(nct)
            continue
        # repeat listings at a later data cutoff: keep the groups with the earliest cutoff date in the title
        dates = {}
        for g in groups:
            m = CUTOFF_DATE.search(g.get("title") or "")
            if m:
                dates[g["id"]] = pd.Timestamp(f"{m.group(1)} {m.group(2)} {m.group(3)}")
        first = min(dates.values()) if len(set(dates.values())) > 1 else None
        exp, comp = [], []
        for g in groups:
            title = g.get("title") or ""
            reason = None
            if NOT_ARM.search(title):
                reason = "not a concurrent randomized arm"
            elif first is not None and g["id"] in dates and dates[g["id"]] > first:
                reason = "later data cutoff"
            elif nct in RANDOMIZED_PART and not RANDOMIZED_PART[nct].search(title):
                reason = "outside the randomized part"
            if reason:
                set_aside.append({"nct_id": nct, "group": title, "n_at_risk": num(g.get("seriousNumAtRisk")),
                                  "reason": reason})
                continue
            gt = PLACEBO_MATCH.sub(" ", title + " " + (g.get("description") or ""))
            v, x = bool(RV3G.search(gt)), bool(REX.search(gt))
            if v and not x:
                exp.append(g)
            elif not v and not x:
                comp.append(g)
        if not exp or not comp:
            continue
        aff = {}
        for table in ("seriousEvents", "otherEvents"):
            for ev in ae.get(table, []):
                term = ev.get("term") or ""
                if not RL.search(term) or RLX.search(term):
                    continue
                for s in ev.get("stats", []):
                    a = num(s.get("numAffected"))
                    aff[s["groupId"]] = max(aff.get(s["groupId"], 0.0), a)
                    if a > 0:
                        term_tally[term.strip().lower()] = term_tally.get(term.strip().lower(), 0) + 1
        n_e = sum(num(g.get("seriousNumAtRisk")) for g in exp)
        n_c = sum(num(g.get("seriousNumAtRisk")) for g in comp)
        if n_e <= 0 or n_c <= 0:
            continue
        conds = " ".join(ps.get("conditionsModule", {}).get("conditions", []))
        rows.append({"nct_id": nct, "breast": bool(re.search(r"breast", conds, re.I)), "exp_affected": sum(aff.get(g["id"], 0.0) for g in exp), "exp_n": n_e,
                     "comp_affected": sum(aff.get(g["id"], 0.0) for g in comp), "comp_n": n_c,
                     "exp_groups": " | ".join(g.get("title", "") for g in exp),
                     "comp_groups": " | ".join(g.get("title", "") for g in comp)})
    df = pd.DataFrame(rows).sort_values("nct_id").reset_index(drop=True)
    df.to_csv(OUT / "ctgov_trials.tsv", sep="\t", index=False)
    rr, lo, hi = mh(df)
    a, n1, c, n0 = df.exp_affected, df.exp_n, df.comp_affected, df.comp_n
    ev = df[(a + c) > 0]
    sa = pd.DataFrame(set_aside)
    sa.to_csv(OUT / "ctgov_groups_set_aside.tsv", sep="\t", index=False)
    in_pool = sa[sa.nct_id.isin(set(df.nct_id))]
    pool = {"n_records": len(list((D / "studies").glob("NCT*.json.gz"))), "n_randomised_with_results_and_v3": n_cand,
            "n_eye_trials": len(eye), "eye_trials": eye, "n_child_only_trials": len(child_only),
            "child_only_trials": child_only,
            "groups_set_aside_in_pooled_trials": int(len(in_pool)),
            "trials_with_groups_set_aside": int(in_pool.nct_id.nunique()),
            "n_trials": int(len(df)), "trials_with_events": int(len(ev)),
            "events_exp": float(a.sum()), "n_exp": float(n1.sum()), "events_comp": float(c.sum()), "n_comp": float(n0.sum()),
            "mh_rr": rr, "lo": lo, "hi": hi,
            "crude_rate_exp_per_1000": 1e3 * a.sum() / n1.sum(), "crude_rate_comp_per_1000": 1e3 * c.sum() / n0.sum(),
            "term_rows_with_events": dict(sorted(term_tally.items())),
            "trials_with_events_list": ev[["nct_id", "exp_affected", "exp_n", "comp_affected", "comp_n"]].to_dict(orient="records")}
    # leave-one-out over the trials with events
    loo = []
    for i in ev.index:
        r2, l2, h2 = mh(df.drop(index=i))
        loo.append({"dropped": df.nct_id[i], "mh_rr": r2, "lo": l2, "hi": h2})
    nb = df[~df.breast]
    r2, l2, h2 = mh(nb)
    pool["no_breast_trials"] = {"n_trials": int(len(nb)), "n_breast_trials": int(df.breast.sum()),
                                "events_exp": float(nb.exp_affected.sum()), "events_comp": float(nb.comp_affected.sum()),
                                "mh_rr": r2, "lo": l2, "hi": h2}
    bo = df[df.breast]
    r3, l3, h3 = mh(bo)
    pool["breast_trials"] = {"n_trials": int(len(bo)), "events_exp": float(bo.exp_affected.sum()),
                             "n_exp": float(bo.exp_n.sum()), "events_comp": float(bo.comp_affected.sum()),
                             "n_comp": float(bo.comp_n.sum()), "mh_rr": r3, "lo": l3, "hi": h3}
    pool["leave_one_out"] = loo
    pool["leave_one_out_max_hi"] = max(x["hi"] for x in loo)
    pool["leave_one_out_min_rr"] = min(x["mh_rr"] for x in loo)
    pool["leave_one_out_max_rr"] = max(x["mh_rr"] for x in loo)
    (OUT / "ctgov_pool.json").write_text(json.dumps(pool, indent=1, sort_keys=True) + "\n")
    print(json.dumps({k: v for k, v in pool.items() if k not in ("leave_one_out", "trials_with_events_list")}, indent=1))
    print(df[df.breast][["nct_id", "exp_affected", "exp_n", "comp_affected", "comp_n"]].to_string())
    print(ev.to_string())
    (OUT / "nct00827372.json").write_text(json.dumps(pazopanib_study(), indent=1, sort_keys=True) + "\n")
    print("done")


if __name__ == "__main__":
    main()
