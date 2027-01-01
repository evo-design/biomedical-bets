#!/usr/bin/env python3
"""Write numbers.json: every number shown in the web copy and the figure caption, rounded in code.

    python3 -I analysis/aav-trial-terminations/04_numbers.py
"""
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import A, RES  # noqa: E402


def r(x, d=1):
    return round(float(x), d)


def sig(x, n=3):
    return float(f"{float(x):.{n}g}")


def block(row, pct_d=1):
    """Counts, shares with Wilson intervals, conditional-MLE odds ratio with exact 95% interval, Fisher p."""
    out = dict(k1=int(row.k1), n1=int(row.n1), pct1=r(row.pct1, pct_d), lo1=r(row.lo1, pct_d), hi1=r(row.hi1, pct_d),
               k2=int(row.k2), n2=int(row.n2), pct2=r(row.pct2, pct_d), lo2=r(row.lo2, pct_d), hi2=r(row.hi2, pct_d),
               p=sig(row.p, 2))
    for k in ("or_cmle", "or_lo", "or_hi"):
        v = float(row[k])
        out[k.replace("or_cmle", "or")] = (None if v == float("inf") else (r(v, 2) if v < 10 else r(v, 1)))
    return out


# Terminations outside the eye that test the same product as another listed termination (from the programme column of
# safety_events_check.tsv), mapped to one trial of that product, for the count by product.
SAME_PRODUCT = {"NCT05429372": "NCT03362502",   # fordadistrogene movaparvovec
                "NCT05164471": "NCT03369444",   # FLT180a (verbrinacogene setparvovec)
                "NCT06597656": "NCT06241950",   # delandistrogene moxeparvovec
                "NCT00534703": "NCT02346422",   # AAV1/SERCA2a (MYDICAR)
                "NCT01966887": "NCT02346422"}


def safety_check(term_out):
    """Tally safety_events_check.tsv (curated by a language model, see README; one row per termination outside the
    eye, with any safety event disclosed before the stop). Fails if its trials or stated-reason codes differ from the primary set."""
    sc = pd.read_csv(A / "safety_events_check.tsv", sep="\t", comment="#", dtype=str).fillna("")
    if set(sc.nct) != set(term_out.nct) or len(sc) != len(term_out):
        raise SystemExit("safety_events_check.tsv does not list exactly the terminations outside the eye")
    coded = term_out.set_index("nct").stop_reason
    bad = [x for x in sc.itertuples() if coded[x.nct] != x.stated_reason]
    if bad:
        raise SystemExit(f"stated_reason differs from review_records.tsv for {[x.nct for x in bad]}")
    if not set(sc.prior_safety_event) <= {"yes", "no"}:
        raise SystemExit("prior_safety_event must be yes or no")
    ev = sc[sc.prior_safety_event == "yes"]
    if (ev.event_class == "none").any() or (sc[sc.prior_safety_event == "no"].event_class != "none").any():
        raise SystemExit("event_class inconsistent with prior_safety_event")
    hold_death = ev.event_class.str.contains("clinical_hold|death")
    nonclin = sc.stated_reason.isin(["business", "administrative", "operational"])
    nt = len(sc)
    # One-year window (the page's proposed test): the most recent counted event first made public within 365 days before the stop.
    # stop_date may be YYYY-MM (read as the first of the month); latest_new_event_disclosed must be a full date.
    stop = pd.to_datetime(ev.stop_date.where(ev.stop_date.str.len() > 7, ev.stop_date + "-01"), format="%Y-%m-%d")
    last = pd.to_datetime(ev.latest_new_event_disclosed, format="%Y-%m-%d")
    lag = (stop - last).dt.days
    if (lag < 0).any():
        raise SystemExit(f"event disclosed after stop for {list(ev.nct[lag < 0])}")
    if (sc[sc.prior_safety_event == "no"].latest_new_event_disclosed != "").any():
        raise SystemExit("latest_new_event_disclosed given for a trial without a counted event")
    in_year = lag <= 365
    regimen = ev.event_class == "regimen_related_sae"
    safety_stop = ev.stated_reason == "safety"
    if not set(SAME_PRODUCT) | set(SAME_PRODUCT.values()) <= set(sc.nct):
        raise SystemExit("SAME_PRODUCT names a trial missing from safety_events_check.tsv")
    product = sc.nct.map(lambda x: SAME_PRODUCT.get(x, x))
    n_prod = int(product.nunique())
    k_prod = int(product[sc.prior_safety_event == "yes"].nunique())
    return dict(trials=nt, prior_event=int(len(ev)), prior_event_pct=r(100 * len(ev) / nt, 1),
                prior_event_without_safety_stop=int((~safety_stop).sum()),
                in_year_before_without_safety_stop=int((in_year & ~safety_stop).sum()),
                products=n_prod, prior_event_products=k_prod, prior_event_products_pct=r(100 * k_prod / n_prod, 1),
                hold_or_death=int(hold_death.sum()), hold_or_death_pct=r(100 * hold_death.sum() / nt, 1),
                hold=int(ev.event_class.str.contains("clinical_hold").sum()),
                death=int(ev.event_class.str.contains("death").sum()),
                sae_only=int((~hold_death).sum()),
                in_year_before=int(in_year.sum()), in_year_before_pct=r(100 * in_year.sum() / nt, 1),
                in_year_before_nct=sorted(ev.nct[in_year]),
                regimen_only=int(regimen.sum()),
                prior_event_without_regimen_only=int((~regimen).sum()),
                prior_event_without_regimen_or_safety_stop=int((~regimen & ~safety_stop).sum()),
                prior_event_without_regimen_or_safety_stop_pct=r(100 * (~regimen & ~safety_stop).sum() / nt, 1),
                nonclinical_k=int((nonclin & (sc.prior_safety_event == "yes")).sum()), nonclinical_n=int(nonclin.sum()),
                business_k=int(((sc.stated_reason == "business") & (sc.prior_safety_event == "yes")).sum()),
                business_n=int((sc.stated_reason == "business").sum()),
                lose_threshold_quarter=nt / 4, lose_met=bool(len(ev) > nt / 4))


def main():
    net = pd.read_csv(RES / "search_net.tsv", sep="\t").set_index("query")
    con = pd.read_csv(RES / "contrasts.tsv", sep="\t").set_index("analysis")
    rc = pd.read_csv(RES / "reason_contrasts.tsv", sep="\t").set_index("analysis")
    rt = pd.read_csv(RES / "route_tests.tsv", sep="\t").set_index("analysis")
    routes = pd.read_csv(RES / "routes.tsv", sep="\t").set_index("route")
    era = pd.read_csv(RES / "era_routes.tsv", sep="\t")
    reasons = pd.read_csv(RES / "reasons.tsv", sep="\t")
    loso = pd.read_csv(RES / "leave_one_sponsor_out.tsv", sep="\t")
    summ = json.loads((RES / "summary.json").read_text())
    claim_checks = pd.read_csv(RES / "claim_checks.tsv", sep="\t")
    prim = pd.read_csv(RES / "primary_set.tsv", sep="\t", dtype=str).fillna("")

    n = {}
    man = {q: net.loc[q] for q in net.index if q.startswith("q")}
    n["registry"] = dict(api_version=str(next(iter(man.values())).apiVersion),
                         data_timestamp=str(next(iter(man.values())).dataTimestamp),
                         accessed=str(next(iter(man.values())).accessed),
                         records_per_query={q: int(v.records) for q, v in man.items()},
                         union=int(net.loc["union"].records), aav_selected=int(net.loc["aav_selected"].records),
                         vasculitis_dropped=int(net.loc["vasculitis_dropped"].records))
    n["review"] = dict(records_reviewed=int(summ["n_records_reviewed"]),
                       records_excluded=int(summ["n_records_excluded_review"]),
                       closed_included=int(summ["n_closed_included"]),
                       followup_records_closed=int(summ["n_followup_closed"]),
                       primary_trials=int(len(prim)),
                       stop_code_agree=int(summ["stop_code_agree"]), stop_code_n=int(summ["stop_code_n"]))
    p = con.loc["primary"]
    n["primary"] = block(p)
    n["primary"]["share_ratio"] = r(p.pct1 / p.pct2, 1)
    n["primary"]["n_sponsors"] = int(prim.sponsor.nunique())
    n["sensitivity"] = {k: block(con.loc[k]) for k in con.index if k != "primary"}
    n["reason_contrasts"] = {k: block(rc.loc[k]) for k in rc.index}

    piv = reasons.pivot(index="reason", columns="group", values="n")
    tot = reasons.groupby("group").total.first()
    no = {k: int(v) for k, v in piv["non_ocular"].items()}
    oc = {k: int(v) for k, v in piv["ocular"].items()}
    n["reasons"] = dict(non_ocular=no, ocular=oc, non_ocular_total=int(tot["non_ocular"]),
                        ocular_total=int(tot["ocular"]))
    nt = int(tot["non_ocular"])
    nonclin = no["business"] + no["administrative"] + no["operational"]
    noreason = no["unspecified"] + no["none"]
    n["reasons"]["non_ocular_nonclinical"] = nonclin
    n["reasons"]["non_ocular_nonclinical_pct"] = r(100 * nonclin / nt, 0)
    n["reasons"]["non_ocular_business_pct"] = r(100 * no["business"] / nt, 0)
    n["reasons"]["non_ocular_no_reason"] = noreason
    n["reasons"]["worst_case_safety"] = no["safety"] + noreason
    n["reasons"]["worst_case_safety_pct"] = r(100 * (no["safety"] + noreason) / nt, 1)
    n["reasons"]["safety_pct"] = r(100 * no["safety"] / nt, 1)
    n["reasons"]["gt005_ocular_terminations"] = int(summ["gt005_ocular_terminations"])

    n["routes"] = {k: dict(k=int(v.k), n=int(v.n), pct=(None if v.n == 0 else r(v.pct, 1)))
                   for k, v in routes.iterrows()}
    loc = routes.loc[["local_cns", "muscle", "other_local"]]
    n["routes"]["local_all"] = dict(k=int(loc.k.sum()), n=int(loc.n.sum()), pct=r(100 * loc.k.sum() / loc.n.sum(), 1))
    n["routes"]["systemic_or_local_n"] = int(routes.loc["systemic"].n + loc.n.sum())
    n["route_tests"] = {k: block(rt.loc[k]) for k in rt.index}
    n["route_tests"]["systemic_vs_local_era_mh"] = dict(or_=r(summ["sys_local_era_mh_or"], 2),
                                                        lo=r(summ["sys_local_era_mh_lo"], 2),
                                                        hi=r(summ["sys_local_era_mh_hi"], 2),
                                                        p=sig(summ["sys_local_era_mh_p"], 2))
    n["era"] = {f"{e.era}_{e.group}": dict(k=int(e.k), n=int(e.n), pct=r(e.pct, 0)) for e in era.itertuples()}
    n["stratified"] = dict(mh_or=r(summ["mh_or"], 2), mh_lo=r(summ["mh_lo"], 2), mh_hi=r(summ["mh_hi"], 1),
                           mh_p=sig(summ["mh_p"], 2), informative_strata=int(summ["mh_informative_strata"]))
    n["leave_one_sponsor_out"] = dict(min_or=r(loso.or_cmle.min(), 2), max_p=sig(loso.p.max(), 2),
                                      n_sponsors=int(len(loso)))
    n["claim_checks"] = {k.criterion: dict(value=k.value, failed=bool(k.failed)) for k in claim_checks.itertuples()}
    n["primary_ocular_without_gt005"] = dict(k=int(con.loc["ocular_without_GT005"].k2),
                                             n=int(con.loc["ocular_without_GT005"].n2),
                                             pct=r(con.loc["ocular_without_GT005"].pct2, 1))
    t = prim[prim.status == "TERMINATED"]
    n["reasons_by_route"] = {rt_: {k: int(v) for k, v in g.stop_reason.value_counts().sort_index().items()}
                             for rt_, g in t.groupby("route")}
    n["reasons_by_route"]["systemic_total"] = int((t.route == "systemic").sum())
    mus = prim[prim.route == "muscle"]
    n["muscle"] = dict(n=int(len(mus)), non_industry=int((mus.sponsor_class != "INDUSTRY").sum()),
                       median_start_year=int(pd.to_numeric(mus.start_year).median()))
    sy = pd.read_csv(RES / "stop_years.tsv", sep="\t")
    out = sy[(~sy.ocular) & (sy.stop_year >= 2021)]
    n["stop_years"] = dict(non_ocular_2021on=int(out.n.sum()), non_ocular_business_2021on=int(out.business.sum()))
    n["terminated_total"] = int(len(t))
    n["safety_check"] = safety_check(t[t.ocular == "False"])
    (A / "numbers.json").write_text(json.dumps(n, indent=1, sort_keys=True, ensure_ascii=False) + "\n")
    print(json.dumps(n["primary"], indent=1))


if __name__ == "__main__":
    main()
