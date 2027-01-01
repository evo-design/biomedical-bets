#!/usr/bin/env python3
"""Termination of ocular against non-ocular AAV gene-therapy trials, stop reasons, routes and sensitivity analyses.

    python3 -I analysis/aav-trial-terminations/03_analysis.py

Inputs: results/aav_records.tsv (step 02) and review_records.tsv (record review coded by a language model, see
README; one row per record with a closed or stopped status: inclusion, follow-up flag, infectious-disease flag, route class, coded stop reason).
Outputs (results/): primary_set.tsv, contrasts.tsv, routes.tsv, reasons.tsv, strata.tsv, leave_one_sponsor_out.tsv,
stop_years.tsv, claim_checks.tsv, summary.json.
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import A, RES, exact_or_ci, fisher, mantel_haenszel, wilson  # noqa: E402

CLOSED = ("COMPLETED", "TERMINATED")
STOPPED = ("TERMINATED", "WITHDRAWN", "SUSPENDED")
LOCAL = ("local_cns", "muscle", "other_local")
GT005 = {"NCT03846193", "NCT04437368", "NCT04566445"}   # the three trials of one ocular product (GT005)


def load():
    rec = pd.read_csv(RES / "aav_records.tsv", sep="\t", dtype=str).fillna("")
    rev = pd.read_csv(A / "review_records.tsv", sep="\t", dtype=str).fillna("")
    need = rec[rec.status.isin(CLOSED + STOPPED + ("UNKNOWN",))]
    missing = set(need.nct) - set(rev.nct)
    if missing:
        raise SystemExit(f"{len(missing)} records lack a review row: {sorted(missing)[:10]}")
    stale = rev.merge(rec[["nct", "status"]], on="nct", suffixes=("_rev", ""))
    changed = stale[stale.status_rev != stale.status]
    if len(changed):
        raise SystemExit(f"status changed since review: {changed[['nct', 'status_rev', 'status']].values.tolist()}")
    d = need.merge(rev.drop(columns=["status"]), on="nct", how="left")
    for c in ("include", "ltfu", "infection"):
        d[c] = d[c].astype(int)
    d = d[d.include == 1].copy()
    d["ocular"] = d.route == "ocular"
    d["terminated"] = d.status == "TERMINATED"
    d["start_year"] = pd.to_numeric(d.start.str[:4], errors="coerce")
    d["stop_year"] = pd.to_numeric(d.completion.str[:4], errors="coerce")
    return d.sort_values("nct").reset_index(drop=True)


NEG = re.compile(r"not (?:due to|related to|based on|because of)[^.;]*(?:safety|efficacy)|unrelated to[^.;]*safety|"
                 r"no safety concern|not ending early because of medical", re.I)
RULES = [("safety", re.compile(r"safety|adverse event|toxic|death|died|fatal|thrombotic|clinical hold", re.I)),
         ("efficacy", re.compile(r"efficacy|futility|clinical benefit", re.I)),
         ("administrative", re.compile(r"rolled over|rollover|long-term (?:follow-up|safety|extension)|"
                                       r"another clinical study", re.I)),
         ("business", re.compile(r"business|strategic|sponsor|financ|funding|portfolio|discontinu|priorit|"
                                 r"corporate|cessation|commercial|decided|program|asset", re.I)),
         ("operational", re.compile(r"accrual|enrol|recruit|covid|regulatory|requirement|retirement", re.I))]


def rule_code(why):
    """Keyword coding of a why-stopped text, used only to check the hand coding in review_records.tsv."""
    w = NEG.sub(" ", why or "")
    if not w.strip():
        return "none"
    for code, rx in RULES:
        if rx.search(w):
            return code
    return "unspecified"


def contrast(name, a, b, event="terminated", note=""):
    """a: non-ocular (or first) group, b: ocular (or second) group."""
    k1, n1, k2, n2 = int(a[event].sum()), len(a), int(b[event].sum()), len(b)
    o, p, _ = fisher(k1, n1, k2, n2)
    cmle, (lo, hi) = exact_or_ci(k1, n1, k2, n2)
    w1, w2 = wilson(k1, n1), wilson(k2, n2)
    return dict(analysis=name, k1=k1, n1=n1, pct1=100 * k1 / n1, lo1=100 * w1[0], hi1=100 * w1[1],
                k2=k2, n2=n2, pct2=100 * k2 / n2, lo2=100 * w2[0], hi2=100 * w2[1],
                odds_ratio=o, or_cmle=cmle, or_lo=lo, or_hi=hi, p=p, note=note)


def main():
    d = load()
    closed = d[d.status.isin(CLOSED)]
    prim = closed[closed.ltfu == 0]
    if prim.empty:
        raise SystemExit("empty primary set")
    prim.drop(columns=["summary", "intr_desc", "arm_desc", "official"]).to_csv(
        RES / "primary_set.tsv", sep="\t", index=False)
    no, oc = prim[~prim.ocular], prim[prim.ocular]

    rows = [contrast("primary", no, oc, note="closed dosing trials (no follow-up-only records)")]
    c_all = closed
    rows.append(contrast("with_followup_records", c_all[~c_all.ocular], c_all[c_all.ocular],
                         note="follow-up and rollover records included"))
    adm = prim[~(prim.terminated & (prim.stop_reason == "administrative"))]
    rows.append(contrast("drop_administrative_stops", adm[~adm.ocular], adm[adm.ocular],
                         note="terminations that moved participants to another study removed"))
    ni = prim[prim.infection == 0]
    rows.append(contrast("no_infectious_disease", ni[~ni.ocular], ni[ni.ocular],
                         note="vectored vaccines, antibodies, HIV and hepatitis C uses removed"))
    rows.append(contrast("ocular_without_GT005", no, oc[~oc.nct.isin(GT005)],
                         note="three trials of one ocular product removed"))
    ind = prim[prim.sponsor_class == "INDUSTRY"]
    rows.append(contrast("industry_sponsor_only", ind[~ind.ocular], ind[ind.ocular]))
    rec = prim[prim.start_year >= 2015]
    rows.append(contrast("start_2015_or_later", rec[~rec.ocular], rec[rec.ocular]))
    st = d[(d.ltfu == 0) & d.status.isin(("COMPLETED",) + STOPPED)].copy()
    st["stopped"] = st.status.isin(STOPPED)
    rows.append(contrast("stopped_incl_withdrawn_suspended", st[~st.ocular], st[st.ocular], event="stopped",
                         note="withdrawn and suspended counted as stopped"))
    un = d[(d.ltfu == 0) & d.status.isin(CLOSED + ("UNKNOWN",))].copy()
    un["term_or_unknown"] = un.status.isin(("TERMINATED", "UNKNOWN"))
    rows.append(contrast("unknown_counted_as_terminated", un[~un.ocular], un[un.ocular], event="term_or_unknown",
                         note="records with unknown status counted as terminated in both groups"))
    con = pd.DataFrame(rows)
    con.to_csv(RES / "contrasts.tsv", sep="\t", index=False, float_format="%.6g")

    # route within the primary set
    rrows = []
    for r in ("systemic", "local_cns", "muscle", "other_local", "mixed", "unclassified", "ocular"):
        g = prim[prim.route == r]
        k, n = int(g.terminated.sum()), len(g)
        lo, hi = wilson(k, n)
        rrows.append(dict(route=r, k=k, n=n, pct=100 * k / n if n else np.nan, lo=100 * lo, hi=100 * hi))
    routes = pd.DataFrame(rrows)
    sysg, locg = prim[prim.route == "systemic"], prim[prim.route.isin(LOCAL)]
    route_tests = [contrast("systemic_vs_local", sysg, locg),
                   contrast("local_vs_ocular", locg, oc),
                   contrast("systemic_vs_ocular", sysg, oc),
                   contrast("local_cns_vs_ocular", prim[prim.route == "local_cns"], oc)]
    recent = prim[prim.start_year >= 2015]
    route_tests += [contrast("systemic_vs_local_start2015on", recent[recent.route == "systemic"],
                             recent[recent.route.isin(LOCAL)]),
                    contrast("local_vs_ocular_start2015on", recent[recent.route.isin(LOCAL)],
                             recent[recent.ocular])]
    routes.to_csv(RES / "routes.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(route_tests).to_csv(RES / "route_tests.tsv", sep="\t", index=False, float_format="%.6g")

    # stop reasons
    cats = ["business", "administrative", "operational", "efficacy", "safety", "unspecified", "none"]
    rs = []
    for grp, g in (("non_ocular", no[no.terminated]), ("ocular", oc[oc.terminated]),
                   ("non_ocular_all_closed", closed[~closed.ocular & closed.terminated])):
        vc = g.stop_reason.value_counts()
        bad = set(vc.index) - set(cats)
        if bad:
            raise SystemExit(f"unknown stop codes {bad}")
        for c in cats:
            rs.append(dict(group=grp, reason=c, n=int(vc.get(c, 0)), total=len(g)))
    reasons = pd.DataFrame(rs)
    reasons.to_csv(RES / "reasons.tsv", sep="\t", index=False)

    # reason-specific termination shares: each reason class as the event, every closed dosing trial in the denominator
    rc = []
    for name, codes in (("clinical_safety_or_efficacy", ("safety", "efficacy")),
                        ("business", ("business",)),
                        ("business_administrative_operational", ("business", "administrative", "operational")),
                        ("no_reason_given", ("unspecified", "none"))):
        q = prim.copy()
        q["ev"] = q.terminated & q.stop_reason.isin(codes)
        rc.append(contrast(name, q[~q.ocular], q[q.ocular], event="ev"))
    pd.DataFrame(rc).to_csv(RES / "reason_contrasts.tsv", sep="\t", index=False, float_format="%.6g")
    print(pd.DataFrame(rc)[["analysis", "k1", "n1", "pct1", "k2", "n2", "pct2", "odds_ratio", "or_lo", "or_hi", "p"]]
          .to_string(float_format=lambda x: f"{x:.3g}"))

    # keyword coding as a check on the hand coding of stop reasons
    sc = d[d.status.isin(STOPPED)][["nct", "status", "why", "stop_reason"]].copy()
    sc["rule_code"] = sc.why.map(rule_code)
    sc["agree"] = sc.rule_code == sc.stop_reason
    sc.sort_values("nct").to_csv(RES / "stop_code_check.tsv", sep="\t", index=False)
    print(f"hand against keyword coding: {int(sc.agree.sum())}/{len(sc)} agree")
    print(sc[~sc.agree][["nct", "stop_reason", "rule_code", "why"]].to_string(max_colwidth=90))

    # stratification: sponsor class, phase group, start era
    p = prim.copy()
    p["industry"] = np.where(p.sponsor_class == "INDUSTRY", "industry", "other")

    def phase_group(x):
        if "PHASE3" in x or ("PHASE2" in x and "PHASE1" not in x):
            return "phase2plus"
        if "PHASE1" in x or "EARLY_PHASE1" in x:
            return "phase1"
        return "na"
    p["phase_group"] = p.phases.map(phase_group)
    p["era"] = pd.cut(p.start_year, [0, 2014, 2019, 3000], labels=["before2015", "2015_2019", "2020on"]).astype(str)
    strata_rows, strata = [], []
    for key, g in p.groupby(["industry", "phase_group", "era"]):
        a, b = g[~g.ocular], g[g.ocular]
        strata_rows.append(dict(industry=key[0], phase_group=key[1], era=key[2], k1=int(a.terminated.sum()),
                                n1=len(a), k2=int(b.terminated.sum()), n2=len(b)))
        strata.append((int(a.terminated.sum()), len(a), int(b.terminated.sum()), len(b)))
    mh, (mlo, mhi), mp = mantel_haenszel(strata)
    sdf = pd.DataFrame(strata_rows)
    sdf["informative"] = (sdf.n1 > 0) & (sdf.n2 > 0)
    sdf.to_csv(RES / "strata.tsv", sep="\t", index=False)

    # systemic against local non-ocular trials, stratified by start era only
    era_strata = []
    for e, g in p.groupby("era"):
        a, b = g[g.route == "systemic"], g[g.route.isin(LOCAL)]
        era_strata.append((int(a.terminated.sum()), len(a), int(b.terminated.sum()), len(b)))
    sl_mh, (sl_lo, sl_hi), sl_p = mantel_haenszel(era_strata)
    era_rows = []
    for e, g in p.groupby("era"):
        for grp, sub in (("systemic", g[g.route == "systemic"]), ("local", g[g.route.isin(LOCAL)]),
                         ("ocular", g[g.ocular])):
            k, n = int(sub.terminated.sum()), len(sub)
            lo, hi = wilson(k, n)
            era_rows.append(dict(era=e, group=grp, k=k, n=n, pct=100 * k / n if n else np.nan, lo=100 * lo,
                                 hi=100 * hi))
    pd.DataFrame(era_rows).to_csv(RES / "era_routes.tsv", sep="\t", index=False, float_format="%.6g")

    # leave one lead sponsor out
    lo_rows = []
    for s in sorted(prim.sponsor.unique()):
        g = prim[prim.sponsor != s]
        c = contrast(f"drop:{s}", g[~g.ocular], g[g.ocular])
        c["sponsor"] = s
        c["n_dropped"] = int((prim.sponsor == s).sum())
        lo_rows.append(c)
    loso = pd.DataFrame(lo_rows).sort_values(["odds_ratio", "sponsor"]).reset_index(drop=True)
    loso.to_csv(RES / "leave_one_sponsor_out.tsv", sep="\t", index=False, float_format="%.6g")

    # when the non-ocular stops happened (completion date of terminated records)
    t = prim[prim.terminated].copy()
    t["business"] = t.stop_reason == "business"
    # dropna=False keeps the terminated records without a completion date (stop_year empty)
    yrs = t.groupby(["ocular", "stop_year"], dropna=False).agg(n=("nct", "size"), business=("business", "sum")).reset_index()
    yrs.to_csv(RES / "stop_years.tsv", sep="\t", index=False)

    # conditions under which the claim fails (claim_checks.tsv)
    pr = con.set_index("analysis").loc["primary"]
    n_term = int(no.terminated.sum())
    n_safety = int(((no.terminated) & (no.stop_reason == "safety")).sum())
    claim_checks = [
        dict(criterion="K1", rule="primary OR < 1, or its 95% interval below 2",
             value=f"OR {pr.or_cmle:.3g} ({pr.or_lo:.3g}-{pr.or_hi:.3g})",
             failed=bool(pr.or_cmle < 1 or pr.or_hi < 2)),
        dict(criterion="K2", rule="more than a quarter of non-ocular terminations state a safety reason",
             value=f"{n_safety}/{n_term}", failed=bool(n_safety / n_term > 0.25)),
        dict(criterion="K3", rule="Mantel-Haenszel OR < 1.5 with 95% interval excluding 2",
             value=f"MH OR {mh:.3g} ({mlo:.3g}-{mhi:.3g})", failed=bool(mh < 1.5 and mhi < 2)),
        dict(criterion="K4", rule="dropping one lead sponsor brings the OR below 1.5",
             value=f"minimum OR {loso.or_cmle.min():.3g} ({loso.iloc[0].sponsor})",
             failed=bool(loso.or_cmle.min() < 1.5)),
    ]
    pd.DataFrame(claim_checks).to_csv(RES / "claim_checks.tsv", sep="\t", index=False)

    summary = dict(sys_local_era_mh_or=sl_mh, sys_local_era_mh_lo=sl_lo, sys_local_era_mh_hi=sl_hi,
                   sys_local_era_mh_p=sl_p, mh_or=mh, mh_lo=mlo, mh_hi=mhi, mh_p=mp, mh_informative_strata=int(sdf.informative.sum()),
                   loso_min_or=float(loso.or_cmle.min()), loso_min_sponsor=str(loso.iloc[0].sponsor),
                   loso_max_p=float(loso.p.max()), loso_max_p_sponsor=str(loso.sort_values("p").iloc[-1].sponsor),
                   n_closed_included=len(closed), n_followup_closed=int(closed.ltfu.sum()),
                   n_records_reviewed=None)
    rev = pd.read_csv(A / "review_records.tsv", sep="\t")
    summary["n_records_reviewed"] = len(rev)
    summary["stop_code_agree"] = int(sc.agree.sum())
    summary["stop_code_n"] = int(len(sc))
    summary["n_records_excluded_review"] = int((rev.include == 0).sum())
    summary["gt005_ocular_terminations"] = int((oc.terminated & oc.nct.isin(GT005)).sum())
    (RES / "summary.json").write_text(json.dumps(summary, indent=1, sort_keys=True) + "\n")

    print(con[["analysis", "k1", "n1", "pct1", "k2", "n2", "pct2", "odds_ratio", "or_lo", "or_hi", "p"]]
          .to_string(float_format=lambda x: f"{x:.3g}"))
    print(routes.to_string())
    print(pd.DataFrame(route_tests)[["analysis", "k1", "n1", "k2", "n2", "odds_ratio", "or_lo", "or_hi", "p"]]
          .to_string(float_format=lambda x: f"{x:.3g}"))
    print(reasons.pivot(index="reason", columns="group", values="n").loc[cats])
    print(json.dumps(summary, indent=1))
    print(pd.DataFrame(claim_checks).to_string())
    print(yrs.to_string())


if __name__ == "__main__":
    main()
