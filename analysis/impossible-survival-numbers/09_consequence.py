#!/usr/bin/env python3
"""Step 9: how long confirmed errors have stood, and where else the trials are reported.

For every validation-split record whose flags were confirmed (a) or (b) (step 8), and separately for the
development-split records with a first-tier flag (illustrations only), the registry snapshot gives the date results
were first posted, the date of the last update, the outcome type of the flagged measure (primary or secondary), the
lead sponsor class, and the publications linked by the record (references of type RESULT or DERIVED, with PubMed
IDs). The record history is not available for automated download, so the time a figure has stood is bracketed: at
most the time since results were first posted, and at least the time since the last update (the figure is in the
current version, and the record has not changed since that update). Times run to the API data timestamp.

Outputs: results/consequence_records.tsv, results/consequence_summary.json.
"""
import csv
import json
from datetime import date

import numpy as np

from common import RES, iter_frame, outcome_measures

TS = date(2026, 12, 28)   # API data timestamp 2026-12-28T10:00:05 (results/frame_sizes.json)


def tsv(p):
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def years(d):
    """Years from a registry date (YYYY-MM-DD, or YYYY-MM read as the 15th) to the data timestamp."""
    parts = [int(x) for x in d.split("-")]
    return (TS - date(parts[0], parts[1], parts[2] if len(parts) > 2 else 15)).days / 365.25


def describe(st, measures):
    ps = st["protocolSection"]
    sm = ps["statusModule"]
    refs = ps.get("referencesModule", {}).get("references", []) or []
    linked = [r for r in refs if r.get("type") in ("RESULT", "DERIVED") and r.get("pmid")]
    oms = outcome_measures(st)
    types = sorted({(oms[m - 1].get("type") or "").upper() for m in measures if 0 < m <= len(oms)})
    first = sm.get("resultsFirstPostDateStruct", {}).get("date")
    last = sm.get("lastUpdatePostDateStruct", {}).get("date")
    return dict(results_first_posted=first, last_update_posted=last,
                years_since_results=round(years(first), 3) if first else "",
                years_since_last_update=round(years(last), 3) if last else "",
                updated_after_results=int(bool(first and last and last > first)),
                outcome_types=",".join(types), primary_outcome=int("PRIMARY" in types),
                sponsor_class=ps.get("sponsorCollaboratorsModule", {}).get("leadSponsor", {}).get("class", ""),
                phases=",".join(ps.get("designModule", {}).get("phases", []) or []),
                linked_publications=len(linked), linked_pmids=",".join(r["pmid"] for r in linked),
                enrollment=(ps.get("designModule", {}).get("enrollmentInfo") or {}).get("count", ""))


def stats(v):
    v = [x for x in v if x != ""]
    return dict(n=len(v), median=float(np.median(v)), min=float(min(v)), max=float(max(v))) if v else dict(n=0)


def main():
    adj = tsv(RES / "adjudication_records.tsv")
    flags = tsv(RES / "adjudication_flags.tsv")
    want = {}
    for r in adj:
        if r["error_tier"] in ("a", "b"):
            ms = {int(f["measure"]) for f in flags if f["nct"] == r["nct"] and f["tier"] in ("impossible", "inconsistent")
                  and f["final"] in ("a", "b")}
            want[r["nct"]] = dict(set="validation", frame=r["frame"], category=r["error_tier"], measures=ms)
    dev = [f for f in tsv(RES / "development" / "flags.tsv") if f["tier"] in ("impossible", "inconsistent")]
    for f in dev:
        w = want.setdefault(f["nct"], dict(set="development", frame=f["frame"], category="", measures=set()))
        if w["set"] == "development":
            w["measures"].add(int(f["measure"]))
    screen = {r["nct"]: r for r in tsv(RES / "all" / "records.tsv")}
    rows, base = [], {"primary": [], "secondary": []}
    for fr in ("primary", "secondary"):
        for st in iter_frame(fr):
            nct = st["protocolSection"]["identificationModule"]["nctId"]
            if nct in want:
                w = want[nct]
                rows.append(dict(nct=nct, set=w["set"], frame=w["frame"], category=w["category"],
                                 measures=",".join(map(str, sorted(w["measures"]))), **describe(st, w["measures"])))
            s = screen[nct]
            if s["split"] == "validation" and s["screenable"] == "1":
                base[fr].append(describe(st, []))
    if len(rows) != len(want):
        raise SystemExit(f"{len(want) - len(rows)} records not found")
    rows.sort(key=lambda r: (r["set"] != "validation", r["frame"], r["nct"]))
    cols = ["nct", "set", "frame", "category", "measures", "results_first_posted", "last_update_posted",
            "years_since_results", "years_since_last_update", "updated_after_results", "outcome_types",
            "primary_outcome", "sponsor_class", "phases", "linked_publications", "linked_pmids", "enrollment"]
    with open(RES / "consequence_records.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    summary = dict(data_timestamp=str(TS))
    for name, sel in (("validation_primary_a", lambda r: r["set"] == "validation" and r["frame"] == "primary"
                       and r["category"] == "a"),
                      ("validation_primary_ab", lambda r: r["set"] == "validation" and r["frame"] == "primary"),
                      ("validation_secondary_ab", lambda r: r["set"] == "validation" and r["frame"] == "secondary"),
                      ("validation_both_a", lambda r: r["set"] == "validation" and r["category"] == "a"),
                      ("development_flagged", lambda r: r["set"] == "development")):
        rr = [r for r in rows if sel(r)]
        summary[name] = dict(records=len(rr), years_since_results=stats([r["years_since_results"] for r in rr]),
                             years_since_last_update=stats([r["years_since_last_update"] for r in rr]),
                             primary_outcome=sum(r["primary_outcome"] for r in rr),
                             with_linked_publication=sum(r["linked_publications"] > 0 for r in rr),
                             industry=sum(r["sponsor_class"] == "INDUSTRY" for r in rr),
                             updated_after_results=sum(r["updated_after_results"] for r in rr))
    for fr, b in base.items():
        summary[f"all_screenable_validation_{fr}"] = dict(
            records=len(b), years_since_results=stats([r["years_since_results"] for r in b]),
            with_linked_publication=sum(r["linked_publications"] > 0 for r in b),
            industry=sum(r["sponsor_class"] == "INDUSTRY" for r in b))
    (RES / "consequence_summary.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps({k: (v if not isinstance(v, dict) else {kk: vv for kk, vv in v.items() if kk != "years_since_last_update"})
                      for k, v in summary.items()}, indent=1)[:3000])


if __name__ == "__main__":
    main()
