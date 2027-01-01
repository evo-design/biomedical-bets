#!/usr/bin/env python3
"""Parse the cached registry records, select AAV gene-therapy records, and call ocular status, route and follow-up.

    python3 -I analysis/aav-trial-terminations/02_parse_select.py

Writes
  results/aav_records.tsv      every record with AAV evidence (all statuses), with the automatic calls
  results/search_net.tsv       counts per query and of the union
The review of closed records (review_records.tsv, coded once by a language model reading each record; see README) is
applied in step 03.
"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (AAV_RE, AAV_WORDS_RE, EYE_RE, EYE_ROUTE_RE, LTFU_RE, RES, VASC_RE, call_route,  # noqa: E402
                    iter_records, manifests)


def j(xs):
    return " | ".join(x for x in xs if x)


def parse(q, s):
    ps = s["protocolSection"]
    idm = ps.get("identificationModule", {})
    st = ps.get("statusModule", {})
    cm = ps.get("conditionsModule", {})
    ai = ps.get("armsInterventionsModule", {})
    dm = ps.get("designModule", {})
    sp = ps.get("sponsorCollaboratorsModule", {})
    de = ps.get("descriptionModule", {})
    ivs = ai.get("interventions", []) or []
    arms = ai.get("armGroups", []) or []
    return dict(
        nct=idm.get("nctId"),
        first_query=q,
        title=idm.get("briefTitle", "") or "",
        official=idm.get("officialTitle", "") or "",
        acronym=idm.get("acronym", "") or "",
        status=st.get("overallStatus", "") or "",
        why=(st.get("whyStopped", "") or "").replace("\t", " ").replace("\n", " "),
        start=(st.get("startDateStruct", {}) or {}).get("date", "") or "",
        completion=(st.get("completionDateStruct", {}) or {}).get("date", "") or "",
        primary_completion=(st.get("primaryCompletionDateStruct", {}) or {}).get("date", "") or "",
        last_update=(st.get("lastUpdatePostDateStruct", {}) or {}).get("date", "") or "",
        first_posted=(st.get("studyFirstPostDateStruct", {}) or {}).get("date", "") or "",
        status_verified=st.get("statusVerifiedDate", "") or "",
        conditions=j(cm.get("conditions", []) or []),
        keywords=j(cm.get("keywords", []) or []),
        intr_types=j(sorted({i.get("type", "") for i in ivs})),
        intr_names=j(i.get("name", "") for i in ivs),
        intr_other=j(o for i in ivs for o in (i.get("otherNames", []) or [])),
        intr_desc=j((i.get("description", "") or "").replace("\n", " ") for i in ivs),
        arm_desc=j((a.get("description", "") or "").replace("\n", " ") for a in arms),
        summary=(de.get("briefSummary", "") or "").replace("\n", " "),
        detail=(de.get("detailedDescription", "") or "").replace("\n", " "),
        phases="|".join(dm.get("phases", []) or []),
        enrollment=(dm.get("enrollmentInfo", {}) or {}).get("count", ""),
        sponsor=(sp.get("leadSponsor", {}) or {}).get("name", "") or "",
        sponsor_class=(sp.get("leadSponsor", {}) or {}).get("class", "") or "",
        has_results=bool(s.get("hasResults", False)),
    )


def main():
    RES.mkdir(parents=True, exist_ok=True)
    man = manifests()
    rows = [parse(q, s) for q, s in iter_records()]
    df = pd.DataFrame(rows)
    if df.empty:
        raise SystemExit("no records parsed")
    if df.nct.duplicated().any():
        raise SystemExit("duplicate NCT identifiers after de-duplication")

    evid = (df.title + " " + df.official + " " + df.acronym + " " + df.intr_names + " " + df.intr_other + " "
            + df.intr_desc + " " + df.arm_desc + " " + df.summary + " " + df.keywords)
    df["aav_evidence"] = evid.str.contains(AAV_RE)
    vasc = (df.conditions + " " + df.title + " " + df.official + " " + df.keywords).str.contains(VASC_RE)
    df["vasculitis_only"] = vasc & ~evid.str.contains(AAV_WORDS_RE)
    sel = df[df.aav_evidence & ~df.vasculitis_only].copy()

    eye_text = sel.conditions + " " + sel.keywords + " " + sel.title + " " + sel.official
    route_text = sel.intr_names + " " + sel.intr_desc + " " + sel.arm_desc + " " + sel.title + " " + sel.official
    sel["ocular_auto"] = eye_text.str.contains(EYE_RE) | route_text.str.contains(EYE_ROUTE_RE)
    sel["route_auto"] = [("ocular" if o else call_route(t + " " + s))
                         for o, t, s in zip(sel.ocular_auto, route_text, sel.summary)]
    sel["ltfu_auto"] = (sel.title + " " + sel.official).str.contains(LTFU_RE)
    sel["start_year"] = pd.to_numeric(sel.start.str[:4], errors="coerce").astype("Int64")
    cols = ["nct", "first_query", "status", "why", "title", "official", "acronym", "conditions", "keywords",
            "intr_types", "intr_names", "intr_other", "intr_desc", "arm_desc", "summary", "phases", "enrollment",
            "sponsor", "sponsor_class", "start", "start_year", "primary_completion", "completion", "last_update",
            "first_posted", "status_verified", "has_results", "ocular_auto", "route_auto", "ltfu_auto"]
    sel = sel[cols].sort_values("nct").reset_index(drop=True)
    sel.to_csv(RES / "aav_records.tsv", sep="\t", index=False)

    net = [dict(query=q, records=man[q]["records"], dataTimestamp=man[q]["dataTimestamp"],
                apiVersion=man[q]["apiVersion"], accessed=man[q]["accessed"]) for q in man]
    net.append(dict(query="union", records=len(df), dataTimestamp="", apiVersion="", accessed=""))
    net.append(dict(query="aav_selected", records=len(sel), dataTimestamp="", apiVersion="", accessed=""))
    net.append(dict(query="vasculitis_dropped", records=int((df.aav_evidence & df.vasculitis_only).sum()),
                    dataTimestamp="", apiVersion="", accessed=""))
    pd.DataFrame(net).to_csv(RES / "search_net.tsv", sep="\t", index=False)
    print(f"union {len(df)}; AAV selected {len(sel)}; vasculitis dropped {int((df.aav_evidence & df.vasculitis_only).sum())}")
    print(sel.status.value_counts().to_string())
    closed = sel[sel.status.isin(["COMPLETED", "TERMINATED"])]
    print("closed", len(closed), "ocular", int(closed.ocular_auto.sum()))
    print(closed.groupby(["ocular_auto", "status"]).size().to_string())


if __name__ == "__main__":
    main()
