#!/usr/bin/env python3
"""Parse the cached ClinicalTrials.gov records into one row per trial and assign drug classes.

    python3 -I analysis/amyloid-trial-terminations/02_build_frame.py

Writes results/census.tsv (every drug trial found by the five condition queries, one row per trial) and
results/frame.tsv (Phase 2/3 trials that ended COMPLETED or TERMINATED, with class, programme and filter columns).
"""
import gzip
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (ALIAS, AMYLOIDOSIS, CLASS_ORDER, CLASS_RX, DISEASE_RX, DISEASES, EXT, PROGRAMME_OVERRIDE, RAW,  # noqa
                    RES, SECRETASE_EXTRA, SOC, SYMPT, TRACER)

DRUG_TYPES = {"DRUG", "BIOLOGICAL", "GENETIC"}
PHASE_RANK = {"EARLY_PHASE1": 0, "PHASE1": 1, "PHASE2": 2, "PHASE3": 3, "PHASE4": 4}


def parse(study, disease):
    ps = study["protocolSection"]
    idm, stm = ps["identificationModule"], ps["statusModule"]
    des = ps.get("designModule", {})
    ivs = ps.get("armsInterventionsModule", {}).get("interventions", [])
    phases = des.get("phases", [])
    lead = ps.get("sponsorCollaboratorsModule", {}).get("leadSponsor", {})
    return dict(
        nct_id=idm["nctId"], disease=disease,
        own_ids="|".join(x for x in [idm["nctId"], idm.get("orgStudyIdInfo", {}).get("id", ""), idm.get("acronym", "")]
                         + [i.get("id", "") for i in idm.get("secondaryIdInfos", [])] if x),
        brief_title=idm.get("briefTitle", ""), official_title=idm.get("officialTitle", ""),
        overall_status=stm.get("overallStatus", ""), why_stopped=stm.get("whyStopped", ""),
        phases="|".join(phases),
        highest_phase=max(phases, key=lambda p: PHASE_RANK.get(p, -1)) if phases else "",
        start_date=stm.get("startDateStruct", {}).get("date", ""),
        completion_date=stm.get("completionDateStruct", {}).get("date", ""),
        lead_sponsor=lead.get("name", ""), sponsor_class=lead.get("class", ""),
        enrollment=des.get("enrollmentInfo", {}).get("count", np.nan),
        conditions=" | ".join(ps.get("conditionsModule", {}).get("conditions", [])),
        interventions=" | ".join(i.get("name", "") for i in ivs),
        intervention_types="|".join(sorted({i.get("type", "") for i in ivs})),
        drug_trial=any(i.get("type") in DRUG_TYPES for i in ivs),
        has_results=bool(study.get("hasResults", False)),
    )


DOSE = r"\b\d+(\.\d+)?\s*(mg|mg/kg|ml|g|mcg|µg|ug|iu|%)\b"


def first_agent(s, nct):
    """Programme key of a comparator trial: its first named intervention that is not placebo or usual care, cut
    before any dose ("trametinib (0.5 mg)" -> "trametinib ("). A name that starts with a dose ("250mg rilapladib")
    keeps the text after the dose; a trial with no usable name is its own programme."""
    for part in s.split("|"):
        p = part.strip().lower()
        if not p or re.search(r"placebo|sham|vehicle|standard of care|saline|usual care", p):
            continue
        q = re.sub(DOSE + ".*", "", p).strip()
        if not q:
            q = re.sub(r"^(?:\s*(?:" + DOSE + r"(?:/day|/kg)?|bid|qd|tid|daily|of|to)\b)+\s*", "", p).strip()
            q = re.sub(DOSE + ".*", "", q).strip()
        if q:
            return q[:40]
    return f"(unnamed {nct})"


def main():
    rows, manifests = [], {}
    for dis in DISEASES:
        d = RAW / dis
        manifests[dis] = json.loads((d / "manifest.json").read_text())
        n = 0
        for f in sorted(d.glob("page_*.json.gz")):
            for s in json.load(gzip.open(f, "rt")):
                rows.append(parse(s, dis))
                n += 1
        if n != manifests[dis]["n_records"]:
            raise RuntimeError(f"{dis}: parsed {n} records, manifest says {manifests[dis]['n_records']}")
    allrec = pd.DataFrame(rows)
    print(f"records parsed: {len(allrec)}; unique trials {allrec.nct_id.nunique()}")
    census = allrec[allrec.drug_trial].copy()
    print(f"drug, biological or genetic intervention: {len(census)} rows, {census.nct_id.nunique()} unique trials")
    census["dis_order"] = census.disease.map({d: i for i, d in enumerate(DISEASES)})
    census = census.sort_values(["dis_order", "nct_id"]).drop_duplicates("nct_id", keep="first").drop(columns="dis_order")
    census = census.sort_values("nct_id").reset_index(drop=True)
    RES.mkdir(parents=True, exist_ok=True)
    census.drop(columns="own_ids").to_csv(RES / "census.tsv", sep="\t", index=False)

    d = census[census.highest_phase.isin(["PHASE2", "PHASE3"]) &
               census.overall_status.isin(["COMPLETED", "TERMINATED"])].copy()
    d["term"] = (d.overall_status == "TERMINATED").astype(int)
    print(f"Phase 2/3 completed or terminated: {len(d)} (terminated {int(d.term.sum())})")
    txt = (d.brief_title + " | " + d.official_title + " | " + d.interventions).str.lower()
    titles = (d.brief_title + " | " + d.official_title).str.lower()
    d["cls"] = "none"
    for k in CLASS_ORDER:  # later wins
        d.loc[txt.str.contains(CLASS_RX[k], regex=True), "cls"] = k
    d["P"] = (d.cls != "none").astype(int)
    d["AS"] = d.cls.isin(["AB_mAb", "AB_secretase"]).astype(int)
    tracer = (d.interventions.str.lower().str.contains(TRACER, regex=True) |
              d.brief_title.str.lower().str.contains(r"\bpet\b|tracer|imaging agent", regex=True))
    amyl = txt.str.contains(AMYLOIDOSIS, regex=True)
    d["nonther"] = amyl | (tracer & (d.P == 0))
    d["soc"] = d.interventions.apply(lambda x: bool(SOC.search(x)))
    d["sympt_ind"] = titles.str.contains(SYMPT, regex=True)
    d["ext"] = titles.str.contains(EXT, regex=True)
    d["phase"] = d.highest_phase
    d["spons"] = np.where(d.sponsor_class == "INDUSTRY", "IND", "OTH")
    d["start_year"] = pd.to_numeric(d.start_date.str[:4], errors="coerce")
    d["stop_year"] = pd.to_numeric(d.completion_date.str[:4], errors="coerce")
    d["era"] = pd.cut(d.start_year, [0, 2004, 2009, 2014, 2019, 3000],
                      labels=["<=2004", "2005-09", "2010-14", "2015-19", ">=2020"]).astype(str)
    allrx = re.compile("(" + "|".join(CLASS_RX.values()) + ")", re.I)
    prog = []
    for t, p, i, nct in zip(txt, d.P, d.interventions, d.nct_id):
        if p:
            a = allrx.search(t).group(1).lower()
            prog.append(ALIAS.get(a, a))
        else:
            prog.append(first_agent(i, nct))
    d["programme"] = prog
    for nct, pg in PROGRAMME_OVERRIDE.items():
        d.loc[d.nct_id == nct, "programme"] = pg
    d["in_frame"] = ((d.P == 1) & ~d.nonther) | ((d.P == 0) & ~d.soc & ~d.nonther)
    ctext = (d.conditions + " | " + d.brief_title + " | " + d.official_title).str.lower()
    d["on_disease"] = [bool(re.search(DISEASE_RX[k], t)) for k, t in zip(d.disease, ctext)]
    # sensitivity: corrected secretase vocabulary (moves comparator trials of the two missed spellings into the class)
    extra = (d.P == 0) & d.interventions.str.lower().str.contains(SECRETASE_EXTRA, regex=True)
    d["AS_vocab"] = (d.AS == 1) | extra
    d["P_vocab"] = (d.P == 1) | extra
    d.loc[extra, "programme"] = [ALIAS.get(m, m) for m in
                                 d.loc[extra, "interventions"].str.lower().str.extract(f"({SECRETASE_EXTRA})")[0]]
    cols = ["nct_id", "disease", "phase", "overall_status", "term", "cls", "P", "AS", "programme", "in_frame",
            "on_disease", "AS_vocab", "P_vocab",
            "nonther", "soc", "sympt_ind", "ext", "spons", "sponsor_class", "lead_sponsor", "start_year", "stop_year",
            "era", "enrollment", "has_results", "brief_title", "interventions", "why_stopped", "own_ids"]
    d[cols].sort_values("nct_id").to_csv(RES / "frame.tsv", sep="\t", index=False)
    f = d[d.in_frame]
    print(f"analysis frame: {len(f)} trials; class {int(f.P.sum())}, comparator {int((f.P == 0).sum())}; "
          f"removed: standard-of-care {int(((d.P == 0) & d.soc & ~d.nonther).sum())}, "
          f"non-therapeutic {int(d.nonther.sum())}")
    print(f.groupby("cls").term.agg(["sum", "count"]).to_string())
    print(f"off-disease trials in the frame: {int((~f.on_disease).sum())} "
          f"(class {int(((f.P == 1) & ~f.on_disease).sum())}); by group "
          f"{f[~f.on_disease].disease.value_counts().to_dict()}")
    print(f"vocabulary sensitivity moves {int((f.AS_vocab & (f.AS == 0)).sum())} comparator trials into the class")
    ts = sorted({m["dataTimestamp"] for m in manifests.values()})
    acc = sorted({m["accessed_utc"][:10] for m in manifests.values()})
    meta = {"dataTimestamp": ts, "api_version": sorted({m["api_version"] for m in manifests.values()}),
            "accessed": acc, "n_records": {k: m["n_records"] for k, m in manifests.items()}}
    (RES / "fetch_meta.json").write_text(json.dumps(meta, indent=1, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
