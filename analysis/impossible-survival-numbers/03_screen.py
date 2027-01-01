#!/usr/bin/env python3
"""Step 3: run the screen (rules.py) on the frames.

    python 03_screen.py development   # development split only, with the current rule parameters
    python 03_screen.py all           # every record of both frames; requires the frozen rules (04_freeze.py)

The "all" mode stops unless frozen_rules.json exists and matches the current rule parameters and the
current contents of rules.py and common.py, so the validation split is screened only with frozen rules.

Outputs: results/<mode>/flags.tsv (one row per flag: record, outcome measure, cells, rule, tier, reason, detail),
records.tsv (one row per frame record with its rules), flag_counts.tsv (records flagged by frame, split and rule),
summary.json.
"""
import csv
import hashlib
import json
import sys

import frozen
import rules
from common import A, RES, iter_frame

FLAG_COLS = ["nct", "frame", "split", "rule", "tier", "reason", "measure", "measure_title", "cells", "detail"]


def main(mode):
    if mode not in ("development", "all"):
        raise SystemExit("usage: 03_screen.py development|all")
    fr = frozen.check() if mode == "all" else None
    split_of, frame_of = {}, {}
    with open(RES / "frames.tsv") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            split_of[row["nct"]] = row["split"]
            frame_of[row["nct"]] = row["frame"]
    out = RES / mode
    out.mkdir(parents=True, exist_ok=True)
    flags, recs = [], []
    for frame in ("primary", "secondary"):
        for st in iter_frame(frame):
            nct = st["protocolSection"]["identificationModule"]["nctId"]
            sp = split_of[nct]
            if mode == "development" and sp != "development":
                continue
            fl, info = rules.screen_record(st)
            for x in fl:
                flags.append(dict(x, frame=frame, split=sp))
            fired = sorted({x["rule"] for x in fl})
            recs.append(dict(nct=nct, frame=frame, split=sp, **info, rules=",".join(fired),
                             impossible=int(any(rules.TIER[r] == "impossible" for r in fired)),
                             inconsistent=int(any(rules.TIER[r] == "inconsistent" for r in fired)),
                             secondary=int(any(rules.TIER[r] == "secondary" for r in fired))))
    if not recs:
        raise SystemExit("no records screened")
    flags.sort(key=lambda x: (x["frame"], x["split"], x["nct"], x["rule"], x["measure"]))
    with open(out / "flags.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FLAG_COLS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(flags)
    rcols = list(recs[0].keys())
    with open(out / "records.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rcols, delimiter="\t")
        w.writeheader()
        w.writerows(recs)
    # records flagged by frame, split and rule
    rows = []
    groups = sorted({(r["frame"], r["split"]) for r in recs})
    for fr_, sp in groups + [(f_, "all") for f_ in ("primary", "secondary")]:
        sub = [r for r in recs if r["frame"] == fr_ and (sp == "all" or r["split"] == sp)]
        if not sub:
            continue
        base = dict(frame=fr_, split=sp, records=len(sub), screenable=sum(r["screenable"] for r in sub))
        rows.append(dict(base, rule="any_impossible", records_flagged=sum(r["impossible"] for r in sub)))
        rows.append(dict(base, rule="any_impossible_or_inconsistent",
                         records_flagged=sum(r["impossible"] or r["inconsistent"] for r in sub)))
        rows.append(dict(base, rule="any_secondary", records_flagged=sum(r["secondary"] for r in sub)))
        for rule in rules.RULES:
            rows.append(dict(base, rule=rule, records_flagged=sum(rule in r["rules"].split(",") for r in sub)))
    with open(out / "flag_counts.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["frame", "split", "records", "screenable", "rule", "records_flagged"],
                           delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    summary = dict(mode=mode, rules_version=rules.RULES_VERSION, frozen_at=(fr or {}).get("frozen_at"),
                   sha256={name: hashlib.sha256((A / name).read_bytes()).hexdigest()
                           for name in ("rules.py", "common.py")},
                   records_screened=len(recs), flags=len(flags))
    (out / "summary.json").write_text(json.dumps(summary, indent=1))
    for r in rows:
        if r["rule"].startswith("any"):
            print(f"{r['frame']:9s} {r['split']:11s} records {r['records']:6d} screenable {r['screenable']:6d} "
                  f"{r['rule']:31s} {r['records_flagged']}")
    print(json.dumps(summary))


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "")
