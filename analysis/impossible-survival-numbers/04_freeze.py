#!/usr/bin/env python3
"""Step 4: freeze the rules before the validation split is screened.

Writes frozen_rules.json (next to the code, outside results/): the rules version, every rule parameter, the SHA-256 of rules.py and common.py,
the time of freezing, and the development-split counts obtained with exactly these rules. It never overwrites an
existing file. 03_screen.py "all" refuses to run unless the current code matches this file.
"""
import hashlib
import json
import time

import rules
from common import A, RES


def main():
    out = A / "frozen_rules.json"
    if out.exists():
        raise SystemExit(f"{out} exists; the rules are already frozen")
    if rules.RULES_VERSION.endswith("-dev"):
        raise SystemExit("set a release RULES_VERSION in rules.py before freezing")
    dev = json.load(open(RES / "development" / "summary.json"))
    if dev["rules_version"] != rules.RULES_VERSION:
        raise SystemExit("rerun 03_screen.py development with the release version before freezing")
    sha = {name: hashlib.sha256((A / name).read_bytes()).hexdigest() for name in ("rules.py", "common.py")}
    if dev.get("sha256") != sha:
        raise SystemExit("rules.py or common.py changed after the development run; rerun 03_screen.py development")
    counts = (RES / "development" / "flag_counts.tsv").read_text()
    fz = dict(version=rules.RULES_VERSION, frozen_at=time.strftime("%Y-%m-%dT%H:%M:%S%z"), params=rules.PARAMS,
              tiers=rules.TIER, sha256=sha, development_summary=dev, development_flag_counts_tsv=counts)
    out.write_text(json.dumps(fz, indent=1))
    print(f"frozen {rules.RULES_VERSION} at {fz['frozen_at']}; sha256 {fz['sha256']}")


if __name__ == "__main__":
    main()
