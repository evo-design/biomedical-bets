"""The frozen-rules check shared by the steps that run the screen on validation records or in the simulation."""
import hashlib
import json

import rules
from common import A


def check():
    """Return frozen_rules.json, or stop if it is missing or the rule code or parameters differ from it."""
    fz = A / "frozen_rules.json"
    if not fz.exists():
        raise SystemExit("frozen_rules.json is missing: freeze the rules (04_freeze.py) first")
    fr = json.load(open(fz))
    for name in ("rules.py", "common.py"):
        h = hashlib.sha256((A / name).read_bytes()).hexdigest()
        if h != fr["sha256"][name]:
            raise SystemExit(f"{name} changed after the rules were frozen")
    if fr["params"] != rules.PARAMS or fr["version"] != rules.RULES_VERSION:
        raise SystemExit("rule parameters or version differ from frozen_rules.json")
    return fr
