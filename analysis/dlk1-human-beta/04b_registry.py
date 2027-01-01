#!/usr/bin/env python3
"""Search the ClinicalTrials.gov records of the three DLK1-directed trials for glucose and islet terms.

Inputs (fetch_data.sh): ClinicalTrials.gov API v2 JSON for NCT06041516 (ADCT-701), NCT06005740 (TORL-4-500), and
NCT06636435 (CBA-1205). Every string in each record is searched, case-insensitively, for each term.

Writes results/registry_records.tsv (planned enrollment and last update of each record) and
results/registry_terms.tsv (number of matches of each term in each record, and the record fields that contain them).
"""
import json
import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

CT = DATA / "dlk1-human-beta" / "ctgov"
RES = HERE / "results"
RES.mkdir(parents=True, exist_ok=True)

TRIALS = [("NCT06041516", "ADCT-701"), ("NCT06005740", "TORL-4-500"), ("NCT06636435", "CBA-1205")]
TERMS = {
    "glucose": r"glucose",
    "insulin": r"insulin",
    "glycemic": r"glyc(a)?emi",
    "hba1c": r"hba1c|hemoglobin a1c|haemoglobin a1c|glycated h",
    "diabetes": r"diabet",
    "islet": r"islet",
    "beta cell": r"beta[ -]cell|β[ -]cell",
    "pancreas": r"pancrea",
}


def strings(obj, path=""):
    """Yield (path, text) for every string in a JSON object."""
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from strings(v, f"{path}/{k}")
    elif isinstance(obj, list):
        for v in obj:
            yield from strings(v, path)
    elif isinstance(obj, str):
        yield path, obj


rec_rows, term_rows = [], []
for nct, drug in TRIALS:
    d = json.loads((CT / f"{nct}.json").read_text())
    ps = d["protocolSection"]
    enr = ps["designModule"]["enrollmentInfo"]
    rec_rows.append(dict(nct=nct, drug=drug, enrollment=int(enr["count"]), enrollment_type=enr["type"],
                         last_update=ps["statusModule"]["lastUpdatePostDateStruct"]["date"]))
    texts = list(strings(d))
    if not texts:
        raise RuntimeError(f"{nct}: record has no text")
    for term, pat in TERMS.items():
        rx = re.compile(pat, re.I)
        hits = [(p, len(rx.findall(t))) for p, t in texts if rx.search(t)]
        fields = sorted({p.split("/")[2] if p.count("/") >= 2 else p for p, _ in hits})
        term_rows.append(dict(nct=nct, drug=drug, term=term, n_hits=int(sum(n for _, n in hits)),
                              fields=";".join(fields) if fields else ""))

pd.DataFrame(rec_rows).to_csv(RES / "registry_records.tsv", sep="\t", index=False)
T = pd.DataFrame(term_rows)
T.to_csv(RES / "registry_terms.tsv", sep="\t", index=False)
print(pd.DataFrame(rec_rows).to_string(index=False))
print(T.to_string(index=False))
