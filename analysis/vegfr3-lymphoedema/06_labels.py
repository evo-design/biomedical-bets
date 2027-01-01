#!/usr/bin/env python3
"""Check US prescribing information for lymphatic adverse reactions and for stated VEGFR3 inhibition.

    python3 -I analysis/vegfr3-lymphoedema/06_labels.py

Reads the openFDA label records saved by 03_fetch_labels.py. For each drug, the new-drug-application label with the
latest effective date is used (for cabozantinib and everolimus, both brand labels are read and a term counts if
either label has it). Writes analysis/vegfr3-lymphoedema/results/labels.tsv with, per drug:
  vegfr3_stated     the mechanism or clinical pharmacology section names VEGFR3 (or VEGFR1-3, FLT4)
  lymph_terms       lymphoedema, chylothorax, chylous, chyle, chyluria, lymphorrhoea or lymphangiectasia found in the
                    boxed warning, warnings and precautions, or adverse reactions sections (text and tables)
  snippets          the sentences that matched
"""
import json
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "vegfr3-lymphoedema" / "labels"
OUT = Path(__file__).resolve().parent / "results"
DRUGS = [  # (drug, group, label files)
    ("sunitinib", "V", ["SUTENT"]), ("sorafenib", "V", ["NEXAVAR"]), ("pazopanib", "V", ["VOTRIENT"]),
    ("axitinib", "V", ["INLYTA"]), ("lenvatinib", "V", ["LENVIMA"]), ("regorafenib", "V", ["STIVARGA"]),
    ("nintedanib", "V", ["OFEV"]), ("fruquintinib", "V", ["FRUZAQLA"]), ("tivozanib", "V", ["FOTIVDA"]),
    ("vandetanib", "V", ["CAPRELSA"]), ("cabozantinib", "V", ["CABOMETYX", "COMETRIQ"]),
    ("selpercatinib", "P", ["RETEVMO"]), ("pralsetinib", "P", ["GAVRETO"]), ("dasatinib", "P", ["SPRYCEL"]),
    ("sirolimus", "P", ["NDA021083"]), ("everolimus", "P", ["AFINITOR", "ZORTRESS"]),
]
SAFETY = ["boxed_warning", "warnings_and_cautions", "warnings", "precautions", "adverse_reactions",
          "adverse_reactions_table"]
MECH = ["mechanism_of_action", "clinical_pharmacology", "pharmacodynamics"]
RE_LYM = re.compile(r"lymph(o)?edema|lymphoedema|chylothorax|chylous|chyle\b|chyluria|lymphorrh|lymphangiectas", re.I)
RE_V3 = re.compile(r"VEGFR\)?[- ]{0,2}3\b|FLT[- ]?4|VEGFR\)?[- ]{0,2}1 ?(?:to|through|-|–) ?3|"
                   r"VEGFR\)?[- ]{0,2}1, ?(?:VEGFR)?[- ]{0,2}2,? and (?:VEGFR)?[- ]{0,2}3|VEGF receptors? 1, 2,? and 3", re.I)


def text(rec, fields):
    out = []
    for f in fields:
        v = rec.get(f)
        if v:
            t = " ".join(v) if isinstance(v, list) else str(v)
            out.append(re.sub(r"</?[A-Za-z][^<>]{0,300}>", " ", t))  # HTML tags in tables only
    return " ".join(out)


def sentences(t, rg):
    return sorted({m.group(0).strip() for m in re.finditer(r"[^.]{0,160}(?:" + rg.pattern + r")[^.]{0,160}", t, re.I)})


def main():
    OUT.mkdir(exist_ok=True)
    rows = []
    for drug, grp, files in DRUGS:
        recs = []
        for b in files:
            d = json.loads((D / f"{b}.json").read_text())
            nda = [r for r in d["results"]
                   if any(a.startswith("NDA") for a in r.get("openfda", {}).get("application_number", []))]
            if not nda:
                raise RuntimeError(f"{b}: no NDA label among {len(d['results'])} records")
            recs.append(max(nda, key=lambda r: (r["effective_time"], r["set_id"])))
        safety = " ".join(text(r, SAFETY) for r in recs)
        mech = " ".join(text(r, MECH) for r in recs)
        lym = sentences(safety, RE_LYM)
        terms = sorted({m.group(0).lower() for m in RE_LYM.finditer(safety)})
        v3 = sentences(mech, RE_V3)
        rows.append(dict(drug=drug, group=grp, labels="|".join(files),
                         set_ids="|".join(r["set_id"] for r in recs),
                         effective_time="|".join(r["effective_time"] for r in recs),
                         vegfr3_stated=bool(v3), lymph_listed=bool(terms), lymph_terms="|".join(terms),
                         vegfr3_snippet=" || ".join(v3)[:600], lymph_snippets=" || ".join(lym)[:1500]))
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "labels.tsv", sep="\t", index=False)
    with pd.option_context("display.width", 250, "display.max_colwidth", 120):
        print(df[["drug", "group", "effective_time", "vegfr3_stated", "lymph_listed", "lymph_terms"]].to_string())
    print("done")


if __name__ == "__main__":
    main()
