"""Classify every (assigned species, zoo source name) pair in the public Compton 2025 record file.

Each record carries the zoo's own source name and the species it was filed under. Source names are normalized (upper
case, punctuation removed, sex and age words dropped) and each pair is labeled clear (the name is the established
common name of a different species), debatable, or same species (common_name.CLEAR and common_name.DEBATABLE; every
listed pair must exist). Also compares the public file with the species table and checks the table-label conflicts.

Writes results/pairs.tsv, results/species_misfiled.tsv, results/public_vs_table.tsv, results/label_conflicts.tsv,
results/species_table.tsv (the species table's names, record counts, prevalences, mass, and gestation), and
results/input_sha256.tsv.
"""
import hashlib
import re

import numpy as np
import pandas as pd

from common import CLEAR, COMPTON, DEBATABLE, LABEL_CONFLICTS, MODIFIERS, RECORDS, RES, TABLE

RES.mkdir(parents=True, exist_ok=True)

sha = [(p.name, hashlib.sha256(p.read_bytes()).hexdigest()) for p in sorted(COMPTON.glob("*")) if p.is_file()]
pd.DataFrame(sha, columns=["file", "sha256"]).to_csv(RES / "input_sha256.tsv", sep="\t", index=False)

r = pd.read_csv(RECORDS, low_memory=False)
if r.empty:
    raise SystemExit(f"no records in {RECORDS}")
print("public records", len(r), "species", r.Species.nunique())


def norm(s):
    s = str(s).upper().replace("-", " ").replace("'", "")
    s = re.sub(MODIFIERS, " ", s)
    s = re.sub(r"[^A-Z ]", " ", s)
    return re.sub(r"\s+", " ", s).strip()


r["src_norm"] = r.source_name.map(norm)
r["neo"] = (r.Masspresent == 1).astype(int)
r["mal"] = (r.Malignant == 1).astype(int)
g = (r.groupby(["Species", "src_norm"])
      .agg(n=("ID", "size"), neo=("neo", "sum"), mal=("mal", "sum"), common=("common_name", "first"))
      .reset_index())
for dct in (CLEAR, DEBATABLE):
    for sp, names in dct.items():
        for nm in names:
            if not ((g.Species == sp) & (g.src_norm == nm)).any():
                raise SystemExit(f"listed pair not found in the record file: {sp} / {nm}")


def cat(row):
    if row.src_norm in CLEAR.get(row.Species, []):
        return "clear"
    if row.src_norm in DEBATABLE.get(row.Species, []):
        return "debatable"
    return "same"


g["cat"] = g.apply(cat, axis=1)
g["sp_n"] = g.groupby("Species").n.transform("sum")
g = g.sort_values(["Species", "n"], ascending=[True, False])
g.to_csv(RES / "pairs.tsv", sep="\t", index=False)
print(g.groupby("cat").n.sum().to_dict(), "pairs", len(g))

t = pd.read_csv(TABLE)
sp = g.groupby("Species").apply(lambda x: pd.Series(dict(
    n=x.n.sum(), n_clear=x[x.cat == "clear"].n.sum(), n_debatable=x[x.cat == "debatable"].n.sum(),
    neo=x.neo.sum(), neo_clear=x[x.cat == "clear"].neo.sum(), mal=x.mal.sum(), mal_clear=x[x.cat == "clear"].mal.sum(),
    clear_names=";".join(x[x.cat == "clear"].src_norm), debatable_names=";".join(x[x.cat == "debatable"].src_norm))),
    include_groups=False)
sp["frac_clear"] = sp.n_clear / sp.n
sp = sp[(sp.n_clear + sp.n_debatable) > 0].sort_values(["frac_clear", "n"], ascending=[False, False])
if not t.Species.is_unique:
    raise SystemExit("species table lists a species more than once")
tt = t.set_index("Species")
TABLE_COLS = ["common_name", "RecordsWithDenominators", "NeoplasiaPrevalence", "MalignancyPrevalence", "adult_weight(g)",
              "Gestation(months)"]
t[["Species"] + TABLE_COLS].to_csv(RES / "species_table.tsv", sep="\t", index=False)   # read by 04_numbers.py
for c in TABLE_COLS:
    sp["table_" + c] = [tt[c].get(s, np.nan) for s in sp.index]
sp.to_csv(RES / "species_misfiled.tsv", sep="\t")
print(sp[["n", "n_clear", "n_debatable", "neo", "neo_clear", "frac_clear", "table_common_name"]].to_string())

# public file against the species table
pub = r.groupby("Species").agg(n_pub=("ID", "size"), neo_pub=("neo", "sum"))
pub["neo_rate_pub"] = pub.neo_pub / pub.n_pub
both = pub.join(tt[["RecordsWithDenominators", "NeoplasiaPrevalence"]], how="outer")
both["where"] = np.where(both.n_pub.isna(), "table_only", np.where(both.RecordsWithDenominators.isna(), "public_only", "both"))
both.to_csv(RES / "public_vs_table.tsv", sep="\t")
b = both[both["where"] == "both"]
print("table records", int(t.RecordsWithDenominators.sum()), "species", len(t), both["where"].value_counts().to_dict(),
      "r(neoplasia rate)", round(np.corrcoef(b.neo_rate_pub, b.NeoplasiaPrevalence)[0, 1], 3))

# species-table rows that carry another species' common name
rows = []
for s, label in LABEL_CONFLICTS.items():
    if s not in tt.index:
        raise SystemExit(f"label-conflict species not in the table: {s}")
    got = str(tt.loc[s, "common_name"]).replace("'", "")
    if got.lower() != label.lower():
        raise SystemExit(f"table label for {s} is {got!r}, expected {label!r}")
    rows.append(dict(Species=s, table_common_name=tt.loc[s, "common_name"],
                     records=int(tt.loc[s, "RecordsWithDenominators"])))
pd.DataFrame(rows).to_csv(RES / "label_conflicts.tsv", sep="\t", index=False)
print(pd.DataFrame(rows).to_string())
