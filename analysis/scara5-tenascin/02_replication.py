"""Replication on other platforms and in cerebrospinal fluid, and cataloged rows for files without a tabix index.

Writes results/replication.tsv (Qatar SomaScan TNC, mass-spectrometry TNC, Knight ADRC SomaScan SCARA5, and four
cerebrospinal fluid proteins at the five variants of common.V, oriented to the allele in common.V) and
results/catalog_rows.tsv (Fenland and AGES-Reykjavik tenascin associations as cataloged, signed to the named allele), and
results/study_n.tsv (initial sample size of each study)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, REGIONS, V, at, load, read_json, write_tsv

rec = read_json(DL / "gwascat" / "study_records.json")


def n_of(acc):
    return int(rec[acc]["initial_sample_size"].split(" ")[0].replace(",", ""))


rows = []
for r in REGIONS[REGIONS.cohort != "UKB-PPP"].itertuples():
    d = load(r.acc, r.chrom)
    for rs, (ch, pos, al) in V.items():
        e = at(d, pos, al)
        base = dict(cohort=r.cohort, protein=r.protein, role=r.role, acc=r.acc, n=n_of(r.acc), variant=rs, allele=al)
        if e is None:
            rows.append(dict(base, status="absent"))
            continue
        e.pop("n")
        rows.append(dict(base, status="ok", **e))
rep = pd.DataFrame(rows)
write_tsv(rep, "replication.tsv")
pd.set_option("display.width", 200)
print(rep[["cohort", "protein", "variant", "allele", "beta", "se", "z", "p", "eaf", "n", "status"]].round(4).to_string(
    index=False))

# Cataloged associations: Fenland (Pietzner et al. 2021, GCST90249798) and AGES-Reykjavik (GCST90088611).
cat = []
for rs in ["rs2685412", "rs2685417"]:
    for a in read_json(DL / "gwascat" / f"assoc_{rs}.json"):
        if a["accession_id"] not in ("GCST90249798", "GCST90088611"):
            continue
        ea = a["snp_allele"][0]["effect_allele"]
        b = float(str(a["beta"]).split(" ")[0])
        if "decrease" in str(a["beta"]):
            b = -b
        cat.append(dict(acc=a["accession_id"], trait="; ".join(a["reported_trait"]), variant=rs, allele=ea, beta=b,
                        p=a["p_value"], n=n_of(a["accession_id"]), first_author=a["first_author"]))
cat = pd.DataFrame(cat).sort_values(["acc", "variant"]).reset_index(drop=True)
if len(cat) != 3:
    raise SystemExit(f"expected three cataloged tenascin rows, got {len(cat)}")
write_tsv(cat, "catalog_rows.tsv")
print(cat.to_string(index=False))

# Initial sample size of every study used (from the GWAS Catalog study records), so 04_numbers.py reads results/ only.
sn = pd.DataFrame([dict(acc=a, n=n_of(a)) for a in sorted(rec)])
write_tsv(sn, "study_n.tsv")
