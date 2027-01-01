"""gnomAD v4.1 inputs for ALKAL1, reduced to the rows the page uses.

Reads the gnomAD v4.1 constraint table ($BB_PUBLIC/data/gnomad/gnomad.v4.1.constraint_metrics.tsv) and every gnomAD
v4.1 variant in ALKAL1 (dl/gnomad/ALKAL1_variants.json, from the GraphQL API) and writes
results/gnomad_alkal1_constraint.tsv (the MANE Select Ensembl transcript row) and results/gnomad_alkal1_variants.tsv
(one row per variant: identifier, protein change, consequence, LOFTEE call, and exome and genome allele counts,
allele numbers, and homozygote counts). 05_numbers.py reads these two tables.
"""
import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

RES = HERE / "results"
DL = DATA / "wild-mammal-knockouts" / "alkal1_bats" / "dl"
CONSTRAINT_COLS = ["gene", "gene_id", "transcript", "mane_select", "lof.obs", "lof.exp", "lof.oe", "lof.oe_ci.lower",
                   "lof.oe_ci.upper"]

rows = [r for r in csv.DictReader(open(PUBLIC / "data" / "gnomad" / "gnomad.v4.1.constraint_metrics.tsv"),
                                  delimiter="\t")
        if r["gene"] == "ALKAL1" and r["mane_select"] == "true" and r["transcript"].startswith("ENST")]
if len(rows) != 1:
    raise SystemExit(f"expected one MANE ENST row for ALKAL1 in gnomAD constraint, found {len(rows)}")
with open(RES / "gnomad_alkal1_constraint.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(CONSTRAINT_COLS)
    w.writerow([rows[0][c] for c in CONSTRAINT_COLS])

v = json.load(open(DL / "gnomad" / "ALKAL1_variants.json"))["data"]["gene"]["variants"]
if not v:
    raise SystemExit("gnomAD variant file lists no variants")
with open(RES / "gnomad_alkal1_variants.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["variant_id", "hgvsp", "consequence", "lof", "exome_ac", "exome_an", "exome_hom", "genome_ac",
                "genome_an", "genome_hom"])
    for x in v:
        e, g = x["exome"] or {}, x["genome"] or {}
        w.writerow([x["variant_id"], x["hgvsp"] or "", x["consequence"] or "", x["lof"] or "",
                    e.get("ac", ""), e.get("an", ""), e.get("homozygote_count", ""),
                    g.get("ac", ""), g.get("an", ""), g.get("homozygote_count", "")])
print(f"gnomAD: constraint row {rows[0]['transcript']}, {len(v)} variants")
