"""Step 1: choose the GWAS Catalog studies to read (sugar acids, alditols, cyclic polyols, sugars, and a control acid).

Reads the GWAS Catalog study table (release of December 8, 2026) and keeps studies with full summary statistics whose
trait is one of the metabolites below, from eight metabolite GWAS: CLSA (Chen 2023), GCKD plasma and urine (Schlosser
2023), Knight ADRC European ancestry (Yang 2025), Shin 2014, Rhee 2022 European ancestry, Reus 2025 and Wang 2024
spinal fluid (and Wang 2024 brain gluconate), and the Jackson Heart Study (Tahir 2022).
Output: results/studies.tsv (one row per study accession).
"""
import csv
import re
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, RES  # noqa: E402

CLASSES = [
    ("gluconate_family", r"gluconate|gluconic acid|gluconolactone|2-ketogluconic acid|2-keto-3-deoxy-gluconate"),
    ("aldonate", r"gulonate\*?|mannonate\*?|arabonate/xylonate|ribonate|ribonic acid|lyxonate|galactonate|galactonic acid|"
                 r"threonate|threonic acid|erythronate|erythronate/threonate"),
    ("alditol", r"mannitol/sorbitol|sorbitol|mannitol|arabitol/xylitol|arabitol|xylitol|ribitol|erythritol|threitol"),
    ("cyclic_polyol", r"myo-inositol|chiro-inositol|inositol|1,5-anhydroglucitol \(1,5-ag\)"),
    ("sugar", r"glucose|mannose|xylose|arabinose|ribose|fructose|fructose/glucose/galactose"),
    ("control_acid", r"glucuronate"),
]
PREFIX = r"^(cerebrospinal fluid |plasma |urine |brain |d-)?"
SUFFIX = r"( levels| metabolite level)?( in chronic kidney disease)?$"


def classify(trait):
    t = trait.lower()
    for cls, pat in CLASSES:
        m = re.match(PREFIX + "(" + pat + ")" + SUFFIX, t)
        if m:
            return cls, m.group(2).replace("*", "")
    return None, None


def cohort_of(author, trait):
    t = trait.lower()
    if author == "Chen Y":
        return "CLSA", "plasma"
    if author == "Schlosser P":
        return "GCKD", "urine" if t.startswith("urine") else "plasma"
    if author == "Yang C":
        return "Yang_EUR", "plasma"
    if author == "Shin SY":
        return "Shin2014", "blood"
    if author == "Rhee EP":
        return "Rhee_EUR", "plasma"
    if author == "Reus LM":
        return "Reus_CSF", "csf"
    if author == "Wang C":
        return ("Wang_CSF", "csf") if t.startswith("cerebrospinal") else ("Wang_brain", "brain")
    if author == "Tahir UA":
        return "Tahir_JHS", "plasma"
    return None, None


def n_of(sample):
    m = re.match(r"([\d,]+)", sample)
    return int(m.group(1).replace(",", "")) if m else 0


def main():
    rows, seen = [], set()
    src = DL / "gwascat_20261208" / "gwas-catalog-download-studies-v1.0.3.1.tsv"
    with open(src, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            acc, trait, author = r["STUDY ACCESSION"], r["DISEASE/TRAIT"], r["FIRST AUTHOR"]
            if r["FULL SUMMARY STATISTICS"] != "yes" or acc in seen:
                continue
            cls, met = classify(trait)
            if cls is None:
                continue
            cohort, fluid = cohort_of(author, trait)
            if cohort is None:
                continue
            sample = r["INITIAL SAMPLE SIZE"]
            if cohort in ("Yang_EUR", "Rhee_EUR", "CLSA") and "European" not in sample:
                continue
            if cohort == "Wang_brain" and met != "gluconate":
                continue
            seen.add(acc)
            rows.append(dict(acc=acc, cohort=cohort, fluid=fluid, cls=cls, metabolite=met, n=n_of(sample),
                             trait=trait))
    if not rows:
        raise SystemExit("no studies selected; check the GWAS Catalog study table")
    rows.sort(key=lambda d: (d["cohort"], d["fluid"], d["cls"], d["metabolite"], d["acc"]))
    RES.mkdir(parents=True, exist_ok=True)
    with open(RES / "studies.tsv", "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=list(rows[0].keys()), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(len(rows), "studies;", dict(sorted(Counter(r["cohort"] + "/" + r["fluid"] for r in rows).items())))


if __name__ == "__main__":
    main()
