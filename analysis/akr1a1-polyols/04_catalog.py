#!/usr/bin/env python3
"""Associations reported for the rs2229540 haplotype in the GWAS Catalog (release of 2026-12-08).

Reads the curated association table (p <= 1e-5 rows) and keeps rows whose variant lies in chr1:45.0-46.5 Mb (GRCh38)
and has r^2 >= 0.8 with rs2229540 in 1000 Genomes European founders (results/ld_rs2229540.tsv from 02_locus.py).
For each row the reported allele is placed on or off the Ser52 haplotype with the signed 1000 Genomes r, and the
direction of the reported effect is converted to the direction for the Ser52 haplotype. Rows are classed by trait
name; for studies with a generic trait name ("Blood protein levels", "Serum metabolite levels") the specific protein
or metabolite is read from the P-VALUE (TEXT) field.
Writes results/catalog_haplotype_rows.tsv and results/numbers_catalog.json.
"""
import csv
import io
import json
import re
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
DL = DATA / "akr1a1-polyols" / "dl"
ZIP = DL / "gwascat_20261208" / "gwas-catalog-associations_ontology-annotated-full.zip"
LO, HI, R2MIN = 45000000, 46500000, 0.8
COLS = ["PUBMEDID", "FIRST AUTHOR", "DATE", "JOURNAL", "DISEASE/TRAIT", "INITIAL SAMPLE SIZE", "CHR_ID", "CHR_POS",
        "SNPS", "STRONGEST SNP-RISK ALLELE", "RISK ALLELE FREQUENCY", "P-VALUE", "P-VALUE (TEXT)", "OR or BETA",
        "95% CI (TEXT)", "MAPPED_GENE", "STUDY ACCESSION"]


def classify_text(trait):
    t = trait.lower()
    if "alcohol dehydrogenase [nadp" in t or "akr1a1" in t:
        return "AKR1A1 protein"
    if "protein" in t and "liver" in t:
        return "AKR1A1 protein (liver)"
    for k in ("erythritol", "ribitol", "mannitol/sorbitol", "glucarate", "arabitol", "gulonate", "glucuronate"):
        if k in t:
            return ("urine " if "urine" in t else "") + k
    return "other"


def classify(trait, ptext):
    """Class from the trait name; studies with a generic trait name ("Blood protein levels", "Serum metabolite
    levels") give the specific protein or metabolite in the P-VALUE (TEXT) field, e.g. "(AKR1A1, 4192_10_2)"."""
    c = classify_text(trait)
    if c == "other" and ptext:
        c = classify_text(trait + " " + ptext)
    return c


def main():
    ld = pd.read_csv(RES / "ld_rs2229540.tsv", sep="\t")
    ld = ld[ld.type == "SNV"]
    with zipfile.ZipFile(ZIP) as z:
        name = [n for n in z.namelist() if n.endswith(".tsv")][0]
        with z.open(name) as fh:
            rd = csv.DictReader(io.TextIOWrapper(fh, encoding="utf-8"), delimiter="\t")
            rows = []
            for r in rd:
                if r["CHR_ID"] != "1" or not r["CHR_POS"].isdigit():
                    continue
                if LO <= int(r["CHR_POS"]) <= HI:
                    rows.append({c: r[c] for c in COLS})
    d = pd.DataFrame(rows)
    d["pos"] = d["CHR_POS"].astype(int)
    d = d.merge(ld[["pos", "ref", "alt", "r", "r2"]], on="pos", how="inner")
    d = d[d.r2 >= R2MIN].copy()
    d["allele"] = d["STRONGEST SNP-RISK ALLELE"].str.split("-").str[-1]
    d["direction_text"] = d["95% CI (TEXT)"].str.extract(r"unit (increase|decrease)")[0]
    on = []
    for r in d.itertuples():
        if r.allele == r.alt:
            on.append(r.r > 0)
        elif r.allele == r.ref:
            on.append(r.r < 0)
        else:
            on.append(None)
    d["allele_on_ser_haplotype"] = on

    def ser_dir(r):
        if r.allele_on_ser_haplotype is None or pd.isna(r.direction_text):
            return "unknown"
        up = (r.direction_text == "increase") == bool(r.allele_on_ser_haplotype)
        return "higher" if up else "lower"
    d["ser_haplotype_effect"] = d.apply(ser_dir, axis=1)
    d["class"] = [classify(t, x) for t, x in zip(d["DISEASE/TRAIT"], d["P-VALUE (TEXT)"])]
    d["p"] = pd.to_numeric(d["P-VALUE"], errors="coerce")

    def mlog10(t):          # from the text, so that p = 1E-354 does not underflow
        m, e = t.upper().split("E")
        return round(-(np.log10(float(m)) + int(e)), 3)
    d["mlog10p"] = d["P-VALUE"].map(mlog10)
    d["n"] = d["INITIAL SAMPLE SIZE"].map(lambda x: float(sum(int(v.replace(",", "")) for v in re.findall(r"\d[\d,]*", x))))
    d = d.sort_values(["class", "p", "STUDY ACCESSION", "SNPS"]).reset_index(drop=True)
    keep = ["class", "DISEASE/TRAIT", "P-VALUE (TEXT)", "FIRST AUTHOR", "PUBMEDID", "DATE", "STUDY ACCESSION",
            "INITIAL SAMPLE SIZE", "n", "SNPS", "pos", "STRONGEST SNP-RISK ALLELE", "OR or BETA", "95% CI (TEXT)", "P-VALUE",
            "p", "mlog10p", "r2",
            "allele_on_ser_haplotype", "ser_haplotype_effect", "MAPPED_GENE"]
    d[keep].to_csv(RES / "catalog_haplotype_rows.tsv", sep="\t", index=False, float_format="%.6g")

    out = {"n_rows": int(len(d)), "classes": d["class"].value_counts().sort_index().to_dict()}
    focus = d[d["class"] != "other"]
    out["by_class"] = {}
    for cl, g in focus.groupby("class"):
        out["by_class"][cl] = {
            "n_rows": int(len(g)), "n_lower": int((g.ser_haplotype_effect == "lower").sum()),
            "n_higher": int((g.ser_haplotype_effect == "higher").sum()),
            "n_unknown": int((g.ser_haplotype_effect == "unknown").sum()),
            "min_p": float(g.p.min()), "min_r2": round(float(g.r2.min()), 3)}
    # rows quoted on the page, keyed by accession (or by accession and class for a study with several traits)
    pick = {"GCST90245187": "interval_erythritol", "GCST90245402": "interval_ribitol",
            "GCST90102953": "twinsuk_erythritol", "GCST90103168": "twinsuk_ribitol",
            "GCST90140669": "metsim_erythritol", "GCST90139610": "metsim_ribitol",
            "GCST90139615": "metsim_mannitol_sorbitol", "GCST90265176": "gckd_urine_glucarate",
            "GCST90248582": "fenland_akr1a1_protein", "GCST90240221": "interval_akr1a1_protein",
            "GCST011427": "liver_akr1a1_protein", "GCST90425976": "csf_akr1a1_protein",
            "GCST90162010": "qatar_akr1a1_protein", "GCST006585": "ages_akr1a1_protein",
            ("GCST012020", "erythritol"): "hchs_sol_erythritol", ("GCST012020", "ribitol"): "hchs_sol_ribitol"}
    out["rows"] = {}
    for acc, key in pick.items():
        if isinstance(acc, tuple):
            acc, cl = acc
            g = d[(d["STUDY ACCESSION"] == acc) & (d["class"] == cl)]
        else:
            g = d[d["STUDY ACCESSION"] == acc]
        if len(g) != 1:
            raise RuntimeError(f"expected one haplotype row for {acc}, found {len(g)}")
        r = g.iloc[0]
        out["rows"][key] = {"acc": acc, "snp": r.SNPS, "p_text": r["P-VALUE"], "p": float(r.p), "mlog10p": float(r.mlog10p), "n": int(r.n),
                            "r2": round(float(r.r2), 3), "ser_effect": r.ser_haplotype_effect,
                            "author": r["FIRST AUTHOR"], "pmid": r.PUBMEDID}
    prot = d[d["class"].str.startswith("AKR1A1 protein")]
    out["protein_n_studies"] = int(prot["STUDY ACCESSION"].nunique())
    out["protein_n_lower"] = int((prot.ser_haplotype_effect == "lower").sum())
    out["protein_n_higher"] = int((prot.ser_haplotype_effect == "higher").sum())
    out["protein_n_unknown_allele"] = int((prot.ser_haplotype_effect == "unknown").sum())
    out["protein_n_plasma_lower"] = int(((prot["class"] == "AKR1A1 protein") & (prot.ser_haplotype_effect == "lower")).sum())
    # ribitol versus erythritol in the cohorts that report both (-log10 p of the reported lead)
    pairs = {"INTERVAL": ("interval_ribitol", "interval_erythritol"), "TwinsUK": ("twinsuk_ribitol", "twinsuk_erythritol"),
             "METSIM": ("metsim_ribitol", "metsim_erythritol"), "HCHS/SOL": ("hchs_sol_ribitol", "hchs_sol_erythritol")}
    out["ribitol_stronger_than_erythritol"] = {c: bool(out["rows"][a]["p"] < out["rows"][b]["p"]) for c, (a, b) in pairs.items()}
    out["cohort_rows_min_r2"] = min(out["rows"][k]["r2"] for ab in pairs.values() for k in ab)
    json.dump(out, open(RES / "numbers_catalog.json", "w"), indent=1, default=str)
    print(json.dumps(out, indent=1, default=str))


if __name__ == "__main__":
    main()
