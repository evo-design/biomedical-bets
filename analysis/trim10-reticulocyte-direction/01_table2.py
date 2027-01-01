#!/usr/bin/env python3
"""Check Table 2 of Chen et al. 2025 (Science Progress) against the AstraZeneca PheWAS Portal.

Table 2 is titled "Significant pleiotropic associations of genetically predicted TRIM10 expression identified via the
AstraZeneca PheWAS portal" and lists phenotype, collapsing model, P value, number of samples and effect size. It is
parsed from the article's JATS XML (Europe PMC, PMC12696314). Each row is matched to the portal's TRIM10 gene-level
(collapsing) results for European-ancestry participants by phenotype name (case, spaces and hyphens ignored; for
plasma proteins the portal name ends in the panel name) and model, and the P value, sample count and effect size are
compared at the precision printed in the table. The script also lists every portal row below the paper's threshold
(P < 2e-9) to check that the table is complete.
Writes results/table2_match.tsv, results/az_red_cell_rows.tsv, results/numbers_01.json.
"""
import json
import re

import pandas as pd

from common import DL, RES, STUDY_THRESHOLD, load

xml = (DL / "chen2025_PMC12696314.xml").read_text()
doi = re.search(r'<article-id pub-id-type="doi">([^<]+)</article-id>', xml).group(1)
tabs = re.findall(r"<table-wrap\b.*?</table-wrap>", xml, re.S)
t2 = [t for t in tabs if "TRIM10" in re.sub(r"<[^>]+>", " ", re.search(r"<caption>.*?</caption>", t, re.S).group(0))
      and "PheWAS" in t]
if len(t2) != 1:
    raise RuntimeError(f"expected one TRIM10 PheWAS table, found {len(t2)}")
t2 = t2[0]
caption = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", re.search(r"<caption>.*?</caption>", t2, re.S).group(0))).strip()
label = re.sub(r"<[^>]+>", "", re.search(r"<label>(.*?)</label>", t2, re.S).group(1)).strip()


def cell_text(c):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", c)).strip()


rows = []
for tr in re.findall(r"<tr>(.*?)</tr>", t2, re.S):
    cells = [cell_text(c) for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", tr, re.S)]
    if cells[0] == "Phenotype":
        continue
    ph, model, p, n, eff = cells
    m = re.match(r"([\d.]+)\s*×\s*10\s*[−-](\d+)", p)
    if not m:
        raise RuntimeError(f"cannot parse P value {p!r}")
    p_val = float(m.group(1)) * 10 ** -int(m.group(2))
    p_dec = len(m.group(1).split(".")[1]) if "." in m.group(1) else 0
    e_txt = eff.replace("−", "-")
    rows.append(dict(phenotype_table=ph, model=model, p_table=p_val, p_mantissa_decimals=p_dec,
                     n_table=int(n.replace(",", "")), effect_table=float(e_txt),
                     effect_decimals=len(e_txt.split(".")[1]) if "." in e_txt else 0))
T = pd.DataFrame(rows)

az = load("az_TRIM10_continuous.json")
A = pd.DataFrame([dict(phenotype_az=r["phenotype_name"], model=r["model"], p_az=r["pvalue"], n_az=r["samples"],
                       beta_az=r["stats"]["beta"], carriers_az=r["stats"]["yes_qv"], ancestry=r.get("ancestry"))
                  for r in az["rows"]])
A = A[A.ancestry == "European"].copy()


def norm_name(s):
    s = s.split("#")[-1] if "#" in s else s
    return re.sub(r"[\s\-]", "", s).lower()


def same_p(p_az, p_tab, dec):
    """Same P value at the precision printed in the table (mantissa rounded to dec decimals, same exponent)."""
    e_az, e_tab = int(f"{p_az:e}".split("e")[1]), int(f"{p_tab:e}".split("e")[1])
    return e_az == e_tab and round(p_az / 10 ** e_az, dec) == round(p_tab / 10 ** e_tab, dec)


A["key"] = A.phenotype_az.map(norm_name)
T["key"] = T.phenotype_table.map(norm_name)
out = []
for r in T.itertuples():
    c = A[(A.key == r.key) & (A.model == r.model)].copy()
    c["p_ok"] = [same_p(p, r.p_table, r.p_mantissa_decimals) for p in c.p_az]
    if len(c) > 1:   # a panel name (plasma proteins) matches many phenotypes: disambiguate by P value and sample count
        c = c[c.p_ok & (c.n_az == r.n_table)]
    if len(c) != 1:
        raise RuntimeError(f"row {r.phenotype_table} / {r.model}: {len(c)} portal matches")
    c = c.iloc[0]
    p_ok = bool(c.p_ok)
    out.append(dict(phenotype_table=r.phenotype_table, model=r.model, p_table=r.p_table, n_table=r.n_table,
                    effect_table=r.effect_table, phenotype_az=c.phenotype_az, p_az=c.p_az, n_az=int(c.n_az),
                    beta_az=c.beta_az, carriers_az=int(c.carriers_az), p_match=bool(p_ok),
                    n_match=int(c.n_az) == r.n_table,
                    effect_match=round(c.beta_az, r.effect_decimals) == r.effect_table))
M = pd.DataFrame(out)
M.to_csv(RES / "table2_match.tsv", sep="\t", index=False, float_format="%.6g")
below = A[A.p_az < STUDY_THRESHOLD]
in_table = set(zip(M.phenotype_az, M.model))
missing = below[[(a, b) not in in_table for a, b in zip(below.phenotype_az, below.model)]]

# red-cell rows of the portal for the truncating-variant (ptv) and broad damaging (flexdmg) models
RED = {"30260": "mrv", "30250": "retic_count", "30240": "retic_pct", "30280": "irf", "30290": "hlsr_pct",
       "30300": "hlsr_count", "30040": "mcv", "30050": "mch", "30010": "rbc"}
red = A[A.phenotype_az.str.split("#").str[0].isin(RED) & A.model.isin(["ptv", "flexdmg"])].copy()
red["trait"] = red.phenotype_az.str.split("#").str[0].map(RED)
red = red.sort_values(["trait", "model"])
red.drop(columns=["key", "ancestry"]).to_csv(RES / "az_red_cell_rows.tsv", sep="\t", index=False, float_format="%.6g")

num = {"chen_doi": doi, "table2_label": label, "table2_n_rows": int(len(M)),
       "table2_n_matched_all_fields": int((M.p_match & M.n_match & M.effect_match).sum()),
       "table2_n_models": int(M.model.nunique()), "table2_n_phenotypes": int(M.phenotype_az.nunique()),
       "az_n_rows_below_threshold": int(len(below)), "az_n_rows_below_threshold_missing_from_table": int(len(missing)),
       "table2_n_protein_rows": int(M.phenotype_az.str.contains("Cardiometabolic").sum()),
       "table2_n_reticulocyte_rows": int(M.phenotype_az.str.contains("eticulocyte").sum())}
prot = M[M.phenotype_az.str.contains("Cardiometabolic")].phenotype_az.unique()
num["table2_protein"] = ";".join(sorted(p.split("#")[2] for p in prot))
for x in red.itertuples():
    k = f"az_{x.model}_{x.trait}"
    num[k + "_beta"], num[k + "_p"], num[k + "_carriers"], num[k + "_n"] = x.beta_az, x.p_az, int(x.carriers_az), int(x.n_az)
(RES / "numbers_01.json").write_text(json.dumps(num, indent=1, sort_keys=True))
pd.set_option("display.width", 250)
print(caption)
print(M[["phenotype_table", "model", "p_table", "p_az", "n_table", "n_az", "effect_table", "beta_az", "carriers_az",
         "p_match", "n_match", "effect_match"]].to_string())
print({k: v for k, v in num.items() if k.startswith("table2") or k.startswith("az_n")})
