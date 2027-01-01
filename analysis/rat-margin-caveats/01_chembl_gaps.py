#!/usr/bin/env python3
"""Human versus animal potency of osilodrostat, vibegron, and comparators at their targets, from ChEMBL 37.

Reads the ChEMBL 37 SQLite database (read-only) and writes
  results/chembl_target_rows.tsv   every activity of the drugs (and their salts) on CYP11B1, CYP11B2, ADRB3, or GNRHR
  results/fold_gaps.tsv            same-document, same-assay-format pairs: animal value / human value

A gap is computed only from a human and an animal measurement of the same target in the same publication, with the same
activity type, assay type, BioAssay Ontology format, cell system, and serum condition, so that differences between
laboratories or assay formats cannot create it. The pairs are listed in PAIRS below. For vibegron and osilodrostat they
are every such pair in ChEMBL 37 (mixed pairs, such as a human value without serum against an animal value in serum, or
human NCI-H295R cells against recombinant rat enzyme, are not used). For the comparators (dexfadrostat, fadrozole, and
elagolix) they are examples from the publications cited on the page; ChEMBL holds further comparator pairs.
"""
import sqlite3

import numpy as np
import pandas as pd

from common import CHEMBL, RES

DRUGS = ["OSILODROSTAT", "VIBEGRON", "DEXFADROSTAT", "FADROZOLE", "ELAGOLIX"]
TARGETS = r"Cytochrome P450 11B1|Cytochrome P450 11B2|Beta-3 adrenergic receptor|Gonadotropin-releasing hormone receptor"

if not CHEMBL.exists():
    raise FileNotFoundError(f"{CHEMBL} missing; run fetch_data.sh")
con = sqlite3.connect(f"file:{CHEMBL}?mode=ro", uri=True)
md = pd.read_sql("SELECT molregno, chembl_id, pref_name FROM molecule_dictionary WHERE pref_name IN (%s)"
                 % ",".join("?" * len(DRUGS)), con, params=DRUGS)
assert set(md.pref_name) == set(DRUGS), md
hier = pd.read_sql("SELECT molregno, parent_molregno FROM molecule_hierarchy WHERE parent_molregno IN (%s)"
                   % ",".join(map(str, md.molregno)), con)
parent_name = dict(zip(md.molregno, md.pref_name))
drug_of = {int(m): parent_name[int(p)] for m, p in zip(hier.molregno, hier.parent_molregno)}
drug_of.update({int(m): n for m, n in parent_name.items()})
regs = sorted(drug_of)
q = f"""
SELECT a.activity_id, a.molregno, a.standard_type, a.standard_relation, a.standard_value, a.standard_units,
       a.pchembl_value, a.data_validity_comment, a.doc_id, ass.chembl_id AS assay_chembl_id, ass.description AS assay_desc,
       ass.assay_type, ass.bao_format, td.pref_name AS target_name, td.organism AS target_organism, d.pubmed_id
FROM activities a JOIN assays ass ON a.assay_id = ass.assay_id
JOIN target_dictionary td ON ass.tid = td.tid
JOIN docs d ON a.doc_id = d.doc_id
WHERE a.molregno IN ({",".join(map(str, regs))})
"""
acts = pd.read_sql(q, con)
acts.insert(0, "drug", acts.molregno.map(drug_of).str.lower())
acts = acts[acts.target_name.str.contains(TARGETS, na=False)].copy()
acts["pubmed_id"] = acts.pubmed_id.astype("Int64")
acts = acts.sort_values(["drug", "doc_id", "target_name", "target_organism", "activity_id"]).reset_index(drop=True)
acts.to_csv(RES / "chembl_target_rows.tsv", sep="\t", index=False)


def one(drug, doc, organism, target, stype, contains=None, exclude=None):
    x = acts[(acts.drug == drug) & (acts.doc_id == doc) & (acts.target_organism == organism)
             & acts.target_name.str.contains(target) & (acts.standard_type == stype)
             & (acts.standard_relation == "=") & acts.pchembl_value.notna()]
    if contains:
        x = x[x.assay_desc.str.contains(contains, case=False)]
    if exclude:
        x = x[~x.assay_desc.str.contains(exclude, case=False)]
    if len(x) != 1:
        raise ValueError(f"expected one row for {drug} {doc} {organism} {target} {stype}, found {len(x)}:\n"
                         + x[["assay_desc", "standard_value"]].to_string())
    return x.iloc[0]


rows = []
# label, drug, ChEMBL document, target pattern, animal organism, activity type, assay filters
PAIRS = [
    ("osilodrostat CYP11B1 rat", "osilodrostat", 76310, "11B1", "Rattus norvegicus", "IC50", None, None),
    ("osilodrostat CYP11B2 rat", "osilodrostat", 76310, "11B2", "Rattus norvegicus", "IC50", "recombinant", None),
    ("osilodrostat CYP11B2 mouse", "osilodrostat", 93685, "11B2", "Mus musculus", "IC50", None, None),
    ("vibegron ADRB3 rat", "vibegron", 98313, "Beta-3", "Rattus norvegicus", "EC50", None, "serum"),
    ("vibegron ADRB3 rat (40% serum)", "vibegron", 98313, "Beta-3", "Rattus norvegicus", "EC50", "serum", None),
    ("vibegron ADRB3 dog", "vibegron", 98313, "Beta-3", "Canis lupus familiaris", "EC50", None, "serum"),
    ("vibegron ADRB3 rhesus", "vibegron", 98313, "Beta-3", "Macaca mulatta", "EC50", None, "serum"),
    ("vibegron ADRB3 rhesus (40% serum)", "vibegron", 98313, "Beta-3", "Macaca mulatta", "EC50", "serum", None),
    ("dexfadrostat CYP11B1 rat", "dexfadrostat", 76310, "11B1", "Rattus norvegicus", "IC50", None, None),
    ("dexfadrostat CYP11B2 rat", "dexfadrostat", 76310, "11B2", "Rattus norvegicus", "IC50", "recombinant", None),
    ("fadrozole CYP11B2 mouse", "fadrozole", 93685, "11B2", "Mus musculus", "IC50", None, None),
    ("elagolix GNRHR rat", "elagolix", 45332, "Gonadotropin", "Rattus norvegicus", "Ki", None, None),
]
for label, drug, doc, tgt, org, stype, inc, exc in PAIRS:
    h = one(drug, doc, "Homo sapiens", tgt, stype, inc, exc)
    a = one(drug, doc, org, tgt, stype, inc, exc)
    if (h.assay_type, h.bao_format, h.standard_units) != (a.assay_type, a.bao_format, a.standard_units):
        raise ValueError(f"assay format differs for {label}")
    rows.append(dict(label=label, drug=drug, target=tgt, species=org, doc_id=doc, pubmed_id=int(h.pubmed_id),
                     activity_type=stype, human_nM=float(h.standard_value), animal_nM=float(a.standard_value),
                     human_p=float(h.pchembl_value), animal_p=float(a.pchembl_value),
                     fold=round(float(a.standard_value) / float(h.standard_value), 2),
                     fold_from_p=round(10 ** (float(h.pchembl_value) - float(a.pchembl_value)), 1),
                     assay_type=h.assay_type, bao_format=h.bao_format))
g = pd.DataFrame(rows)
g.to_csv(RES / "fold_gaps.tsv", sep="\t", index=False)
with pd.option_context("display.width", 200):
    print(g[["label", "human_nM", "animal_nM", "fold", "fold_from_p", "pubmed_id"]].to_string(index=False))
