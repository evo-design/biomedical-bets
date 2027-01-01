#!/usr/bin/env python3
"""Collect the values shown on the web page into numbers.json (from results/ written by 01_impc.py and 02_records.py)."""
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
RELS = ["25.12", "26.09", "26.12"]
REL = {r: json.loads((RES / f"release_{r}.json").read_text()) for r in RELS}
A = json.loads((RES / "assoc_26.12.json").read_text())
REC = json.loads((RES / "records.json").read_text())
genes = list(csv.DictReader(open(RES / "mouse_genes.tsv"), delimiter="\t"))
top = list(csv.DictReader(open(RES / "assoc_26.12_targets.tsv"), delimiter="\t"))


def rows(rel, target, mouse):
    x = [int(g["rows"]) for g in genes if g["release"] == rel and g["target"] == target and g["mouse_gene"] == mouse]
    return x[0] if x else 0


def pct(a, b):
    return round(100 * a / b, 1)


N = {}
tag = {"25.12": "2512", "26.09": "2609", "26.12": "2612"}
for r in RELS:
    t = tag[r]
    R = REL[r]
    N[f"rows_{t}"] = R["rows"]
    N[f"rows_assessable_{t}"] = R["rows_assessable"]
    N[f"rows_outside_{t}"] = R["rows_outside"]
    N[f"rows_outside_pct_{t}"] = round(100 * R["share_rows_outside"], 2)
    N[f"targets_{t}"] = R["targets"]
    N[f"targets_any_outside_{t}"] = R["targets_any_outside"]
    N[f"targets_majority_outside_{t}"] = R["targets_majority_outside"]
    N[f"pairs_only_outside_{t}"] = R["pairs_only_outside"]
    N[f"pairs_{t}"] = R["pairs"]
    N[f"pairs_only_outside_pct_{t}"] = round(100 * R["share_pairs_only_outside"], 2)
    for s, m in (("CD33", "Siglecf"), ("FCGR2B", "Fcgr3"), ("DNMT3B", "Dnmt3c")):
        k = s.lower()
        nm = R["named"][s]
        n_m = rows(r, s, m)
        N[f"{k}_rows_{t}"] = nm["rows"]
        N[f"{k}_from_{m.lower()}_{t}"] = n_m
        N[f"{k}_from_{m.lower()}_pct_{t}"] = pct(n_m, nm["rows"]) if nm["rows"] else 0.0
        N[f"{k}_diseases_{t}"] = nm["diseases"]
        N[f"{k}_diseases_only_outside_{t}"] = nm["diseases_only_outside"]
    for m in ("Cd33", "Siglech"):
        N[f"cd33_from_{m.lower()}_{t}"] = rows(r, "CD33", m)
    N[f"fcgr2b_from_fcgr2b_{t}"] = rows(r, "FCGR2B", "Fcgr2b")
    N[f"dnmt3b_from_dnmt3b_{t}"] = rows(r, "DNMT3B", "Dnmt3b")
    N[f"ceacam5_rows_{t}"] = R["named"]["CEACAM5"]["rows"]
    N[f"ceacam5_rows_outside_{t}"] = R["named"]["CEACAM5"]["rows_outside"]
sh = [N[f"cd33_from_siglecf_pct_{tag[r]}"] for r in RELS]
N["cd33_siglecf_pct_min"], N["cd33_siglecf_pct_max"] = min(sh), max(sh)
N["cd33_siglecf_pct_min_rounded"] = int(min(sh) + 0.5)          # card: "65% to 75%"
N["cd33_siglecf_pct_max_rounded"] = int(max(sh) + 0.5)
fs = [N[f"fcgr2b_from_fcgr3_pct_{tag[r]}"] for r in RELS]
N["fcgr2b_fcgr3_pct_min"], N["fcgr2b_fcgr3_pct_max"] = min(fs), max(fs)
# 26.12 associations
N["assoc_2612"] = A["associations"]
N["assoc_am_2612"] = A["with_animal_model"]
N["assoc_am_only_2612"] = A["animal_model_only"]
N["assoc_flagged_2612"] = A["animal_model_only_and_impc_only_outside"]
N["assoc_flagged_targets_2612"] = A["targets_with_flagged"]
for s in ("CD33", "FCGR2B", "DNMT3B", "CEACAM5"):
    k = s.lower()
    N[f"{k}_assoc_2612"] = A["named"][s]["associations"]
    N[f"{k}_assoc_am_2612"] = A["named"][s]["with_animal_model"]
    N[f"{k}_assoc_am_only_2612"] = A["named"][s]["animal_model_only"]
    N[f"{k}_assoc_flagged_2612"] = A["named"][s]["flagged"]
N["top_flagged_targets"] = ", ".join(f"{t['symbol']} {t['flagged']}" for t in top[:12])
# homology records
c = REC["CD33"]
N["cd33_mgi_classes"] = len(c["mgi_classes"])
N["cd33_class_mice"] = ", ".join(sorted({m for v in c["mgi_classes"].values() for m in v["mouse"]}))
N["siglecf_class_humans"] = ", ".join(c["mouse_genes"]["Siglecf"]["human_members"])
N["siglecf_compara_type"] = c["mouse_genes"]["Siglecf"]["compara"]["type"]
N["siglecf_human_perc_id"] = round(c["mouse_genes"]["Siglecf"]["compara"]["human_perc_id"], 1)
N["siglecf_mouse_perc_id"] = round(c["mouse_genes"]["Siglecf"]["compara"]["mouse_perc_id"], 1)
N["cd33_human_perc_id_in_cd33"] = round(c["mouse_genes"]["Cd33"]["compara"]["human_perc_id"], 1)
N["cd33_mouse_perc_id_in_cd33"] = round(c["mouse_genes"]["Cd33"]["compara"]["mouse_perc_id"], 1)
N["cd33_compara_n_mouse"] = c["compara_n_mouse_orthologs"]
N["cd33_compara_types"] = ", ".join(c["compara_types"])
f = REC["FCGR2B"]
N["fcgr3_class_humans"] = ", ".join(f["mouse_genes"]["Fcgr3"]["human_members"])
N["fcgr3_compara_type"] = f["mouse_genes"]["Fcgr3"]["compara"]["type"]
d = REC["DNMT3B"]
N["dnmt3c_in_mgi_classes"] = bool(d["mouse_genes"]["Dnmt3c"]["classes"])
N["dnmt3c_compara_type"] = d["mouse_genes"]["Dnmt3c"]["compara"]["type"]
(HERE / "numbers.json").write_text(json.dumps(N, indent=1) + "\n")
print(json.dumps(N, indent=1))
