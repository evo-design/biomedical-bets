#!/usr/bin/env python3
"""MGI homology classes and Ensembl Compara orthology calls for the mouse genes behind CD33, FCGR2B, and DNMT3B.

  - For each human target, the MGI classes it belongs to and their mouse members; for each contributing mouse gene,
    the human members of its own classes (or absence from the MGI classes).
  - Ensembl Compara (REST, release 116) orthology type and percent identity for each human target and mouse gene.

Writes results/records.json.
"""
import csv
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
D = DATA / "cd33-siglecf-evidence"
TARGETS = ["CD33", "FCGR2B", "DNMT3B"]

genes = list(csv.DictReader(open(RES / "mouse_genes.tsv"), delimiter="\t"))
hom = pd.read_csv(D / "mgi" / "HOM_MouseHumanSequence.rpt.gz", sep="\t", dtype=str)
hum = hom[hom["NCBI Taxon ID"] == "9606"]
mou = hom[hom["NCBI Taxon ID"] == "10090"]

out = {}
for t in TARGETS:
    keys = sorted(set(hum[hum.Symbol == t]["DB Class Key"]))
    classes = {k: {"human": sorted(hum[hum["DB Class Key"] == k].Symbol),
                   "mouse": sorted(mou[mou["DB Class Key"] == k].Symbol)} for k in keys}
    mice = sorted({g["mouse_gene"] for g in genes if g["target"] == t})
    own = {}
    for m in mice:
        mk = sorted(set(mou[mou.Symbol == m]["DB Class Key"]))
        own[m] = {"classes": mk, "human_members": sorted(set(hum[hum["DB Class Key"].isin(mk)].Symbol)),
                  "in_target_class": bool(set(mk) & set(keys))}
    hj = json.loads((D / "ensembl" / f"homology_{t}.json").read_text())
    comp = {}
    for h in hj["data"][0]["homologies"]:
        comp[h["target"]["id"]] = {"type": h["type"], "human_perc_id": h["source"]["perc_id"],
                                   "mouse_perc_id": h["target"]["perc_id"]}
    for m in mice:
        ens = sorted({g["mouse_ensembl"] for g in genes if g["target"] == t and g["mouse_gene"] == m})
        if len(ens) != 1 or ens[0] not in comp:
            raise SystemExit(f"{t}/{m}: no unique Ensembl id with a Compara orthology call ({ens})")
        own[m]["ensembl"] = ens[0]
        own[m]["compara"] = comp[ens[0]]
    out[t] = {"mgi_classes": classes, "mouse_genes": own, "compara": comp,
              "compara_n_mouse_orthologs": len(comp),
              "compara_types": sorted({c["type"] for c in comp.values()})}
(RES / "records.json").write_text(json.dumps(out, indent=1) + "\n")
print(json.dumps(out, indent=1)[:3000])
