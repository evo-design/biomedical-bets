"""PTER protein in cortex: Human Protein Atlas staining calls and ProteomicsDB mass-spectrometry intensities.

Outputs results/hpa_staining.tsv (per antibody: protein-array validation, staining level by cell type in cerebral
cortex, caudate and kidney), results/hpa_summary.tsv (the atlas's RNA and protein tissue-specificity labels) and
results/proteomicsdb.tsv (normalised MS1 intensity, log10, per tissue).
"""
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

A = Path(__file__).resolve().parent
D = DATA / "pter-cortex-antisense"
RES = A / "results"
RES.mkdir(exist_ok=True)

entry = ET.parse(D / "hpa" / "PTER.xml").getroot().find("entry")
rows = []
for ab in entry.findall("antibody"):
    pa = ab.find("proteinArray/verification")
    for te in ab.findall("tissueExpression"):
        if te.get("assayType") != "tissue":
            continue
        for d in te.findall("data"):
            t = d.find("tissue")
            if t is None or t.text not in ("Cerebral cortex", "Caudate", "Kidney"):
                continue
            for c in d.findall("tissueCell"):
                rows.append(dict(antibody=ab.get("id"), protein_array=pa.text if pa is not None else "",
                                 protein_array_note=pa.get("description") if pa is not None else "",
                                 tissue=t.text, cell_type=c.findtext("cellType"), level=c.findtext("level")))
st = pd.DataFrame(rows).sort_values(["antibody", "tissue", "cell_type"])
if st.empty:
    raise SystemExit("no HPA staining rows parsed")
st.to_csv(RES / "hpa_staining.tsv", sep="\t", index=False)

j = json.load(open(D / "hpa" / "PTER.json"))
j = j[0] if isinstance(j, list) else j
keys = ["RNA tissue specificity", "RNA tissue specific nTPM", "Protein tissue specificity",
        "Protein tissue specific Intensity", "Tissue expression cluster", "Antibody"]
pd.DataFrame([dict(field=k, value=json.dumps(j.get(k))) for k in keys]).to_csv(RES / "hpa_summary.tsv", sep="\t",
                                                                                 index=False)

p = json.load(open(D / "proteomicsdb" / "Q96BW5.json"))["d"]["results"]
pdb = pd.DataFrame([dict(tissue=x["TISSUE_NAME"], log10_normalized_intensity=float(x["NORMALIZED_INTENSITY"]),
                         samples=int(x["SAMPLES"])) for x in p])
pdb = pdb.sort_values("log10_normalized_intensity", ascending=False).reset_index(drop=True)
pdb["rank"] = pdb.index + 1
pdb.to_csv(RES / "proteomicsdb.tsv", sep="\t", index=False, float_format="%.6g")
print(st.to_string())
print(pdb[pdb.tissue.isin(["kidney", "cerebral cortex", "brain", "liver"])].to_string(), "of", len(pdb))
