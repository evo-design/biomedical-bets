"""ClinVar rows for ZFP36L1 and ZFP36L2 (GRCh38, variants assigned to that gene alone) and how many name a
reproductive phenotype (female infertility, oocyte or embryo arrest, and related terms).
Writes results/clinvar_zfp36l1_l2.tsv (the rows) and results/clinvar_summary.json."""
import csv
import gzip
import json
import re

from common import PUBLIC, RES

RX = re.compile(r"infertil|oocyte|ovum|zygot|embryo|preimplantation|maturation|recurrent pregnancy|female", re.I)
keep = ["AlleleID", "Type", "Name", "GeneSymbol", "ClinicalSignificance", "PhenotypeList", "OriginSimple",
        "NumberSubmitters", "LastEvaluated", "ReviewStatus"]
rows = []
with gzip.open(PUBLIC / "raw" / "clinvar_variant_summary.txt.gz", "rt") as fh:
    r = csv.reader(fh, delimiter="\t")
    h = next(r)
    h[0] = h[0].lstrip("#")
    ix = {k: i for i, k in enumerate(h)}
    for x in r:
        if x[ix["Assembly"]] != "GRCh38":
            continue
        if x[ix["GeneSymbol"]] in ("ZFP36L1", "ZFP36L2"):
            rows.append({k: x[ix[k]] for k in keep})
rows.sort(key=lambda d: (d["GeneSymbol"], int(d["AlleleID"])))
with open(RES / "clinvar_zfp36l1_l2.tsv", "w", newline="") as o:
    w = csv.DictWriter(o, fieldnames=keep, delimiter="\t")
    w.writeheader()
    w.writerows(rows)
out = {}
for g in ("ZFP36L1", "ZFP36L2"):
    s = [d for d in rows if d["GeneSymbol"] == g]
    hit = [d for d in s if RX.search(d["PhenotypeList"])]
    out[g] = {"rows": len(s), "reproductive_rows": len(hit),
              "reproductive_phenotypes": sorted({p for d in hit for p in d["PhenotypeList"].split("|") if RX.search(p)})}
    print(g, out[g])
if out["ZFP36L1"]["rows"] == 0:
    print("warning: no ZFP36L1 rows found in ClinVar")
json.dump(out, open(RES / "clinvar_summary.json", "w"), indent=1, sort_keys=True)
