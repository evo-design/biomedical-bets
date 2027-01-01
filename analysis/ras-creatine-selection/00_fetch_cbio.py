"""Fetch the CPTAC colon cohort (cBioPortal study coad_cptac_2019) through the public cBioPortal API.

Writes, only if missing, DATA/ras-creatine-selection/dl/cbio/:
  coad_mut.json         mutations in KRAS (3845), NRAS (4893) and BRAF (673), detailed projection
  coad_rna.json         RNA (coad_cptac_2019_rna_seq_v2_mrna) of CKB, SLC6A8, EPCAM, KRT8, PTPRC, GAMT, GATM
  coad_prot.json        protein abundance (coad_cptac_2019_protein_quantification) of the same genes
  coad_sequenced.json   sample IDs of the sequenced sample list
Our copies were fetched on 25 December 2026. The portal can change; the analysis uses the cached files.
"""
import json
import sys
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "ras-creatine-selection" / "dl" / "cbio"
D.mkdir(parents=True, exist_ok=True)
API = "https://www.cbioportal.org/api"
ST = "coad_cptac_2019"
GENES = [1152, 6535, 4072, 3856, 5788, 2593, 2628]


def call(path, body=None):
    req = urllib.request.Request(API + path, data=json.dumps(body).encode() if body is not None else None,
                                 headers={"User-Agent": "bb-analysis/1.0", "Content-Type": "application/json",
                                          "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.loads(r.read())


jobs = {
    "coad_mut.json": lambda: call(f"/molecular-profiles/{ST}_mutations/mutations/fetch?projection=DETAILED",
                                  {"sampleListId": f"{ST}_all", "entrezGeneIds": [3845, 4893, 673]}),
    "coad_rna.json": lambda: call(f"/molecular-profiles/{ST}_rna_seq_v2_mrna/molecular-data/fetch",
                                  {"sampleListId": f"{ST}_all", "entrezGeneIds": GENES}),
    "coad_prot.json": lambda: call(f"/molecular-profiles/{ST}_protein_quantification/molecular-data/fetch",
                                   {"sampleListId": f"{ST}_all", "entrezGeneIds": GENES}),
    "coad_sequenced.json": lambda: call(f"/sample-lists/{ST}_sequenced")["sampleIds"],
}
for name, fn in jobs.items():
    p = D / name
    if p.exists() and p.stat().st_size > 0:
        print("have", p)
        continue
    data = fn()
    if not data:
        raise SystemExit(f"empty response for {name}")
    json.dump(data, open(p, "w"))
    print("got ", p, len(data))
