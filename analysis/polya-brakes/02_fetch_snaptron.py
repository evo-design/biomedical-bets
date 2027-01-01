#!/usr/bin/env python3
"""Fetch Snaptron junctions for every ClinGen HI=3 gene (plus calibration genes):
  - gtexv2 (GTEx v8, 19,081 runs): all junctions on the gene's strand within the gene span.
  - srav3h restricted (sids=) to the paired NMD-inhibition runs listed in nmd_design.json.
Raw responses are cached gzipped under DATA/polya-brakes/snaptron/{gtexv2,srav3h_nmd}/<gene>.tsv.gz.
Usage: 02_fetch_snaptron.py [extra_sids_json name]   (optional second cohort for living-cell checks)
"""
import gzip, json, sys, time
import pandas as pd
from common import *

CONTROL_GENES = ["OPA1", "CALCA", "CSTF3", "PCF11", "SRSF2", "SRSF3", "SRSF6", "SRSF7", "TRA2B",
                 "MGA", "DICER1", "FOXN3", "CARD11", "CHST11", "FLT1"]

models = load_models()
hi3 = pd.read_csv(RES / "hi3_genes.tsv", sep="\t")
genes = hi3.loc[hi3.canonical_protein_coding, "gene"].tolist() + [g for g in CONTROL_GENES if g in models]
design = json.load(open(HERE / "nmd_design.json"))
nmd_rails = sorted({r for k, v in design.items() if not k.startswith("_") for r in v["kd"] + v["ctrl"]})
print(f"{len(genes)} genes; {len(nmd_rails)} NMD-design runs", flush=True)

(SNAP / "gtexv2").mkdir(parents=True, exist_ok=True)
(SNAP / "srav3h_nmd").mkdir(parents=True, exist_ok=True)
sids = ",".join(map(str, nmd_rails))
t0 = time.time()
for i, gname in enumerate(genes):
    g = models[gname]
    reg = f"{g['chrom']}:{g['start']}-{g['end']}"
    for ds, sub, extra in (("gtexv2", "gtexv2", ""), ("srav3h", "srav3h_nmd", f"&sids={sids}")):
        out = SNAP / sub / f"{gname}.tsv.gz"
        if out.exists():
            continue
        url = f"https://snaptron.cs.jhu.edu/{ds}/snaptron?regions={reg}&rfilter=strand:{g['strand']}{extra}"
        txt = fetch(url)
        if txt.count("\n") < 2:
            print(f"WARNING: no junctions returned for {gname} {ds} {reg}", flush=True)
        with gzip.open(out, "wt") as f:
            f.write(txt)
    if i % 25 == 0:
        print(f"[{time.time()-t0:.0f}s] {i}/{len(genes)} {gname}", flush=True)
print("done", flush=True)
