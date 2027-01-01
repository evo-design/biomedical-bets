"""Ror1 in sorted mouse alveolar type 1 (Hopx reporter) and type 2 (Sftpc reporter) cells at four stages (GEO
GSE148487; Penkala et al. 2021), as deposited (log2-scale normalized values, two replicates per group).

Writes results/gse148487_sorted.tsv: one row per sample with Ror1 and marker values.
"""
import gzip
import io
import tarfile

import pandas as pd

from common import IN, RES, log

IDS = {"Ror1": "ENSMUSG00000035305", "Hopx": "ENSMUSG00000059325", "Ager": "ENSMUSG00000015452",
       "Sftpc": "ENSMUSG00000022097", "Ptprc": "ENSMUSG00000026395"}
rows = []
with tarfile.open(IN / "gse148487" / "GSE148487_RAW.tar") as tf:
    for m in sorted(tf.getmembers(), key=lambda m: m.name):
        s = pd.read_csv(io.BytesIO(gzip.decompress(tf.extractfile(m).read())), index_col=0).iloc[:, 0]
        gsm, sort, stage, rep = m.name.replace(".csv.gz", "").split("_")
        r = {"sample": gsm, "sort": sort, "stage": stage, "replicate": int(rep)}
        for g, e in IDS.items():
            if e not in s.index:
                raise SystemExit(f"{m.name}: {g} ({e}) missing")
            r[g] = float(s[e])
        rows.append(r)
out = pd.DataFrame(rows)
order = {"e15.5": 0, "e18.5": 1, "P4": 2, "adult": 3}
out = out.sort_values(["stage", "sort", "replicate"], key=lambda c: c.map(order) if c.name == "stage" else c)
out.to_csv(RES / "gse148487_sorted.tsv", sep="\t", index=False, float_format="%.4f")
log(out.to_string())
