"""Which embryo stages of the GEO series were profiled by ATAC-seq in 2PN embryos, in 3PN embryos, or both.

Reads the sample titles of both series matrices (two sequencing platforms) and writes results/series_atac_samples.tsv
(one row per ATAC-seq library: stage, embryo type, treatment) and results/series_atac_summary.tsv.
"""
import gzip
import re

import pandas as pd

from common import DL, RES, need

rows = []
for gpl in ["GPL11154", "GPL16791"]:
    with gzip.open(need(DL / f"GSE101571-{gpl}_series_matrix.txt.gz"), "rt") as f:
        for line in f:
            if line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
    for t in titles:
        if not re.search(r"ATAC", t, re.I) or not t.startswith("Human_") or "hESC" in t:
            continue                     # embryos only (embryonic stem cell libraries are skipped)
        m = re.match(r"Human_([^_]+)_(?:(3PN)_)?ATAC-[Ss]eq(?:_(Ctrl|amanitin))?(?:_re\d)?$", t)
        if not m:
            raise RuntimeError(f"unparsed title {t}")
        stage, pn, trt = m.group(1), m.group(2) or "2PN", m.group(3) or "none"
        rows.append(dict(platform=gpl, title=t, stage=stage, embryo=pn, treatment=trt))
df = pd.DataFrame(rows)
df.to_csv(RES / "series_atac_samples.tsv", sep="\t", index=False)
summ = df.groupby(["stage", "embryo", "treatment"]).size().rename("n_libraries").reset_index()
print(summ.to_string(index=False))
summ.to_csv(RES / "series_atac_summary.tsv", sep="\t", index=False)
