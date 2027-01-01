"""S1PR5 protein in sorted human immune cells (Rieckmann et al. 2017; PRIDE PXD004352, single-shot MaxQuant output).

Reads proteinGroups.txt from inside the downloaded archive, drops reverse, contaminant, and site-only protein groups,
and writes, per sample of the steady-state monocyte, NK, and T-cell populations, the LFQ intensity of S1PR5 and of
lineage markers (perforin and granulysin for NK-cell carry-over, CD14 and FCGR3A for monocytes).
Output: results/proteome_s1pr5.tsv (one row per sample) and results/proteome_summary.tsv (per cell type).
"""
import io
import re
import zipfile

import numpy as np
import pandas as pd

from common import IN, RES, log

GENES = ["S1PR5", "PRF1", "GNLY", "CD14", "FCGR3A", "CD3E"]
KEEP = re.compile(r"^(MO\.(classical|intermediate|nonclassical)|NK\.(dim|bright)|T8\.EMRA|T4\.EMRA)$")

z = zipfile.ZipFile(IN / "pride" / "total.proteomes.single.shot.zip")
names = [n for n in z.namelist() if n.endswith("proteinGroups.txt")]
assert len(names) == 1, names
log(f"reading {names[0]}")
raw = z.read(names[0])
hdr = pd.read_csv(io.BytesIO(raw), sep="\t", nrows=0).columns.tolist()
lfq = [c for c in hdr if c.startswith("LFQ.intensity.")]
assert lfq, "no LFQ columns"
flags = [c for c in ["Reverse", "Potential.contaminant", "Only.identified.by.site"] if c in hdr]
assert len(flags) == 3, flags
df = pd.read_csv(io.BytesIO(raw), sep="\t", usecols=["Gene.names"] + flags + lfq, low_memory=False)
for f in flags:
    df = df[df[f].fillna("") != "+"]
log(f"{len(df)} protein groups after filtering; {len(lfq)} LFQ columns")
gl = df["Gene.names"].fillna("").astype(str).str.split(";")

HITS = {}
for g in GENES:
    hit = df[gl.apply(lambda x: g in x)]
    if len(hit) == 0 or (g == "S1PR5" and len(hit) != 1):
        raise ValueError(f"{g}: {len(hit)} protein groups")
    if len(hit) > 1:
        log(f"warning: {g} in {len(hit)} protein groups; using the first, {hit['Gene.names'].iloc[0]}")
    HITS[g] = hit.iloc[[0]]

rows = []
for c in lfq:
    m = re.match(r"^LFQ\.intensity\.(.+)_(\d+) \((steady-state|activated)\)$", c)
    if not m:
        raise ValueError(f"unexpected column name {c}")
    ct, rep, state = m.group(1), int(m.group(2)), m.group(3)
    if state != "steady-state" or not KEEP.match(ct):
        continue
    r = dict(celltype=ct, replicate=rep)
    for g in GENES:
        hit = HITS[g]
        r[g] = float(hit[c].iloc[0]) if pd.notna(hit[c].iloc[0]) else 0.0
    rows.append(r)
P = pd.DataFrame(rows).sort_values(["celltype", "replicate"]).reset_index(drop=True)
P.to_csv(RES / "proteome_s1pr5.tsv", sep="\t", index=False, float_format="%.6g")
log(P.to_string())
S = P.groupby("celltype").agg(samples=("S1PR5", "size"), s1pr5_detected=("S1PR5", lambda v: int((v > 0).sum())),
                              s1pr5_mean=("S1PR5", "mean"), prf1_mean=("PRF1", "mean")).reset_index()
S.to_csv(RES / "proteome_summary.tsv", sep="\t", index=False, float_format="%.6g")
log(S.to_string())
