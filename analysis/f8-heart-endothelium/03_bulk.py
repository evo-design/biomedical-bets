"""F8 in bulk RNA.

1. Cardoso-Moreira et al. 2019: median RPKM of F8 in adult hearts of mouse (P63), rat (P112), rhesus macaque (P1095 to
   P8030), and human (adult stages young adult to senior; the series has one young adult and one older middle-aged
   heart); rat and macaque genes are the Ensembl Compara 116 one-to-one orthologs of human F8.
2. Cleuren et al. 2019 EC-TRAP (GEO GSE138629): mouse endothelial ribosome-bound RNA and whole-tissue lysate in brain,
   heart, kidney, liver, and lung; mean of three replicates of the deposited normalized values.
Writes results/cm2019_heart.tsv, results/cm2019_heart_samples.tsv, and results/ectrap.tsv.
"""
import re

import numpy as np
import pandas as pd

from common import IN, RES, log

CM = {  # species: (file, adult-stage regex, F8 gene id)
    "Mouse": ("Mouse", r"^P63$", "ENSMUSG00000031196"),
    "Rat": ("Rat", r"^P112$", "ENSRNOG00000031197"),
    "Rhesus macaque": ("Rhesus", r"^P(1095|3285|5475|8030)$", "ENSMMUG00000010245"),
    "Human": ("Human", r"^(youngAdult|youngMidAge|olderMidAge|senior|Senior)$", "ENSG00000185010"),
}
rows, samples = [], []
for sp, (f, adult, gid) in CM.items():
    with open(IN / "cm2019" / f"{f}.RPKM.txt") as fh:
        hdr = [h.strip('"') for h in fh.readline().split()]
        vals = None
        for line in fh:
            if line[:line.index(" ")].strip('"') == gid:
                vals = line.split()[1:]
                break
    if vals is None or len(vals) != len(hdr):
        raise SystemExit(f"{sp}: {gid} missing or malformed in {f}.RPKM.txt")
    v = [(h, float(x)) for h, x in zip(hdr, vals) if h.split(".")[0] == "Heart" and re.match(adult, h.split(".")[1])]
    if not v:
        raise SystemExit(f"{sp}: no adult heart samples")
    rows.append(dict(species=sp, gene_id=gid, n=len(v), median_rpkm=float(np.median([x for _, x in v]))))
    samples += [dict(species=sp, sample=h, rpkm=x) for h, x in v]
cm = pd.DataFrame(rows)
cm.to_csv(RES / "cm2019_heart.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(samples).to_csv(RES / "cm2019_heart_samples.tsv", sep="\t", index=False, float_format="%.6g")
log(cm.to_string())

d = pd.read_csv(IN / "geo" / "GSE138629_GEO_TRAP_rSeq.csv.gz", index_col=0)
d.index = d.index.str.strip()
F8 = "ENSMUSG00000031196"
if F8 not in d.index:
    raise SystemExit("F8 missing from the EC-TRAP table")
out = []
for t in ("Brain", "Heart", "Kidney", "Liver", "Lung"):
    r = {"tissue": t}
    for kind in ("ECTRAP", "lysate"):
        cols = [c for c in d.columns if c.startswith(f"{t}_{kind}_R")]
        if len(cols) != 3:
            raise SystemExit(f"{t} {kind}: expected 3 replicates, found {len(cols)}")
        r[kind] = float(d.loc[F8, cols].mean())
    out.append(r)
ec = pd.DataFrame(out)
ec.to_csv(RES / "ectrap.tsv", sep="\t", index=False, float_format="%.6g")
log(ec.to_string())
