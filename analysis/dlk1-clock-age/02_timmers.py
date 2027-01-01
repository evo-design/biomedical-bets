#!/usr/bin/env python3
"""Step 2 (SLURM, after step 1): parental-lifespan statistics (Timmers et al. 2019) at the SomaScan cis credible-set
variants and the DLK1 credible-set variants.

Lifts every variant of the step-1 credible sets from GRCh38 to GRCh37 (UCSC chain) and keeps the Timmers rows at those
positions. Writes DATA/dlk1-clock-age/work/timmers_rows.tsv (Timmers columns: a1 = effect allele, beta1 = log hazard
protection ratio per a1 allele, positive = longer life) and work/lifted.tsv (variantId -> GRCh37 position).
"""
import gzip
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import DATA  # noqa: E402
from lift import Lifter  # noqa: E402

HERE = Path(__file__).resolve().parent
DL = DATA / "dlk1-clock-age" / "dl"
WORK = DATA / "dlk1-clock-age" / "work"
lift = Lifter(DL / "ucsc" / "hg38ToHg19.over.chain.gz")

v = pd.concat([pd.read_csv(WORK / "sun_top_variants.tsv", sep="\t", usecols=["variantId"]),
               pd.read_csv(HERE / "results" / "dlk1_set_variants.tsv", sep="\t", usecols=["variantId"])]).drop_duplicates()
p = v.variantId.str.split("_", expand=True)
lo = [lift(c, int(x)) for c, x in zip(p[0], p[1])]
v["chr37"] = pd.array([x[0] if x else None for x in lo], dtype="string")
v["pos37"] = pd.array([x[1] if x else None for x in lo], dtype="Int64")
v.to_csv(WORK / "lifted.tsv", sep="\t", index=False)
want = {(c, int(x)) for c, x in zip(v.chr37, v.pos37) if pd.notna(c)}
print(f"variants {len(v)}, lifted {len(want)}")

rows = []
with gzip.open(DL / "timmers2019" / "lifegen_phase2_bothpl_alldr_2017_09_18.tsv.gz", "rt") as f:
    hdr = f.readline().rstrip("\t\n").split("\t")
    ic, ip = hdr.index("chr"), hdr.index("pos")
    for line in f:
        q = line.split("\t")
        if (q[ic], int(q[ip])) in want:
            rows.append(q[: len(hdr)])
tm = pd.DataFrame(rows, columns=hdr)
if tm.empty:
    raise SystemExit("no Timmers rows matched")
tm.to_csv(WORK / "timmers_rows.tsv", sep="\t", index=False)
print("Timmers rows kept:", len(tm))
