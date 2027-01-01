#!/usr/bin/env python3
"""Cut the two large inputs down to what the analysis needs (one core, about two minutes, under 1 GB).

  eQTLGen cis-eQTLs: every row with an SNP on GRCh37 chr2:202,600,000-204,400,000 -> work/eqtlgen_chr2.tsv
  BloodVariome Table S4D (effect matrix) and S4B (lead variants): the rows of the credible set whose candidate genes
    are FAM117B and ICA1L -> work/bv_s4d_long.tsv (one line per trait) and work/bv_s4b_row.tsv
"""
import gzip
import sys
from pathlib import Path

import openpyxl
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, WORK  # noqa: E402

EQ = DL / "2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz"
BV = DL / "EMS215071-supplement-Supplementary_Tables.xlsx"
WINDOW = (2, 202_600_000, 204_400_000)


def eqtlgen():
    n = 0
    with gzip.open(EQ, "rt") as f, open(WORK / "eqtlgen_chr2.tsv", "w") as out:
        hdr = f.readline()
        out.write(hdr)
        cols = hdr.rstrip("\n").split("\t")
        ic, ip = cols.index("SNPChr"), cols.index("SNPPos")
        for line in f:
            p = line.split("\t", ip + 1)
            if int(p[ic]) == WINDOW[0] and WINDOW[1] <= int(p[ip]) <= WINDOW[2]:
                out.write(line)
                n += 1
    if n == 0:
        raise SystemExit("no eQTLGen rows in the window")
    print("eQTLGen rows kept:", n, flush=True)


def bloodvariome():
    wb = openpyxl.load_workbook(BV, read_only=True)
    lead = None
    for i, r in enumerate(wb["S4B - Lead variant, lead trait"].iter_rows(values_only=True)):
        if i == 4:
            hdr_b = list(r)
        elif i > 4 and r[7] is not None and "FAM117B" in str(r[7]):
            lead = dict(zip(hdr_b, r))
    if lead is None:
        raise SystemExit("no FAM117B credible set in S4B")
    pd.DataFrame([lead]).to_csv(WORK / "bv_s4b_row.tsv", sep="\t", index=False)
    cs = lead["cs_id"]
    row = None
    for i, r in enumerate(wb["S4D - Effect matrix"].iter_rows(values_only=True)):
        if i == 4:
            hdr = list(r)
        elif i > 4 and r[0] == cs:
            row = dict(zip(hdr, r))
            break
    if row is None:
        raise SystemExit(f"{cs} not in S4D")
    out = []
    for h in hdr:
        if isinstance(h, str) and h.endswith(" (Beta)"):
            t = h[: -len(" (Beta)")]
            b, p = row[h], row[t + " (P)"]
            if b is None or p is None or b == "NA" or p == "NA":
                continue
            out.append({"trait": t, "beta": float(b), "p": float(p)})
    d = pd.DataFrame(out).sort_values("trait").reset_index(drop=True)
    d.attrs = {}
    d.to_csv(WORK / "bv_s4d_long.tsv", sep="\t", index=False)
    meta = {k: row[k] for k in ["cs_id", "SNP", "chr", "pos", "OA", "EA", "EAF", "Pthrs"]}
    pd.DataFrame([meta]).to_csv(WORK / "bv_s4d_meta.tsv", sep="\t", index=False)
    print("BloodVariome", cs, "traits with values:", len(d), flush=True)


def main():
    WORK.mkdir(parents=True, exist_ok=True)
    eqtlgen()
    bloodvariome()
    print("01_extract: done")


if __name__ == "__main__":
    main()
