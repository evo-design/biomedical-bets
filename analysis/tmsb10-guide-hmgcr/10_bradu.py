"""VIPerturb-seq K562 genome-wide screen (Bradu, Blair et al. 2026): HMGCR and sterol genes under three TMSB10 guides
that do not seed HMGCR, under SREBP-pathway controls, and under the AAR2 guide that seeds the HMGCR +107 site.
TMSB10, SCAP and MBTPS1 cells are in the object "binB"; SREBF2, MBTPS2 and AAR2 in "binA". Each object is analysed
against its own non-targeting cells.

Statistic: log2((observed UMIs + 0.5) / (expected + 0.5)); expected = the gene's share of UMIs in the object's
non-targeting cells times the guide's total UMIs. sterol_median: median over the 15 sterol-synthesis genes of
02_pie.py. Null: 1,000 draws of the same number of non-targeting cells
(seed 20261224). Output: results/bradu_focus.tsv
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from paths import DATA  # noqa: E402

WORK = DATA / "tmsb10-guide-hmgcr" / "work"
# the same 15 sterol-synthesis genes as 02_pie.py (the page's list); LDLR and ACAT2 are reported but not in the median
STEROL = ["HMGCS1", "INSIG1", "SQLE", "FDPS", "LSS", "MVD", "DHCR7", "FDFT1", "IDI1", "MSMO1", "CYP51A1", "STARD4",
          "SC5D", "NSDHL", "MVK"]
EXTRA = ["LDLR", "ACAT2"]
FOCUS = ["TMSB10", "SCAP", "MBTPS1", "SREBF2", "MBTPS2", "AAR2"]
rows = []
for obj in ["binA", "binB"]:
    C = pd.read_csv(WORK / f"bradu_{obj}_cells.tsv.gz", sep="\t", low_memory=False)
    C["guide"] = C["guide"].astype(str)
    isn = C.guide.str.startswith("NO-TARGET").values
    genes = [g for g in ["HMGCR", "TMSB10"] + STEROL + EXTRA if g in C.columns]
    st = [g for g in STEROL if g in C.columns]
    if len(st) != len(STEROL):
        raise RuntimeError(f"{obj}: sterol genes missing from the extracted panel: {sorted(set(STEROL) - set(st))}")
    rate = {g: C.loc[isn, g].sum() / C.loc[isn, "total_umis"].sum() for g in genes}
    C["target"] = C.guide.map(lambda s: (re.match(r"^(.+?)g\d+$", s) or re.match(r"(.*)", s)).group(1))
    rng = np.random.default_rng(20261224)
    nidx = np.where(isn)[0]
    hc, tc = C.HMGCR.values[nidx], C.total_umis.values[nidx]
    print(obj, "cells", len(C), "non-targeting", len(nidx), flush=True)

    def add(label, sub, kind):
        n = len(sub)
        r = dict(object=obj, unit=label, kind=kind, n_cells=n)
        for g in genes:
            r[g] = float(np.log2((sub[g].sum() + 0.5) / (rate[g] * sub.total_umis.sum() + 0.5)))
        r["sterol_median"] = float(np.median([r[g] for g in st]))
        nv = np.array([np.log2((hc[s].sum() + 0.5) / (rate["HMGCR"] * tc[s].sum() + 0.5))
                       for s in (rng.choice(len(nidx), n, replace=False) for _ in range(1000))])
        r["HMGCR_null_sd"] = float(nv.std())
        r["HMGCR_null_p2.5"] = float(np.percentile(nv, 2.5))
        r["HMGCR_null_frac_le"] = float((nv <= r["HMGCR"]).mean())
        rows.append(r)

    for t in FOCUS:
        sub_t = C[C.target == t]
        if len(sub_t) == 0:
            continue
        add(t + " (all guides)", sub_t, "gene")
        for gid in sorted(sub_t.guide.unique()):
            add(gid, sub_t[sub_t.guide == gid], "guide")
R = pd.DataFrame(rows)
R.to_csv(A / "results" / "bradu_focus.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 30)
print(R[["object", "unit", "n_cells", "HMGCR", "TMSB10", "HMGCS1", "INSIG1", "sterol_median", "HMGCR_null_sd",
         "HMGCR_null_frac_le"]].to_string())
