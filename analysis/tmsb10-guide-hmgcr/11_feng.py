"""hiPSC genome-scale CRISPRi Perturb-seq across 34 donor lines (Feng et al. 2026; figshare 26819743,
GenomeWideScreen_LFC_byGuide.tsv.gz): per-guide log2 fold changes published by the authors. TMSB10 is targeted there by
three guides that do not seed the HMGCR promoter (checked against results/seed_hmgcr_tmsb10.tsv).

Outputs (results/): feng_focus.tsv (TMSB10, HMGCR and sterol genes under TMSB10 and HMGCR guides),
feng_hmgcr_null.tsv (HMGCR log2 fold change across all guides: mean, SD, percentiles)
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from paths import DATA  # noqa: E402

F = DATA / "tmsb10-guide-hmgcr" / "dl" / "feng" / "GenomeWideScreen_LFC_byGuide.tsv.gz"
RES = A / "results"
PANEL = {"HMGCR", "TMSB10", "HMGCS1", "LDLR", "INSIG1"}
parts = []
for ch in pd.read_csv(F, sep="\t", usecols=["Target", "Guide", "Expressed_Gene_Symbol", "lfc", "pval_adj"],
                      chunksize=5_000_000, dtype={"Target": str, "Guide": str, "Expressed_Gene_Symbol": str}):
    parts.append(ch[ch.Expressed_Gene_Symbol.isin(PANEL)])
p = pd.concat(parts, ignore_index=True)
print("panel rows", len(p), "guides", p.Guide.nunique(), "targets", p.Target.nunique(), flush=True)
h = p[p.Expressed_Gene_Symbol == "HMGCR"].set_index("Guide").lfc
null = pd.DataFrame([dict(n_guides=int(len(h)), mean=float(h.mean()), sd=float(h.std()), q01=float(h.quantile(0.01)),
                          q05=float(h.quantile(0.05)))])
null.to_csv(RES / "feng_hmgcr_null.tsv", sep="\t", index=False, float_format="%.6g")
foc = p[p.Target.isin(["TMSB10", "HMGCR"])].copy()
foc["spacer"] = foc.Guide.str.split("-").str[-1]
w = foc.pivot_table(index=["Target", "Guide", "spacer"], columns="Expressed_Gene_Symbol", values="lfc").reset_index()
q = foc.pivot_table(index=["Guide"], columns="Expressed_Gene_Symbol", values="pval_adj")
w["HMGCR_padj"] = w.Guide.map(q["HMGCR"])
w["TMSB10_padj"] = w.Guide.map(q["TMSB10"])
w["HMGCR_percentile_all_guides"] = [float((h <= v).mean()) for v in w.HMGCR]
seed = pd.read_csv(RES / "seed_hmgcr_tmsb10.tsv", sep="\t")
w["hmgcr_best_seed_len"] = w.spacer.map(seed.drop_duplicates("spacer").set_index("spacer").seed_len)
tm = w[w.Target == "TMSB10"]
if tm.hmgcr_best_seed_len.isna().any():
    raise SystemExit("a hiPSC TMSB10 guide was not seed-scanned: " + ", ".join(tm[tm.hmgcr_best_seed_len.isna()].spacer))
w = w.sort_values(["Target", "Guide"])
w.to_csv(RES / "feng_focus.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 220)
print(null.to_string())
print(w.to_string())
