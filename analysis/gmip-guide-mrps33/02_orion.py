"""X-Atlas/Orion differential-expression tables (PIE release; HCT116 and HEK293T): rows for a few measured genes.

Reads only the rows whose measured gene (`feature`) is one of the focus genes, for every perturbed gene (`target`),
and writes them to results/orion_<cell>_focus.tsv.gz. Ranks and summaries are computed in 07_orion_xaira_summary.py.
"""
import sys
from pathlib import Path

import pyarrow.dataset as pads

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "gmip-guide-mrps33" / "dl" / "orion"
R = A / "results"
R.mkdir(exist_ok=True)
FOCUS = ["MRPS33", "ARL2", "ELF3", "GMIP", "PDLIM2", "MT-CO1", "MT-CO3", "MT-ND3"]
for cell in ["hct116", "hek293t"]:
    ds = pads.dataset(DL / f"{cell}.parquet", format="parquet")
    t = ds.to_table(filter=pads.field("feature").isin(FOCUS),
                    columns=["target", "feature", "log2_fold_change", "p_adj", "target_ncells", "ref_mean"]).to_pandas()
    if t.empty:
        raise SystemExit(f"{cell}: no rows for the focus genes")
    t = t.sort_values(["feature", "target"]).reset_index(drop=True)
    t.to_csv(R / f"orion_{cell}_focus.tsv.gz", sep="\t", index=False, float_format="%.6g",
             compression={"method": "gzip", "mtime": 0})
    print(cell, len(t), "rows;", t.target.nunique(), "targets;", sorted(t.feature.unique()), flush=True)
