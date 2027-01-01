#!/usr/bin/env python3
"""Step 2: single-cell type expression of C3orf85 and MORC1 in the Human Protein Atlas (release 26.0).

Tau is computed on log2(nCPM + 1) over somatic cell types (germ-cell types excluded), as
tau = sum(1 - x_i / max(x)) / (n - 1). Writes results/hpa_cells.tsv and results/hpa.json. Runs in seconds.
"""
import json
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

ZIP = DATA / "c3orf85-hdl" / "dl" / "hpa_v26" / "rna_single_cell_type.tsv.zip"
RES = Path(__file__).resolve().parent / "results"
RES.mkdir(exist_ok=True)
GERM = {"differentiating spermatogonia", "undifferentiated spermatogonia", "early primary spermatocytes",
        "late primary spermatocytes", "early spermatids", "late spermatids", "oocytes"}
GENES = ["C3orf85", "MORC1", "LINC00488"]


def main():
    with zipfile.ZipFile(ZIP) as z:
        hp = pd.read_csv(z.open(z.namelist()[0]), sep="\t")
    hp.columns = ["ens", "gene", "cell_type", "ncpm"]
    M = hp.pivot_table(index="gene", columns="cell_type", values="ncpm", aggfunc="first")
    som = sorted(c for c in M.columns if c not in GERM)
    germ = sorted(c for c in M.columns if c in GERM)
    out = {"n_cell_types": int(M.shape[1]), "n_somatic_types": len(som), "n_genes": int(M.shape[0])}
    rows = []
    for g in GENES:
        if g not in M.index:
            print(f"WARNING: {g} is not in the HPA single-cell table", file=sys.stderr)
            out[f"{g}_present"] = False
            continue
        out[f"{g}_present"] = True
        v = M.loc[g].fillna(0).astype(float)
        x = np.log2(v[som] + 1)
        tau = float((1 - x / x.max()).sum() / (len(x) - 1)) if x.max() > 0 else float("nan")
        s = v[som].sort_values(ascending=False, kind="mergesort")
        out[f"{g}_tau"] = tau
        out[f"{g}_top1"], out[f"{g}_top1_ncpm"] = s.index[0], float(s.iloc[0])
        out[f"{g}_top2"], out[f"{g}_top2_ncpm"] = s.index[1], float(s.iloc[1])
        out[f"{g}_top3"], out[f"{g}_top3_ncpm"] = s.index[2], float(s.iloc[2])
        out[f"{g}_fold_top1_top2"] = float(s.iloc[0] / s.iloc[1])
        out[f"{g}_enterocytes_ncpm"] = float(v.get("enterocytes", np.nan))
        gm = v[germ].sort_values(ascending=False, kind="mergesort")
        out[f"{g}_germ_top"], out[f"{g}_germ_top_ncpm"] = gm.index[0], float(gm.iloc[0])
        for c in M.columns:
            rows.append((g, c, c in GERM, float(v[c])))
    t = pd.DataFrame(rows, columns=["gene", "cell_type", "germ_cell", "ncpm"]).sort_values(["gene", "ncpm", "cell_type"],
                                                                                         ascending=[True, False, True])
    t.to_csv(RES / "hpa_cells.tsv", sep="\t", index=False, float_format="%.6g")
    (RES / "hpa.json").write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(json.dumps(out, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
