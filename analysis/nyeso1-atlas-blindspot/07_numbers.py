"""Step 7: collect every number shown on the page into numbers.json (reads results/ only; no network)."""
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import FEATURES, HERE, PAIRS, RES  # noqa: E402


def kv(name):
    out = {}
    for _, r in pd.read_csv(RES / name, sep="\t", dtype=str).iterrows():
        v = r["value"]
        try:
            v = int(v)
        except ValueError:
            try:
                v = float(v)
            except ValueError:
                pass
        out[r["quantity"]] = v
    return out


def pct(a, b, nd=1):
    return round(100 * a / b, nd)


N = {}
# ---------------------------------------------------------------- HPA
h = kv("hpa_summary.tsv")
N["hpa"] = {k: v for k, v in h.items()}
N["hpa"]["dup_pct_below_1"] = round(100 * h["dup_frac_below_1"])
genes = pd.read_csv(RES / "hpa_genes.tsv", sep="\t")
idn = pd.read_csv(RES / "paralog_identity.tsv", sep="\t")
p3 = idn[(idn.region == "3prime_1000") & ~((idn.gene_a == "CTAG1B") & (idn.gene_b == "CTAG2"))]
gmax = dict(zip(genes.gene, genes.germ_cluster_max_nCPM))
pairs = []
for _, r in p3.iterrows():
    pairs.append(dict(a=r.gene_a, b=r.gene_b, mismatches=int(r.mismatches), a_nCPM=gmax[r.gene_a], b_nCPM=gmax[r.gene_b]))
low = [p for p in pairs if p["mismatches"] <= 1]
high = [p for p in pairs if p["mismatches"] >= 2]
N["paralogs"] = {
    "pairs": len(pairs), "pairs_le1_mismatch": len(low), "pairs_ge2_mismatch": len(high),
    "le1_max_nCPM": max(max(p["a_nCPM"], p["b_nCPM"]) for p in low),
    "ge2_min_of_pair_max_nCPM": min(max(p["a_nCPM"], p["b_nCPM"]) for p in high),
    "mismatches": {f"{p['a']}/{p['b']}": p["mismatches"] for p in pairs},
    "germ_max_nCPM": {g: gmax[g] for p in PAIRS for g in p},
    "bulk_testis_TPM": {g: float(t) for g, t in zip(genes.gene, genes.hpa_bulk_testis_TPM)
                        if g in {x for p in PAIRS for x in p}},
}
ctag = idn[(idn.gene_a == "CTAG1A") & (idn.gene_b == "CTAG1B") & (idn.region == "full_cdna")].iloc[0]
c2 = idn[(idn.gene_a == "CTAG1B") & (idn.gene_b == "CTAG2") & (idn.region == "3prime_1000")].iloc[0]
N["identity"] = {"CTAG1A_len": int(ctag.cdna_len_a), "CTAG1B_len": int(ctag.cdna_len_b),
                 "CTAG1A_CTAG1B_mismatches": int(ctag.mismatches),
                 "CTAG1A_CTAG1B_length_difference": int(ctag.cdna_len_a - ctag.cdna_len_b),
                 "CTAG1B_CTAG2_mismatches": int(c2.mismatches), "CTAG1B_CTAG2_identity_pct": round(100 * c2.identity_ungapped, 1)}

# ---------------------------------------------------------------- GTEx
gt = pd.read_csv(RES / "gtex_testis.tsv", sep="\t").set_index("gene")
N["gtex"] = {g: {"gene_median_TPM": round(float(gt.loc[g, "gene_median_TPM"]), 3 if gt.loc[g, "gene_median_TPM"] < 1 else 2),
                 "transcript_sum_TPM": round(float(gt.loc[g, "transcript_median_sum_TPM"]), 2),
                 # transcript-sum over gene-level TPM, as in results/gtex_testis.tsv; large folds to the nearest 10
                 "fold": (int(round(float(gt.loc[g, "ratio"]), -1)) if float(gt.loc[g, "ratio"]) >= 10
                          else round(float(gt.loc[g, "ratio"]), 1))}
             for g in gt.index}

# ---------------------------------------------------------------- authors' alignments
rf = pd.read_csv(RES / "reads_features.tsv", sep="\t")
tot = rf.groupby("feature")[["reads", "reads_unique", "molecules", "molecules_unique", "cells", "cells_unique"]].sum()
N["alignments"] = {}
for f in list(FEATURES) + ["shared:CTAG2+NY-ESO-1", "shared:MAGEA3+MAGEA6"]:  # reads on segments two features share
    t = tot.loc[f]
    N["alignments"][f] = {k: int(t[k]) for k in tot.columns}
    N["alignments"][f]["pct_molecules_unique"] = pct(t.molecules_unique, t.molecules, 2 if t.molecules_unique / t.molecules > 0.99 else 1)
ny = rf[rf.feature == "NY-ESO-1"].set_index("run")
c2r = rf[rf.feature == "CTAG2"].set_index("run")
ratio = ny.molecules / c2r.molecules
upct = 100 * ny.molecules_unique / ny.molecules
N["alignments"]["runs"] = int(ny.shape[0])
N["alignments"]["NYESO1_to_CTAG2_molecules"] = round(float(tot.loc["NY-ESO-1", "molecules"] / tot.loc["CTAG2", "molecules"]), 2)
N["alignments"]["per_run_ratio_min"] = round(float(ratio.min()), 2)
N["alignments"]["per_run_ratio_max"] = round(float(ratio.max()), 2)
N["alignments"]["per_run_unique_pct_min"] = round(float(upct.min()), 1)
N["alignments"]["per_run_unique_pct_max"] = round(float(upct.max()), 1)
N["alignments"]["identical_copy_pct_unique_max"] = max(N["alignments"][f]["pct_molecules_unique"]
                                                       for f in ("NY-ESO-1", "MAGEA2/2B", "SSX2/2B", "XAGE1A/B"))
N["alignments"]["distinct_gene_pct_unique_min"] = min(N["alignments"][f]["pct_molecules_unique"]
                                                      for f in ("CTAG2", "MAGEA4", "MAGEA3", "MAGEA6"))

# ---------------------------------------------------------------- authors' count matrix and cells
gg = pd.read_csv(RES / "geo_genes.tsv", sep="\t").set_index("gene")
mol = gg["molecules"]
N["matrix"] = {"cells": int(gg.loc["_all_genes", "cells"]),
               **{g: int(mol[g]) for g in gg.index if not g.startswith("_") and gg.loc[g, "in_matrix"] == 1},
               "MAGEA2_in_matrix": int(gg.loc["MAGEA2", "in_matrix"]),
               "CTAG1A_plus_CTAG1B": int(mol["CTAG1A"] + mol["CTAG1B"]),
               "SSX2_plus_SSX2B": int(mol["SSX2"] + mol["SSX2B"]),
               "XAGE1A_plus_XAGE1B": int(mol["XAGE1A"] + mol["XAGE1B"]),
               "NYESO1_pct_of_CTAG2": pct(mol["CTAG1A"] + mol["CTAG1B"], mol["CTAG2"])}
cs = kv("cells_summary.tsv")
N["matrix"].update(cs)
cb = pd.read_csv(RES / "cells_by_class.tsv", sep="\t").set_index("cell_class")
N["cells"] = {}
for cls in cb.index:
    r = cb.loc[cls]
    d = {"cells": int(r.cells)}
    for f in ("NY-ESO-1", "CTAG2", "MAGEA4"):
        d[f"{f}_any"] = int(r[f"{f}_cells_any"])
        d[f"{f}_unique"] = int(r[f"{f}_cells_unique"])
        d[f"{f}_any_pct"] = pct(r[f"{f}_cells_any"], r.cells)
        d[f"{f}_unique_pct"] = pct(r[f"{f}_cells_unique"], r.cells)
    N["cells"][cls] = d
allr = cb.loc["all"]
N["matrix_vs_alignments"] = {f: {"molecules_any": int(allr[f"{f}_molecules_any"]),
                                 "molecules_unique": int(allr[f"{f}_molecules_unique"])} for f in FEATURES}

out = HERE / "numbers.json"
out.write_text(json.dumps(N, indent=1, sort_keys=True, ensure_ascii=False) + "\n")
print(json.dumps(N, indent=1, sort_keys=True)[:6000])
