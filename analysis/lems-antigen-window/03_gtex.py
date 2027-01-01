"""Step 3. Normal-tissue windows from GTEx v8 median TPM.

For each gene and each GTEx tissue, the window ratio is the tissue median divided by the tumour median (George et al.
2015, FPKM; and, as a unit-consistent check, the DepMap SCLC line median, TPM). CACNA1A's ratio divided by DLL3's says
how many times worse (higher) CACNA1A's normal-tissue exposure is relative to its tumour level. Brain uses each gene's
highest brain region. Uncertainty from the tumour medians comes from the tumour bootstrap of step 1 (GTEx medians are
held fixed).

Reads   DATA/lems-antigen-window/dl/gtex/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz
        results/tumour_summary.json, results/boot_tumour_medians.npy, results/lines_summary.json
Writes  results/gtex_tissues.tsv     median TPM and window ratios per tissue for CACNA1A, DLL3, SEZ6
        results/gtex_summary.json    brain and nerve windows, sensitivity versions, tissue ranks
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
GCT = DATA / "lems-antigen-window" / "dl" / "gtex" / "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz"
IDS = {"CACNA1A": "ENSG00000141837", "DLL3": "ENSG00000090932", "SEZ6": "ENSG00000063015"}

g = pd.read_csv(GCT, sep="\t", skiprows=2)
g["base"] = g["Name"].str.split(".").str[0]
rows = {}
for sym, ens in IDS.items():
    r = g[g["base"] == ens]
    if len(r) != 1 or r["Description"].iloc[0] != sym:
        raise RuntimeError(f"{sym}: expected one GTEx row for {ens}, got {len(r)}")
    rows[sym] = r.drop(columns=["Name", "Description", "base"]).iloc[0].astype(float)
G = pd.DataFrame(rows)  # tissues x genes
# GTEx portal tissue identifiers ("Nerve - Tibial" -> "Nerve_Tibial", "Brain - Nucleus accumbens (basal ganglia)" ->
# "Brain_Nucleus_accumbens_basal_ganglia")
G.index = [t.replace(" - ", "_").replace("(", "").replace(")", "").replace(" ", "_") for t in G.index]
G.index.name = "tissue"
tissues = list(G.index)
brain = [t for t in tissues if t.startswith("Brain")]

tum = json.load(open(RES / "tumour_summary.json"))
lines = json.load(open(RES / "lines_summary.json"))
tmed = {s: tum["median"][s] for s in IDS}
lmed = {s: lines["median"][s] for s in IDS}

tab = G.copy()
for s in IDS:
    tab[f"{s}_over_tumour"] = G[s] / tmed[s]
    tab[f"{s}_over_lines"] = G[s] / lmed[s]
tab["window_tumour"] = tab["CACNA1A_over_tumour"] / tab["DLL3_over_tumour"]
tab["window_lines"] = tab["CACNA1A_over_lines"] / tab["DLL3_over_lines"]
tab = tab.sort_index()
tab.to_csv(RES / "gtex_tissues.tsv", sep="\t", float_format="%.6g")


def brain_max(s):
    t = G.loc[brain, s].idxmax()
    return t, float(G.loc[t, s])


out = {"n_tissues": len(tissues), "n_brain_regions": len(brain), "tumour_median": tmed, "line_median": lmed}
for s in IDS:
    t, v = brain_max(s)
    out[s] = {"brain_max_tissue": t, "brain_max_tpm": v,
              "brain_max_over_tumour": v / tmed[s], "brain_max_over_lines": v / lmed[s],
              "nerve_tpm": float(G.loc["Nerve_Tibial", s]),
              "nerve_over_tumour": float(G.loc["Nerve_Tibial", s]) / tmed[s],
              "nerve_over_lines": float(G.loc["Nerve_Tibial", s]) / lmed[s],
              "lung_tpm": float(G.loc["Lung", s]), "lung_over_tumour": float(G.loc["Lung", s]) / tmed[s],
              "pituitary_tpm": float(G.loc["Pituitary", s]),
              "pituitary_over_tumour": float(G.loc["Pituitary", s]) / tmed[s],
              "cortex_tpm": float(G.loc["Brain_Cortex", s]),
              "cerebellum_tpm": float(G.loc["Brain_Cerebellum", s]),
              "cerebellar_hemisphere_tpm": float(G.loc["Brain_Cerebellar_Hemisphere", s])}
    nonbrain = G.drop(index=brain)[s]
    out[s]["nonbrain_top"] = [[t, float(v)] for t, v in nonbrain.sort_values(ascending=False).head(5).items()]
C, D, S = out["CACNA1A"], out["DLL3"], out["SEZ6"]
out["window_brain"] = C["brain_max_over_tumour"] / D["brain_max_over_tumour"]
out["window_nerve"] = C["nerve_over_tumour"] / D["nerve_over_tumour"]
out["window_brain_lines"] = C["brain_max_over_lines"] / D["brain_max_over_lines"]
out["window_nerve_lines"] = C["nerve_over_lines"] / D["nerve_over_lines"]
out["window_lung"] = C["lung_over_tumour"] / D["lung_over_tumour"]
out["window_pituitary"] = C["pituitary_over_tumour"] / D["pituitary_over_tumour"]
# Same brain region for both genes (cerebellum; and DLL3's own top region) as a region-choice check
out["window_cerebellum_same_region"] = (C["cerebellum_tpm"] / tmed["CACNA1A"]) / (D["cerebellum_tpm"] / tmed["DLL3"])
out["window_cortex_same_region"] = (C["cortex_tpm"] / tmed["CACNA1A"]) / (D["cortex_tpm"] / tmed["DLL3"])
# SEZ6, a brain-expressed SCLC antibody-drug-conjugate target, as a comparator
out["cacna1a_vs_sez6_brain"] = C["brain_max_over_tumour"] / S["brain_max_over_tumour"]
out["cacna1a_vs_sez6_nerve"] = C["nerve_over_tumour"] / S["nerve_over_tumour"]

# Tissues where CACNA1A's window is worse than DLL3's by > 1, and how the tissues rank
w = tab["window_tumour"]
out["n_tissues_window_gt1"] = int((w > 1).sum())
out["n_tissues_window_gt10"] = int((w > 10).sum())
out["tissues_window_gt10"] = sorted(w[w > 10].index.tolist())
wb = w[w.index.str.startswith("Brain")]
out["n_brain_window_lt1"] = int((wb < 1).sum())
out["brain_window_lt1"] = sorted(wb[wb < 1].index.tolist())
out["window_min_tissue"], out["window_min"] = w.idxmin(), float(w.min())
out["window_max_tissue"], out["window_max"] = w.idxmax(), float(w.max())
# Tissues where CACNA1A RNA exceeds its own tumour median (ratio >= 1), and the same for DLL3
out["cacna1a_tissues_ge_tumour"] = sorted(tab.index[tab["CACNA1A_over_tumour"] >= 1].tolist())
out["dll3_tissues_ge_tumour"] = sorted(tab.index[tab["DLL3_over_tumour"] >= 1].tolist())

# Bootstrap over tumours (from step 1): the window depends on the tumour medians through medD / medC.
bc, bd = np.load(RES / "boot_tumour_medians.npy")
fb = (bd / bc) / (tmed["DLL3"] / tmed["CACNA1A"])
for k in ("window_brain", "window_nerve"):
    v = out[k] * fb
    out[f"{k}_lo"], out[f"{k}_hi"] = float(np.percentile(v, 2.5)), float(np.percentile(v, 97.5))
json.dump(out, open(RES / "gtex_summary.json", "w"), indent=1, sort_keys=True)
print(f"brain: CACNA1A {C['brain_max_tissue']} {C['brain_max_tpm']:.2f} ({C['brain_max_over_tumour']:.1f}x), DLL3 "
      f"{D['brain_max_tissue']} {D['brain_max_tpm']:.2f} ({D['brain_max_over_tumour']:.2f}x) -> {out['window_brain']:.1f}x "
      f"[{out['window_brain_lo']:.1f}-{out['window_brain_hi']:.1f}], lines {out['window_brain_lines']:.1f}x")
print(f"nerve: CACNA1A {C['nerve_tpm']:.3f} ({C['nerve_over_tumour']:.3f}), DLL3 {D['nerve_tpm']:.3f} "
      f"({D['nerve_over_tumour']:.4f}) -> {out['window_nerve']:.1f}x [{out['window_nerve_lo']:.1f}-{out['window_nerve_hi']:.1f}],"
      f" lines {out['window_nerve_lines']:.1f}x; lung {out['window_lung']:.2f}x; pituitary {out['window_pituitary']:.2f}x")
print(f"SEZ6 brain/tumour {S['brain_max_over_tumour']:.1f}, nerve/tumour {S['nerve_over_tumour']:.4f}; "
      f"tissues with window > 10: {out['tissues_window_gt10']}")
