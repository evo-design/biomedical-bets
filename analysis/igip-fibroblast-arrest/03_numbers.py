"""Collect every number shown on the page into numbers.json (values computed from results/).

    python3 analysis/igip-fibroblast-arrest/03_numbers.py
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

A = Path(__file__).resolve().parent
R = A / "results"


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating, float)):
        x = float(x)
        return int(x) if x.is_integer() and abs(x) < 1e15 else float(f"{x:.6g}")
    return x


rc = pd.read_csv(R / "rna_contrasts.tsv", sep="\t")
fs = rc[rc.cls == "fib_sen"]
key = lambda r: f"{r.dataset} {r.contrast}"
held = fs[fs.dataset.isin(["GSE56293", "GSE61130", "GSE19018"])]
g = lambda ds, c: rc[(rc.dataset == ds) & (rc.contrast == c)].iloc[0]
arrest = rc[rc.cls.isin(["fib_sen", "quiescence"])]
rho, p = spearmanr(arrest.IGIP, arrest.MKI67)
out = {"rna": {
    "fib_contrasts": len(fs), "datasets": int(fs.dataset.nunique()),
    "fib_positive": int((fs.IGIP > 0).sum()),
    "fib_min": float(fs.IGIP.min()), "fib_max": float(fs.IGIP.max()), "fib_median": float(fs.IGIP.median()),
    "gse130727_fib_min": float(fs[fs.dataset == "GSE130727"].IGIP.min()),
    "gse130727_fib_max": float(fs[fs.dataset == "GSE130727"].IGIP.max()),
    "gse63577_min": float(fs[fs.dataset == "GSE63577"].IGIP.min()),
    "gse63577_max": float(fs[fs.dataset == "GSE63577"].IGIP.max()),
    "heldout": {r.dataset: r.IGIP for r in held.itertuples()},
    "contrasts": {key(r): {"IGIP": r.IGIP, "MKI67": r.MKI67, "CDKN1A": r.CDKN1A, "n_ctrl": r.n_ctrl,
                           "n_case": r.n_case} for r in rc.itertuples()},
    "endothelial": {r.contrast: r.IGIP for r in rc[rc.cls == "endo_sen"].itertuples()},
    "arrest_contrasts": len(arrest), "igip_vs_mki67_spearman": rho, "igip_vs_mki67_p": p,
}}
lf = {k: g("GSE268487", c).IGIP for k, c in [("q_vs_p", "LF1 quiescent vs proliferating"),
                                              ("s_vs_q", "LF1 replicative vs quiescent"),
                                              ("s_vs_p", "LF1 replicative vs proliferating")]}
lf["quiescence_share_pct"] = 100 * lf["q_vs_p"] / lf["s_vs_p"]
out["lf1"] = lf
out["imr90_ribo"] = {k.replace(" ", "_"): g("GSE227766", f"IMR-90 {k}").IGIP for k in
                     ["RNA irradiated vs quiescent", "RNA etoposide vs quiescent", "RNA quiescent vs cycling",
                      "Ribo irradiated vs quiescent", "Ribo etoposide vs quiescent", "Ribo quiescent vs cycling"]}
out["old_nonsenescent"] = g("GSE19018", "IMR-90 old non-senescent (3% oxygen)").IGIP
# GSE19018: each probe's own contrast (the gene value above is the mean of the probes)
gp = pd.read_csv(R / "gse19018_probes.tsv", sep="\t")
out["gse19018_probes"] = {}
for gn in ("IGIP", "MKI67"):
    s_ = gp[(gp.gene == gn) & (gp.contrast == "IMR-90 replicative")]
    o_ = gp[(gp.gene == gn) & (gp.contrast == "IMR-90 old non-senescent (3% oxygen)")]
    out["gse19018_probes"][gn] = {"n_probes": len(s_), "senescent": {r.probe: r.change for r in s_.itertuples()},
                                  "old_nonsenescent": {r.probe: r.change for r in o_.itertuples()},
                                  "senescent_min": float(s_.change.min()), "senescent_max": float(s_.change.max())}

fc = pd.read_csv(R / "footprint_counts.tsv", sep="\t")
rib, rna = fc[fc.assay == "Ribo"], fc[fc.assay == "RNA"]
out["footprint_reads"] = {"ribo_min": int(rib.IGIP.min()), "ribo_max": int(rib.IGIP.max()),
                          "rna_min": int(rna.IGIP.min()), "rna_max": int(rna.IGIP.max()),
                          "ribo_libraries": len(rib), "rna_libraries": len(rna),
                          "ribo_total_min_million": float(rib.total_gene_reads.min() / 1e6),
                          "ribo_total_max_million": float(rib.total_gene_reads.max() / 1e6)}

st = pd.read_csv(R / "imr90_stages.tsv", sep="\t")
out["imr90_stages"] = {"fpkm": {int(r.stage): r.mean_fpkm for r in st.itertuples()},
                       "log2_change_4v1": float(st.log2_change_vs_stage1.iloc[-1]),
                       "n_per_stage": int(st.n.iloc[0]),
                       "published_log2fc_4v1": float(st.published_log2fc_4v1.iloc[0]),
                       "published_bh_p_4v1": float(st.published_bh_p_4v1.iloc[0])}

pr = pd.read_csv(R / "proteome_presence.tsv", sep="\t")
out["proteomes"] = {"igip_rows": int(pr.igip_rows.sum()),
                    "imr90_equal_cell_rows": int(pr[pr.sheet == "Proteome_equal_cell_number"].rows.iloc[0]),
                    "imr90_total_protein_rows": int(pr[pr.sheet == "Proteome_data"].rows.iloc[0]),
                    "donor_annotation_rows": int(pr[pr.sheet == "Age Beta & Annotation"].rows.iloc[0])}

dr = pd.read_csv(R / "donor_rna.tsv", sep="\t").iloc[0]
out["donor"] = {"slope": dr.value, "lo": dr.lo, "hi": dr.hi, "p": dr.p, "n": int(dr.n), "age_min": int(dr.age_min),
                "age_max": int(dr.age_max), "median_counts": dr.median_counts, "median_cpm": dr.median_cpm}

gt = pd.read_csv(R / "gtex.tsv", sep="\t")
fib = gt[gt.tissue == "Cells - Cultured fibroblasts"].iloc[0]
out["gtex"] = {"tissues": len(gt), "top_tissue": gt.tissue.iloc[0], "top_tpm": gt.median_tpm.iloc[0],
               "fibroblast_tpm": fib.median_tpm, "fibroblast_rank": int(fib["rank"]),
               "tibial_nerve_tpm": float(gt[gt.tissue == "Nerve - Tibial"].median_tpm.iloc[0]),
               "top5": {r.tissue: r.median_tpm for r in gt.head(5).itertuples()}}

an = pd.read_csv(R / "annotation.tsv", sep="\t")
a = {f"{r.source} {r.field}": r.value for r in an.itertuples()}
out["annotation"] = {"uniprot_length_aa": int(a["UniProt length (amino acids)"]),
                     "uniprot_existence": a["UniProt protein existence"],
                     "uniprot_function": a["UniProt function"], "uniprot_function_evidence": a["UniProt function evidence"],
                     "hpa_evidence": a["HPA evidence"], "hpa_secretome": a["HPA secretome location"]}
json.dump(clean(out), open(A / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(clean({k: v for k, v in out.items() if k != "rna"}), indent=1, sort_keys=True))
print(json.dumps(clean({k: v for k, v in out["rna"].items() if k != "contrasts"}), indent=1, sort_keys=True))
