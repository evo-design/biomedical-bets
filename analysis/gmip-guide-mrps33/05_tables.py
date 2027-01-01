"""Published tables: guide activity at MRPS33, K562 CRISPRi growth phenotypes, DepMap knockout effects, and the
perturbation cluster table of the K562 genome-wide screen.

  - hCRISPRi-v2 activity scores (Horlbeck et al. 2016, eLife supplementary file 1): the MRPS33 guide whose site the
    GMIP guide A seed matches, and its rank among the MRPS33 guides.
  - K562 CRISPRi growth phenotypes (gamma) of the dual-guide library (Replogle et al. 2022, eLife supplementary
    file 2) for the GMIP, MRPS33 and PDLIM2 guide pairs.
  - DepMap 26Q1 Chronos gene effects (CRISPR-Cas9 knockout) for GMIP, MRPS33 and MRPS35.
  - Table S3 of Replogle et al. 2022 (Cell): the perturbation cluster(s) whose members or nearby genes include GMIP.
  - The K562 candidate table of a published seed off-target pipeline (Hartman et al. 2026): rows for GMIP and for the
    PDLIM2 -> MRPS33 event.

Output: results/tables_summary.json
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "gmip-guide-mrps33" / "dl"
R = A / "results"
R.mkdir(exist_ok=True)
S = {}

# ---------------------------------------------------------------- guide activity
h = pd.read_excel(DL / "elife" / "elife-19760-supp1-v2.xlsx", sheet_name="CRISPRi")
h.columns = ["gene", "chrom", "pam_hg19", "strand", "length", "seq", "activity"]
mr = h[h.gene == "MRPS33"].copy()
mr["seq20"] = mr.seq.str.upper().str[-20:]
site = mr[mr.seq20 == "GCGAGCTTGGAGCCGGGTAG"]
if len(site) != 1:
    raise SystemExit(f"MRPS33 guide GCGAGCTTGGAGCCGGGTAG: {len(site)} rows")
S["mrps33_site_guide_activity"] = float(site.activity.iloc[0])
S["mrps33_site_guide_rank"] = int((mr.activity > site.activity.iloc[0]).sum()) + 1
S["mrps33_guides_scored"] = int(len(mr))

# ---------------------------------------------------------------- K562 CRISPRi growth (gamma, two replicates)
g = pd.read_csv(DL / "elife" / "elife-81856-supp2-v2.csv")
growth = {}
for gene in ["GMIP", "MRPS33", "PDLIM2"]:
    for r in g[g.gene == gene].sort_values("sgID").itertuples():
        growth[r.sgID] = dict(gene=gene, dual_rep1=float(r.dual_rep1_gamma), dual_rep2=float(r.dual_rep2_gamma),
                              dual_mean=float(np.mean([r.dual_rep1_gamma, r.dual_rep2_gamma])))
S["growth"] = growth
dm = g[["dual_rep1_gamma", "dual_rep2_gamma"]].mean(axis=1)
gmip_dual = g.loc[g.gene == "GMIP", ["dual_rep1_gamma", "dual_rep2_gamma"]].mean(axis=1).iloc[0]
S["growth_frac_pairs_below_GMIP"] = float((dm < gmip_dual).mean())
S["growth_n_pairs"] = int(dm.notna().sum())

# ---------------------------------------------------------------- DepMap 26Q1 knockout
d = pd.read_csv(DL / "depmap_26q1" / "CRISPRGeneEffect_26Q1.csv", index_col=0,
                usecols=lambda c: c == "" or c.startswith("Unnamed") or c.split(" (")[0] in {"GMIP", "MRPS33", "MRPS35"})
d.columns = [c.split(" (")[0] for c in d.columns]
for gene in ["GMIP", "MRPS33", "MRPS35"]:
    s = d[gene].dropna()
    S[f"depmap_{gene}_mean"] = float(s.mean())
    S[f"depmap_{gene}_n"] = int(len(s))
    S[f"depmap_{gene}_frac_lt_-0.5"] = float((s < -0.5).mean())

# ---------------------------------------------------------------- perturbation clusters (Table S3)
c = pd.read_excel(DL / "replogle_cell" / "mmc3.xlsx", sheet_name="perturbation clusters")
c = c.rename(columns={"Unnamed: 0": "cluster"})
hits = []
for r in c.itertuples():
    mem = set(str(r.members).split(",")) if pd.notna(r.members) else set()
    near = set(str(r.nearby_genes).split(",")) if pd.notna(r.nearby_genes) else set()
    if "GMIP" in mem | near:
        hits.append(dict(cluster=int(r.cluster), in_members="GMIP" in mem, in_nearby="GMIP" in near,
                         best_description=str(r.best_description), manual_annotation=str(r.manual_annotation),
                         n_members=len(mem), n_nearby=len(near), notes=str(r.Notes),
                         mrps_in_cluster=sorted(x for x in mem | near if x.startswith("MRPS")),
                         n_mrps_in_cluster=sum(x.startswith("MRPS") for x in mem | near)))
S["table_s3_gmip"] = hits
S["table_s3_n_clusters"] = int(len(c))
S["table_s3_notes_nonempty"] = [[int(r.cluster), str(r.Notes)] for r in c.itertuples() if pd.notna(r.Notes)]
# ---------------------------------------------------------------- published seed off-target candidates (K562)
hc = pd.read_csv(DL / "hartman" / "replogle_k562_2kb_filt_no_lfc_cutoff_off_target_candidates.csv.gz", low_memory=False)
S["published_rows"] = int(len(hc))
S["published_rows_gmip"] = int((hc.gene == "GMIP").sum())
pm = hc[(hc.gene == "PDLIM2") & (hc.offtarget_gene == "MRPS33")]
S["published_pdlim2_mrps33"] = [dict(guide_id=r.guide_id, seed=r.seed, seed_match_len=int(r.seed_match_len),
                                     offtarget_log2fc=float(r.offtarget_log2fc)) for r in pm.itertuples()]
(R / "tables_summary.json").write_text(json.dumps(S, indent=1) + "\n")
print(json.dumps(S, indent=1))
