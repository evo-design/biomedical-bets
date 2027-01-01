#!/usr/bin/env python3
"""Step 4: collect every number shown on the page into numbers.json (values as computed; rounding happens in the text)."""
import json

import pandas as pd

from common import HERE, RES, write_json

num = {}
T = pd.read_csv(RES / "lof_targets.tsv", sep="\t")
for r in T.itertuples():
    g = r.gene
    num[f"burden_{g}_OR"] = r.OR
    num[f"burden_{g}_beta"] = r.BETA
    num[f"burden_{g}_log10p"] = r.LOG10P
    num[f"burden_{g}_p"] = 10 ** (-r.LOG10P)
    num[f"burden_{g}_af"] = r.A1FREQ
    num[f"burden_{g}_af_pct"] = 100 * r.A1FREQ
    num[f"burden_{g}_carrier_frac"] = 2 * r.A1FREQ * (1 - r.A1FREQ)   # heterozygous carriers (Hardy-Weinberg)
    num[f"burden_{g}_N"] = r.N
    num[f"burden_{g}_z"] = r.z
num["burden_n_endpoints"] = int(T.n_endpoints.iloc[0])
M = pd.read_csv(RES / "lof_masks.tsv", sep="\t")
for r in M.itertuples():
    num[f"mask_{r.gene}_n_variants"] = r.n_variants
num["masks_all_single_variant"] = bool((M.n_variants == 1).all())
L = pd.read_csv(RES / "lof_rows.tsv", sep="\t")
for g, ep in (("C2", "G6_MS"), ("C2", "T1D_EARLY"), ("PLEKHH2", "K11_CHOLECYSTECTOMY"), ("VARS1", "L12_PSORIASIS")):
    r = L[(L.gene == g) & (L.PHENO == ep)].iloc[0]
    num[f"burden_{g}_{ep}_OR"] = r.OR
    num[f"burden_{g}_{ep}_log10p"] = r.LOG10P
    num[f"burden_{g}_{ep}_p"] = 10 ** (-r.LOG10P)
MC = pd.read_csv(RES / "manifest_counts.tsv", sep="\t")
for r in MC.itertuples():
    num[f"cases_{r.phenocode}"] = r.num_cases
    num[f"controls_{r.phenocode}"] = r.num_controls
for f in ("numbers_01.json", "numbers_02.json", "numbers_03.json"):
    num.update(json.loads((RES / f).read_text()))
# derived values used in the text
num["C2_reverse_expected_dr15_absz"] = abs(num["C2_named_6_32445274_A_G_r2"] ** 0.5 * num["C2_z_L"])
num["C2_dr15_expected_L_absz"] = num["C2_named_6_32445274_A_G_r2"] ** 0.5 * abs(num["C2_named_6_32445274_A_G_z"])
G = pd.read_csv(RES / "genes.tsv", sep="\t", dtype={"chrom": str}).set_index("gene")
num["DHPS_to_LDLR_mb"] = (12676016 - G.loc["LDLR", "start"]) / 1e6
num["DHPS_to_HOOK2_variant_kb"] = (12775554 - 12676016) / 1e3          # HOOK2 variant 19:12775554:G:C
num["susie_PLEKHH2_pip_x1e11"] = num["susie_PLEKHH2_pip"] * 1e11
# gallstone credible-set tops inside the ABCG5 or ABCG8 gene body (GENCODE v44), and the distance of any outside them
CS = pd.read_csv(RES / "susie_cholelith_cs.tsv", sep="\t")
CS = CS[CS.region == num["susie_region"]]
spans = [(G.loc[g, "start"], G.loc[g, "end"]) for g in ("ABCG5", "ABCG8")]
dist = CS.position.map(lambda x: min(0 if a <= x <= b else min(abs(x - a), abs(x - b)) for a, b in spans))
num["susie_n_cs_top_in_abcg5_8_genes"] = int((dist == 0).sum())
num["susie_cs_top_outside_genes_n"] = int((dist > 0).sum())
num["susie_cs_top_outside_genes_max_kb"] = float(dist.max() / 1e3)
# stricter fine-mapping rule (also require r2 >= 0.1 with a credible-set top): r2 of the PLEKHH2 variant with each top,
# from the LD server partners (r2 >= 0.01); a top absent from the partner list has r2 below 0.01
P = pd.read_csv(RES / "conditional_all_PLEKHH2.tsv", sep="\t")
if P.v.duplicated().any():
    raise RuntimeError("duplicate LD partners in conditional_all_PLEKHH2.tsv")
r2_top = CS.v.map(P.set_index("v").r2)
num["susie_PLEKHH2_n_cs_top_r2_ge_0.01"] = int(r2_top.notna().sum())
num["susie_PLEKHH2_max_r2_cs_top"] = float(r2_top.max())
num["susie_PLEKHH2_n_cs_top_r2_ge_0.1"] = int((r2_top >= 0.1).sum())
# rs55726838 (2:43844649:G:A), the rare ABCG8 variant linked to the PLEKHH2 variant: its own PIP and credible set
W = pd.read_csv(RES / "susie_cholelith_window.tsv", sep="\t")
w = W[W.v == "2:43844649:G:A"]
if len(w) != 1:
    raise RuntimeError(f"rs55726838 in the SuSiE window: {len(w)} rows")
num["susie_rs55726838_pip"] = float(w.prob.iloc[0])
num["susie_rs55726838_pip_x1e10"] = float(w.prob.iloc[0]) * 1e10
num["susie_rs55726838_cs"] = int(w.cs.iloc[0])
# Genebass SKAT-O P (a test that allows variant effects in either direction), next to the burden P
GB = pd.read_csv(RES / "genebass.tsv", sep="\t")
for r in GB.itertuples():
    num[f"genebass_{r.gene}_p_skato"] = float(r.p_skato)
write_json(num, HERE / "numbers.json")
print(f"numbers.json: {len(num)} values")
