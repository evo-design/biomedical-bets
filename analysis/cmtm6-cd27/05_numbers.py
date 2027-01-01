"""Collect every number shown on the page into numbers.json (values unrounded; tools/check_numbers.py compares them
with the web text at the precision shown).

Reads results/orru_effects.tsv (01), the BloodVariome tables (02), results/plasma_effects.tsv (03), and the BioPlex
tables (04).
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
num = {}

# ---- Orru et al. 2020 (Sardinia) ----
o = pd.read_csv(RES / "orru_effects.tsv", sep="\t")
cm = o[o.variant == "rs35574803"].copy()
cal = o[o.variant != "rs35574803"].copy()


def orru(trait, variant="rs35574803"):
    r = o[(o.trait == trait) & (o.variant == variant)]
    assert len(r) == 1, (trait, variant)
    return r.iloc[0]


MEM_GATES = ["CD27 on CD24+ CD27+ B cell", "CD27 on memory B cell", "CD27 on unswitched memory B cell",
             "CD27 on switched memory B cell", "CD27 on IgD+ CD38- unswitched memory B cell",
             "CD27 on IgD- CD38dim B cell", "CD27 on IgD- CD38- B cell", "CD27 on IgD+ CD24+ B cell"]
for key, trait in [("cd24cd27", "CD27 on CD24+ CD27+ B cell"), ("mem", "CD27 on memory B cell"),
                   ("unsw", "CD27 on unswitched memory B cell"), ("sw", "CD27 on switched memory B cell"),
                   ("t", "CD27 on T cell"), ("pb", "CD27 on Plasma Blast-Plasma Cell"),
                   ("pdl1_mono", "PDL-1 on monocyte"), ("cd40_mono", "CD40 on monocytes"),
                   ("dn_prop", "IgD- CD27- B cell %B cell"), ("unsw_prop", "Unswitched memory B cell %B cell"),
                   ("sw_prop", "Switched memory B cell %B cell"), ("mem_prop", "Memory B cell %B cell"),
                   ("unsw_igd_cd38", "CD27 on IgD+ CD38- unswitched memory B cell"),
                   ("cd20neg", "CD27 on CD20- B cell"), ("igdneg_cd38pos", "CD27 on IgD- CD38+ B cell")]:
    r = orru(trait)
    num[f"orru_{key}_beta"] = r.beta
    num[f"orru_{key}_se"] = r.se
    num[f"orru_{key}_p"] = r.p
    num[f"orru_{key}_n"] = int(r.n)
    num[f"orru_{key}_lo"] = r.beta - 1.959964 * r.se
    num[f"orru_{key}_hi"] = r.beta + 1.959964 * r.se
num["orru_ala91_freq"] = orru("CD27 on CD24+ CD27+ B cell").allele_freq
num["orru_n_files"] = int(o.acc.nunique())
num["orru_bgates_n"] = int(((cm.group == "cd27") & (cm.trait != "CD27 on T cell")).sum())
num["bv_cd27_gates_n"] = int(pd.read_csv(RES / "bv_rs35574803_all.tsv", sep="\t").trait.isin(
    ["CD27 in pre-switch memory B", "CD27 in switched memory B", "CD27 in plasmablasts"]).sum())
# the fourth BloodVariome CD27 trait is measured inside the CD27-negative IgD- CD27- (exhausted B) gate
bvx = pd.read_csv(RES / "bv_rs35574803_all.tsv", sep="\t").set_index("trait").loc["CD27 in exhausted B"]
num["bv_cd27_exh_beta"], num["bv_cd27_exh_p"] = float(bvx.beta), float(bvx.p)
four = cm[cm.trait.isin(["CD27 on CD24+ CD27+ B cell", "CD27 on memory B cell", "CD27 on unswitched memory B cell",
                         "CD27 on switched memory B cell"])]
num["orru_four_min"] = four.beta.min()
num["orru_four_max"] = four.beta.max()
mem = cm[cm.trait.isin(MEM_GATES)]
num["orru_memgates_n"] = len(mem)
num["orru_memgates_min"] = mem.beta.min()
num["orru_memgates_max"] = mem.beta.max()
num["orru_memgates_all_p_below_1e4"] = bool((mem.p < 1e-4).all())
num["orru_memgates_max_p"] = mem.p.max()
mem7 = mem[mem.trait != "CD27 on IgD+ CD38- unswitched memory B cell"]   # gates measured in the full cohort
num["orru_memgates7_min"] = mem7.beta.min()
num["orru_memgates7_max"] = mem7.beta.max()
pbg = cm[cm.trait.isin(["CD27 on CD20- B cell", "CD27 on CD20- CD38- B cell", "CD27 on IgD- CD38+ B cell",
                        "CD27 on Plasma Blast-Plasma Cell"])]
num["orru_pbgates_n"] = len(pbg)
num["orru_pbgates_min"] = pbg.beta.min()
num["orru_pbgates_max"] = pbg.beta.max()
cd27 = cm[cm.group == "cd27"]
num["orru_cd27_traits_n"] = len(cd27)
num["orru_cd27_traits_positive"] = int((cd27.beta > 0).sum())
# other markers on B-cell gates (CD19, CD20, CD24, CD38, HLA-DR, BAFF-R, CD25), IgD, CD3 on T cells, proportions
for g in ["bmarker", "igd", "cd3", "prop"]:
    s = cm[cm.group == g]
    num[f"orru_{g}_n"] = len(s)
    num[f"orru_{g}_max_abs"] = s.beta.abs().max()
    num[f"orru_{g}_min_p"] = s.p.min()
memo = cm[(cm.group == "bmarker") & cm.trait.str.contains("memory|CD24\\+ CD27\\+|CD38dim", regex=True)]
num["orru_memgate_markers_n"] = len(memo)
num["orru_memgate_markers_max_abs"] = memo.beta.abs().max()
num["orru_memgate_markers_min_p"] = memo.p.min()
# reference variants (aligned to the BloodVariome effect allele)
for rs, key in [("rs4810485", "cd40"), ("rs25680", "cd27mis"), ("rs1801274", "fcgr2a"), ("rs34101571", "laptm5")]:
    for trait, tk in [("CD27 on switched memory B cell", "sw"), ("CD27 on CD24+ CD27+ B cell", "cd24cd27"),
                      ("CD27 on T cell", "t")]:
        r = orru(trait, rs)
        num[f"orru_{key}_{tk}_beta"] = r.beta
        num[f"orru_{key}_{tk}_p"] = r.p
        num[f"orru_{key}_{tk}_se"] = r.se

# ---- BloodVariome (Sweden) ----
bv = pd.read_csv(RES / "bv_rs35574803_all.tsv", sep="\t")
moved = pd.read_csv(RES / "bv_moved_per_lead.tsv", sep="\t")
ref = pd.read_csv(RES / "bv_reference_cd27.tsv", sep="\t")


def bvt(trait):
    r = bv[bv.trait == trait]
    assert len(r) == 1, trait
    return r.iloc[0]


for key, trait in [("pre", "CD27 in pre-switch memory B"), ("sw", "CD27 in switched memory B"),
                   ("exh", "Exhausted B % of B"), ("pb", "CD27 in plasmablasts"),
                   ("ssc_pre", "SSC in pre-switch memory B")]:
    r = bvt(trait)
    num[f"bv_{key}_beta"] = r.beta
    num[f"bv_{key}_p"] = r.p
num["bv_n_traits"] = int(moved.n_tested.max())
num["bv_n_leads"] = len(moved)
num["bv_cmtm6_moved"] = int(moved.loc[moved.rsid == "rs35574803", "n_moved"].iloc[0])
num["bv_lead_median_moved"] = float(moved.n_moved.median())
num["bv_leads_le3"] = int((moved.n_moved <= 3).sum())
num["bv_leads_le3_pct"] = 100 * num["bv_leads_le3"] / len(moved)
num["bv_lead_max_moved"] = int(moved.n_moved.max())
same = ["CD19 in pre-switch memory B", "CD19 in switched memory B", "CD45 in pre-switch memory B",
        "CD45 in switched memory B", "HLADR in pre-switch memory B", "HLADR in switched memory B",
        "IgD in pre-switch memory B"]
s = bv[bv.trait.isin(same)]
assert len(s) == len(same)
num["bv_same_gate_n"] = len(s)
num["bv_same_gate_max_abs"] = s.beta.abs().max()
num["bv_same_gate_min_p"] = s.p.min()
num["bv_ala91_freq_pct"] = float(ref.loc[ref.rsid == "rs35574803", "eaf_pct"].iloc[0])
for rs, key in [("rs4810485", "cd40"), ("rs25680", "cd27mis"), ("rs1801274", "fcgr2a")]:
    for trait, tk in [("CD27 in switched memory B", "sw"), ("CD27 in pre-switch memory B", "pre")]:
        r = ref[(ref.rsid == rs) & (ref.trait == trait)].iloc[0]
        num[f"bv_{key}_{tk}_beta"] = r.beta
        num[f"bv_{key}_{tk}_p"] = r.p
# SE of the BloodVariome CMTM6 effects, back-calculated from beta and p (two-sided normal)
for key in ["pre", "sw"]:
    z = norm.isf(num[f"bv_{key}_p"] / 2)
    num[f"bv_{key}_se"] = num[f"bv_{key}_beta"] / z
    num[f"bv_{key}_lo"] = num[f"bv_{key}_beta"] - 1.959964 * num[f"bv_{key}_se"]
    num[f"bv_{key}_hi"] = num[f"bv_{key}_beta"] + 1.959964 * num[f"bv_{key}_se"]
# ratios used in the text
num["cd27mis_bv_over_orru_sw"] = num["bv_cd27mis_sw_beta"] / num["orru_cd27mis_sw_beta"]
num["cd40_bv_minus_orru_sw_abs"] = abs(num["bv_cd40_sw_beta"] - num["orru_cd40_sw_beta"])

# ---- UKB-PPP plasma proteins ----
pl = pd.read_csv(RES / "plasma_effects.tsv", sep="\t")
for prot, rs, key in [("CD274", "rs35574803", "pdl1"), ("CD40", "rs35574803", "cd40"), ("CD27", "rs35574803", "cd27"),
                      ("CD58", "rs35574803", "cd58"), ("CD27", "rs4810485", "cd27_cd40var"),
                      ("CD27", "rs25680", "cd27_cd27mis"), ("CD27", "rs34101571", "cd27_laptm5"),
                      ("CD27", "rs1801274", "cd27_fcgr2a")]:
    r = pl[(pl.protein == prot) & (pl.variant == rs)].iloc[0]
    num[f"plasma_{key}_beta"] = r.beta
    num[f"plasma_{key}_se"] = r.se
    num[f"plasma_{key}_p"] = r.p
    num[f"plasma_{key}_lo"] = r.beta - 1.959964 * r.se
    num[f"plasma_{key}_hi"] = r.beta + 1.959964 * r.se
num["plasma_n"] = int(pl.n.max())
num["plasma_ala91_freq_pct"] = 100 * float(pl.loc[pl.variant == "rs35574803", "allele_freq"].iloc[0])

# ---- BioPlex ----
bp = pd.read_csv(RES / "bioplex_cmtm6_partners.tsv", sep="\t")
bg = pd.read_csv(RES / "bioplex_background.tsv", sep="\t").iloc[0]
for g in ["CD27", "CD40", "CD70"]:
    num[f"bioplex_{g.lower()}_pint"] = float(bp[(bp.cell_line == "HCT116") & (bp.partner == g)].pInt.iloc[0])
num["bioplex_cmtm6_partners_hct116"] = int(bg.cmtm6_degree_hct116)
num["bioplex_cmtm6_partners_293t"] = int(bg.n_partners_293t)
num["bioplex_cd27_in_293t"] = bool(((bp.cell_line == "293T") & (bp.partner == "CD27")).any())
num["bioplex_type1_n"] = int(bg.n_type1)
num["bioplex_type1_linked"] = int(bg.n_type1_linked)
num["bioplex_type1_linked_pct"] = 100 * bg.n_type1_linked / bg.n_type1
num["bioplex_tnfrsf_n"] = int(bg.n_tnfrsf_type1)
num["bioplex_tnfrsf_linked"] = int(bg.n_tnfrsf_type1_linked)
num["bioplex_tnfrsf_linked_pct"] = 100 * bg.n_tnfrsf_type1_linked / bg.n_tnfrsf_type1
num["bioplex_hypergeom_p"] = float(bg.hypergeom_p)
num["bioplex_baits_n"] = int(bg.n_baits)

out = {k: (float(v) if isinstance(v, (np.floating, float)) else (int(v) if isinstance(v, (np.integer,)) else v))
       for k, v in sorted(num.items())}
json.dump(out, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(f"numbers.json: {len(out)} values")
for k, v in out.items():
    print(f"  {k}: {v}")
