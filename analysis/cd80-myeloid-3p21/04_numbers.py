"""Collect every number shown on the page into numbers.json (values unrounded; tools/check_numbers.py compares them
with the web text at the precision shown).

Reads results/orru_traits.tsv and results/orru_antibodies.tsv (00_orru_traits.py), results/orru_effects.tsv (01), the
BloodVariome, eQTLGen, and plasma tables (02), and results/ot_monocyte_sets.tsv (03).
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
Z = 1.959964
num = {}

# ---- Orru et al. 2020: every myeloid surface-level trait (00_orru_traits.py) ----
o = pd.read_csv(RES / "orru_effects.tsv", sep="\t")
tr = pd.read_csv(RES / "orru_traits.tsv", sep="\t")
if set(tr.acc) != set(o.acc):
    raise RuntimeError("orru_effects.tsv and orru_traits.tsv list different traits")


def orru(acc, trait):
    r = o[o.acc == acc]
    assert len(r) == 1 and r.iloc[0].trait == trait, (acc, trait, r.trait.tolist())
    return r.iloc[0]


KEYS = {"mono": ("GCST90002039", "CD80 on monocyte"), "mdc62": ("GCST90002036", "CD80 on CD62L+ myeloid DC"),
        "mdc": ("GCST90002035", "CD80 on myeloid DC"), "pdc": ("GCST90002037", "CD80 on plasmacytoid DC"),
        "pdc62": ("GCST90002038", "CD80 on CD62L+ plasmacytoid DC"), "gran": ("GCST90002040", "CD80 on granulocyte"),
        "cd86_mono": ("GCST90001905", "CD86 on monocyte"), "cd86_mdc": ("GCST90001903", "CD86 on myeloid DC"),
        "cd86_mdc62": ("GCST90001904", "CD86 on CD62L+ myeloid DC"),
        "cd86_gran": ("GCST90001906", "CD86 on granulocyte"), "hladr_mono": ("GCST90002010", "HLA DR on monocyte"),
        "cd40_mono": ("GCST90001985", "CD40 on monocytes"), "pdl1_mono": ("GCST90002002", "PDL-1 on monocyte"),
        "cd14": ("GCST90001986", "CD14 on CD14+ CD16- monocyte"), "cd64_mono": ("GCST90002006", "CD64 on monocyte"),
        "cd11c_mono": ("GCST90002089", "CD11c on monocyte"), "cd33_mono": ("GCST90001946", "CD33 on CD14+ monocyte"),
        "cd11b_mono": ("GCST90002091", "CD11b on CD14+ monocyte"), "cd39_mono": ("GCST90002034", "CD39 on monocyte"),
        "cd39_gran": ("GCST90002033", "CD39 on granulocyte")}
for k, (acc, t) in KEYS.items():
    r = orru(acc, t)
    for f in ("beta", "se", "p", "z"):
        num[f"orru_{k}_{f}"] = float(r[f])
    num[f"orru_{k}_n"] = int(r.n)
    num[f"orru_{k}_lo"] = r.beta - Z * r.se
    num[f"orru_{k}_hi"] = r.beta + Z * r.se
num["orru_c_freq"] = float(orru(*KEYS["mono"]).allele_freq)
num["orru_c_freq_pct"] = 100 * num["orru_c_freq"]
num["orru_t_freq_pct"] = 100 - num["orru_c_freq_pct"]
num["orru_n_max"] = int(o.n.max())

# the trait set and how the study classes it
num["set_n"] = len(o)
num["set_n_class_myeloid"] = int((tr.lineage == "M").sum())
num["set_n_class_both"] = int((tr.lineage == "BOTH").sum())
num["set_n_pdc"] = int((tr.cells == "pdc").sum())
assert num["set_n_class_myeloid"] + num["set_n_class_both"] + num["set_n_pdc"] == num["set_n"]
num["set_n_markers"] = int(tr.marker.nunique())
for c in ("mono", "mdc", "pdc", "dc", "gran", "other"):
    num[f"set_n_cells_{c}"] = int((tr.cells == c).sum())
num["set_n_cd80"] = int((o.marker == "CD80").sum())
num["set_n_cd86"] = int((o.marker == "CD86").sum())
num["set_n_noncd80"] = int((o.marker != "CD80").sum())
num["set_n_other_markers"] = int((~o.marker.isin(["CD80", "CD86"])).sum())

# threshold 0.05 / number of traits
num["set_bonf"] = 0.05 / len(o)
below = o[o.p < num["set_bonf"]]
num["set_n_below"] = len(below)
assert set(below.acc) == {KEYS[k][0] for k in ("mono", "mdc62", "mdc")}, below.trait.tolist()
rest = o[~o.acc.isin(below.acc)]
num["set_rest_n"] = len(rest)
num["set_rest_maxabsz"] = float(rest.z.abs().max())
non = o[o.marker != "CD80"].sort_values(["p", "acc"])
assert non.iloc[0].acc == KEYS["cd39_gran"][0], non.iloc[0].trait
num["set_noncd80_min_p"] = float(non.p.iloc[0])
num["set_noncd80_n_p05"] = int((non.p < 0.05).sum())
num["set_noncd80_expected_p05"] = 0.05 * len(non)
num["set_cd86_maxabsz"] = float(o[o.marker == "CD86"].z.abs().max())
num["set_other_markers_maxabsz"] = float(o[~o.marker.isin(["CD80", "CD86"])].z.abs().max())
num["mono_mdc_ratio"] = num["orru_mono_beta"] / num["orru_mdc_beta"]

# antibody dyes (Table 1A): CD80 in the dendritic-cell panel and CD40 in the monocyte panel carry the same dye
ab = pd.read_csv(RES / "orru_antibodies.tsv", sep="\t")
cd80_ab = ab[(ab.panel == "cDCs") & (ab.antibody == "CD80")]
cd40_ab = ab[(ab.panel == "Monocyte") & (ab.antibody == "CD40")]
assert len(cd80_ab) == 1 and len(cd40_ab) == 1
assert cd80_ab.fluorochrome.iloc[0] == cd40_ab.fluorochrome.iloc[0] == "APC-H7", (cd80_ab, cd40_ab)
num["orru_cd80_cd40_same_dye"] = 1

# ---- BloodVariome ----
bv = pd.read_csv(RES / "bv_rs758800_all.tsv", sep="\t")
mv = pd.read_csv(RES / "bv_moved_per_lead.tsv", sep="\t")
moved = bv[bv.p < 5e-5]
num["bv_n_traits"] = len(bv)
num["bv_n_moved"] = len(moved)
num["bv_moved_all_cd25_hladr"] = int(moved.trait.str.startswith("CD25 in").all() and moved.trait.str.contains("HLADR").all())
assert num["bv_moved_all_cd25_hladr"] == 1
num["bv_top_beta"] = float(moved.beta_C.iloc[0])
num["bv_top_p"] = float(moved.p.iloc[0])
num["bv_moved_min_beta"] = float(moved.beta_C.min())
num["bv_moved_max_beta"] = float(moved.beta_C.max())
num["bv_c_freq_pct"] = float(bv.eaf_C_pct.iloc[0])
num["bv_n_leads"] = len(mv)
num["bv_median_moved"] = float(np.median(mv.n_moved))
num["bv_threshold"] = 5e-5
num["bv_cd80_antibody_rows"] = len(pd.read_csv(RES / "bv_cd80_antibodies.tsv", sep="\t"))

# ---- eQTLGen (z for C) ----
e = pd.read_csv(RES / "eqtlgen_rs758800.tsv", sep="\t")
for g in ("STAB1", "ITIH4", "NT5DC2", "GLYCTK", "SMIM4", "TMEM110", "TNNC1", "NISCH", "TLR9"):
    r = e[e.GeneSymbol == g]
    assert len(r) == 1, g
    num[f"eqtl_{g.lower()}_z"] = float(r.z_C.iloc[0])
num["eqtl_stab1_n"] = int(e[e.GeneSymbol == "STAB1"].NrSamples.iloc[0])
num["eqtl_n_genes"] = len(e)

# ---- plasma CD80 ----
pl = pd.read_csv(RES / "plasma_cd80.tsv", sep="\t").iloc[0]
for f in ("beta", "se", "z", "p", "allele_freq"):
    num[f"plasma_cd80_{f}"] = float(pl[f])
num["plasma_cd80_n"] = int(pl.n)
num["plasma_cd80_lo"] = pl.beta - Z * pl.se
num["plasma_cd80_hi"] = pl.beta + Z * pl.se

# ---- Open Targets monocyte fine-mapping ----
ot = pd.read_csv(RES / "ot_monocyte_sets.tsv", sep="\t")
for g, k in (("STAB1", "stab1"), ("NT5DC2", "nt5dc2")):
    lead = ot[(ot.gene == g) & ot.rs758800_lead]
    assert len(lead) == 1, g
    num[f"ot_{k}_lead_pip"] = float(lead.posteriorProbability.iloc[0])
    num[f"ot_{k}_lead_beta"] = float(lead.reportedBeta.iloc[0])
    num[f"ot_{k}_lead_n"] = int(lead.nSamples.iloc[0])
    other = ot[(ot.gene == g) & ~ot.rs758800_lead]
    num[f"ot_{k}_other_n"] = len(other)
    num[f"ot_{k}_other_max_pip"] = float(other.posteriorProbability.max())
num["ot_mono_sets_n"] = len(ot)
num["ot_other_sets_n"] = int((~ot.rs758800_lead).sum())
num["ot_other_max_pip"] = float(ot[~ot.rs758800_lead].posteriorProbability.max())
num["ot_other_max_n"] = int(ot[~ot.rs758800_lead].nSamples.max())
num["ot_fairfax_n"] = int(ot[ot.projectId == "Fairfax_2014"].nSamples.iloc[0])
# both rs758800-led sets: lower PIP rounded down to two decimals (the "above 0.99" bound in the summary)
num["ot_lead_pip_min_floor2"] = float(np.floor(min(num["ot_stab1_lead_pip"], num["ot_nt5dc2_lead_pip"]) * 100) / 100)

json.dump(num, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(f"numbers.json: {len(num)} values")
for k in sorted(num):
    if not k.endswith(("_lo", "_hi")):
        print(k, num[k])
