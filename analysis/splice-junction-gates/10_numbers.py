#!/usr/bin/env python3
"""Merge the per-step results into numbers.json (every number quoted in the web text), adding rounded and derived
values. Reads only results/."""
import json
import math

import pandas as pd
from sjg import HERE, RES

num = {}
pw = pd.read_csv(RES / "power_summary.tsv", sep="\t")


def row(target, host):
    r = pw[(pw.target == target) & (pw.host == host)].iloc[0]
    return {k: (v.item() if hasattr(v, "item") else v) for k, v in r.items() if k not in ("target", "host")}


num["tcga_gtex"] = {"RAC1_nj": row("RAC1_nj", "e5e6"), "RAC1_nj_host_e4e5": row("RAC1_nj", "e4e5"),
                    "TPM1_nj": row("TPM1_nj", "e2e3"), "SEPTIN9_nj": row("SEPTIN9_nj", "e9e10"),
                    "EGFRvIII": row("EGFRvIII", "e1e2"), "d16HER2": row("d16HER2", "inc")}
sens = pd.read_csv(RES / "power_sensitivity.tsv", sep="\t")
loo = pd.read_csv(RES / "power_leave_one_type_out.tsv", sep="\t")
s = sens[sens.target == "RAC1_nj"]
num["tcga_gtex"]["RAC1_nj_sensitivity_oe_max"] = float(s.gtex_oe.max())
num["tcga_gtex"]["RAC1_nj_sensitivity_oe_hi_max"] = float(s.gtex_oe_hi.max())
num["tcga_gtex"]["RAC1_nj_sensitivity_settings"] = int(len(s))
num["tcga_gtex"]["RAC1_nj_sensitivity_expected_min"] = float(s.gtex_expected.min())
# at the observed tumour share (every read threshold and power setting), and at a quarter of it, per read threshold
full = s[s.share_scale == 1.0]
num["tcga_gtex"]["RAC1_nj_sensitivity_full_share_oe_max"] = float(full.gtex_oe.max())
num["tcga_gtex"]["RAC1_nj_sensitivity_full_share_expected_min"] = float(full.gtex_expected.min())
num["tcga_gtex"]["RAC1_nj_sensitivity_quarter_share"] = {
    f"k{int(k)}": dict(oe=float(x.gtex_oe.iloc[0]), oe_hi=float(x.gtex_oe_hi.iloc[0]),
                       expected=float(x.gtex_expected.iloc[0]), obs=int(x.gtex_obs.iloc[0]))
    for k, x in s[(s.share_scale == 0.25) & (s.power == 0.9)].groupby("min_reads")}
l_ = loo[loo.target == "RAC1_nj"]
num["tcga_gtex"]["RAC1_nj_loo_oe_range"] = [float(l_.gtex_oe.min()), float(l_.gtex_oe.max())]
bt = pd.read_csv(RES / "tcga_by_type.tsv", sep="\t")
b = bt[(bt.target == "RAC1_nj")]
num["tcga_gtex"]["RAC1_nj_types_with_positive"] = int((b.pos_any > 0).sum())
num["tcga_gtex"]["RAC1_nj_types_total"] = int(len(b))
wp = b[b.n_wp >= 10].set_index("type")
num["tcga_gtex"]["RAC1_nj_wp_types"] = {t: dict(n_wp=int(r.n_wp), pos_wp=int(r.pos_wp), prev_wp=float(r.prev_wp))
                                        for t, r in wp.iterrows()}
num["tcga_gtex"]["RAC1_nj_by_type"] = {r.type: dict(n=int(r.n), pos_any=int(r.pos_any), pooled=float(r.pooled))
                                       for _, r in b.iterrows()}
for name in ["structure", "sra", "models", "purity", "oe_prev", "gtex_donors"]:
    num[name] = json.load(open(RES / f"numbers_{name}.json"))
cat = pd.read_csv(RES / "sra_categories.tsv", sep="\t")
num["sra"]["categories"] = {f"{r.target}|{r.label}": {k: (v.item() if hasattr(v, "item") else v)
                                                      for k, v in r.items() if k not in ("target", "label")}
                            for _, r in cat.iterrows()}
org = pd.read_csv(RES / "rac1_organ_matched.tsv", sep="\t")
num["organs"] = {r.tumour: {k: (v.item() if hasattr(v, "item") else v) for k, v in r.items() if k != "tumour"}
                 for _, r in org.iterrows()}
ps = pd.read_csv(RES / "rac1_pseudogene_identity.tsv", sep="\t")
num["pseudogene"] = {f"{r.junction}_{r.half_length}": int(r.min_mismatches) for _, r in ps.iterrows()}

# ---------------------------------------------------------------- derived display values
R = num["tcga_gtex"]["RAC1_nj"]
st = num["structure"]
sr = num["sra"]
cats = sr["categories"]
d = {}
d["tumour_pos_pct"] = R["tcga_tumour_pos"] / R["tcga_tumour_n"]
d["gtex_pos_pct"] = R["gtex_pos"] / R["gtex_n"]
d["s_T_pct"] = R["s_T"]
d["gtex_over_tumour_pooled_pct"] = R["gtex_over_tcga_pooled"]
d["gtex_over_tumour_pooled_ci_pct"] = [R["ratio_lo"], R["ratio_hi"]]
d["tumour_over_gtex_fold"] = 1 / R["gtex_over_tcga_pooled"]
d["eso_rac1b_over_tumour_type"] = num["organs"]["ESCA"]["rac1b_normal"] / num["organs"]["ESCA"]["rac1b_tumour"]
d["eso_nj_fold_lower"] = num["organs"]["ESCA"]["nj_ratio"]
d["eso_nj_per_3b_fold_lower"] = 1 / st["hi3b_over_tumour_nj_per_3b"]
d["gtex_nj_per_3b_fold_lower"] = 1 / st["gtex_over_tumour_nj_per_3b"]
carc = [v for k, v in num["organs"].items() if k != "GBM"]
d["organs_nj_ge8"] = sum(1 for v in carc if v["nj_ratio"] >= 8)
d["organs_nj_lo_gt1"] = sum(1 for v in carc if v["nj_lo"] > 1)
d["ccle_solid_pos_pct"] = sr["ccle_solid_nonCNS_pos"] / sr["ccle_solid_nonCNS_lines"]
d["ccle_wp_pct"] = sr["ccle_pos_wp"] / sr["ccle_n_wp"]
d["ccle_over_tumour_pooled"] = sr["ccle_pooled_share"] / R["tcga_tumour_pooled"]
for lab in ["primary_noncancer", "inflamed_gut", "fetal", "primary_culture", "immune", "placenta", "cell_line"]:
    c = cats[f"RAC1_nj|{lab}"]
    d[f"{lab}_over_tumour_pooled"] = c["pooled"] / R["tcga_tumour_pooled"]
# the top-level SRA labels cancer (which includes ccle), cell_line and primary_noncancer are mutually exclusive
d["sra_runs_total"] = int(sum(cats[f"RAC1_nj|{lab}"]["runs"] for lab in ("cancer", "cell_line", "primary_noncancer")))
d["inflamed_gut_over_coad_pooled"] = cats["RAC1_nj|inflamed_gut"]["pooled"] / num["organs"]["COAD"]["nj_tumour"]
d["pairing_tumour_pct"] = st["tumour_pairing"]
d["pairing_gtex_pct"] = st["gtex_pairing"]
stu = pd.read_csv(RES / "sra_studies.tsv", sep="\t")
# non-cancer primary studies with >= 10 positives expected at the tumour share: the highest observed / expected
prim = stu[(stu.target == "RAC1_nj") & ~stu.cancer & ~stu.cell_line & (stu.expected >= 10)]
d["rac1_primary_studies_n"] = int(len(prim))
d["rac1_primary_study_max_oe"] = float(prim.oe.max())
d["rac1_primary_study_max_oe_study"] = str(prim.loc[prim.oe.idxmax(), "study"])
for lab in ["primary_noncancer", "inflamed_gut", "cell_line", "ccle"]:
    d[f"{lab}_oe_over_tumour_oe"] = cats[f"RAC1_nj|{lab}"]["oe"] / R["tcga_tumour_oe"]
d["gtex_oe_over_tumour_oe"] = R["gtex_oe"] / R["tcga_tumour_oe"]
sep = stu[(stu.target == "SEPTIN9_nj") & ~stu.cancer & ~stu.cell_line]
sT9 = num["tcga_gtex"]["SEPTIN9_nj"]["s_T"]
d["septin9_k1_studies"] = int(((sep.prev_wp >= 0.5) & (sep.median_share_wp >= sT9 / 3)).sum())
d["purity_high_over_low_share"] = num["purity"]["purity_high_over_low_share"]
d["tpm1_nj_pos_without_entry_pct"] = st["tpm1_tcga_nj_pos_without_entry"] / st["tpm1_tcga_nj_pos"]
# "at or above" bounds on the page are floors at two decimals
mo = num["models"]
d["cassette_canon_min_spliceai_floor2"] = math.floor(mo["rac1_cassette_canon_min_spliceai"] * 100) / 100
d["cassette_canon_min_pangolin_floor2"] = math.floor(mo["rac1_cassette_canon_min_pangolin"] * 100) / 100
# internal-donor pairing: tumours against normal tissue outside the tissues that include exon 3b most
d["pairing_ratio_STAD_stomach"] = st["tcga_pairing_STAD"] / st["gtex_pairing_stomach"]
d["pairing_ratio_COAD_colon"] = st["tcga_pairing_COAD"] / st["gtex_pairing_colon_transverse"]
d["pairing_ratio_tumour_primary_noncancer"] = st["tumour_pairing"] / cats["RAC1_nj|primary_noncancer"]["pairing"]
# the other GTEx tissues with at least 100 donor-to-exon-4 reads (outside the high-inclusion tissues; cell cultures apart)
gp = pd.read_csv(RES / "rac1_gtex_pairing.tsv", sep="\t", index_col=0)
oth = gp[(gp.partner_reads >= 100) & ~gp.index.isin(st["gtex_hi_incl_tissues"]) & ~gp.index.str.startswith("Cells - ")]
d["gtex_other_tissues_pairing"] = sorted(oth.index.tolist())
d["gtex_other_tissues_pairing_min"] = float(oth.pairing.min())
d["gtex_other_tissues_pairing_max"] = float(oth.pairing.max())
d["gtex_pairing_cultured_fibroblasts"] = float(gp.loc["Cells - Cultured fibroblasts", "pairing"])
d["pairing_ratio_tumour_cultured_fibroblasts"] = st["tumour_pairing"] / d["gtex_pairing_cultured_fibroblasts"]
d["rac1_processed_pseudogenes_n"] = int(len(pd.read_csv(RES / "rac1_pseudogenes.tsv", sep="\t")))
num["derived"] = d
with open(HERE / "numbers.json", "w") as f:
    json.dump(num, f, indent=1, sort_keys=True)
    f.write("\n")
print(json.dumps(d, indent=1))
