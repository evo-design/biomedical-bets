"""Collect every number shown on the page into numbers.json (rounded as displayed)."""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"

G = pd.read_csv(RES / "gene_level.tsv", sep="\t").set_index("measure").value
gl = lambda k: float(G[k])
S = pd.read_csv(RES / "guide_scores.tsv", sep="\t")
C = pd.read_csv(RES / "guide_copy_summary.tsv", sep="\t")
cons = C.drop_duplicates(["library", "construct"]).set_index("construct").construct_copies_cut
S["copies_cut"] = S.guide.map(cons)
sites = pd.read_csv(RES / "guide_sites.tsv", sep="\t")
cop = pd.read_csv(RES / "copies.tsv", sep="\t")
same = pd.read_csv(RES / "guide_same_models.tsv", sep="\t").set_index("guide")
inert = pd.read_csv(RES / "inert_guides.tsv", sep="\t")
ess = pd.read_csv(RES / "essential_single_guides.tsv", sep="\t").set_index("library")
tp = pd.read_csv(RES / "tp53_split.tsv", sep="\t").set_index("group")
cen = pd.read_csv(RES / "cds_census.tsv", sep="\t")
ml = pd.read_csv(RES / "mouse_lines.tsv", sep="\t").set_index("line")

r2 = lambda x: round(float(x), 2)
r3 = lambda x: round(float(x), 3)
pct = lambda x: round(100 * float(x), 1)
N = {}

# gene level
N["depmap_n_models"] = int(gl("depmap_n_models"))
N["depmap_n_dependent"] = int(gl("depmap_n_dependent"))
N["depmap_pct_dependent"] = pct(gl("depmap_frac_dependent"))
N["depmap_median_effect"] = r2(gl("depmap_median_effect"))
N["depmap_median_depletion"] = r2(-gl("depmap_median_effect"))
N["sanger_n_lines"] = int(gl("sanger_n_lines"))
N["sanger_n_dependent"] = int(gl("sanger_n_dependent"))
N["sanger_pct_dependent"] = pct(gl("sanger_frac_dependent"))
N["sanger_median_scaled"] = r2(gl("sanger_median_scaled_bf"))
N["d2_n_lines"] = int(gl("d2_n_lines"))
N["d2_median_scaled"] = r2(gl("d2_median_scaled"))
N["d2_median_raw"] = r3(gl("d2_median_raw"))
N["d2_pct_below_minus0_5"] = pct(gl("d2_frac_below_minus0_5"))
N["d2_pct_essential_controls_as_low"] = pct(gl("d2_frac_essential_controls_at_or_below_rhoq"))
N["d2_n_essential_controls"] = int(gl("d2_n_essential_controls"))
N["d2_liver_n"] = int(gl("d2_liver_n"))
N["d2_liver_median_scaled"] = r2(gl("d2_liver_median_scaled"))
N["d2_liver_n_below_minus0_5"] = int(gl("d2_liver_n_below_minus0_5"))
N["d2_huh7"] = r2(gl("d2_scaled_HUH7_LIVER"))
N["d2_hepg2"] = r2(gl("d2_scaled_HEPG2_LIVER"))
N["d2_snu449"] = r2(gl("d2_scaled_SNU449_LIVER"))
# the raw DEMETER2 cutoff of -0.5 on the control-scaled axis, from the linear map recorded per line
# (scaled = (raw - mN) / (mE - mN)), and the shares of lines above 0.5 and 1 on that axis
d2 = pd.read_csv(RES / "demeter2_rhoq.tsv", sep="\t", index_col=0)
lo_, hi_ = d2.d2.idxmin(), d2.d2.idxmax()
span = (d2.d2[lo_] - d2.d2[hi_]) / (d2.scaled[lo_] - d2.scaled[hi_])
m_n = d2.d2[hi_] - d2.scaled[hi_] * span
assert ((d2.d2 - m_n) / span - d2.scaled).abs().max() < 1e-4
N["d2_minus0_5_scaled"] = r2((-0.5 - m_n) / span)
N["d2_pct_scaled_above_0_5"] = pct((d2.scaled > 0.5).mean())
N["d2_pct_scaled_above_1"] = pct((d2.scaled > 1).mean())
lv = d2[d2.index.str.endswith("_LIVER")]
assert len(lv) == N["d2_liver_n"]
N["d2_liver_n_scaled_above_0_5"] = int((lv.scaled > 0.5).sum())
N["d2_liver_max_scaled"] = r2(lv.scaled.max())
N["d2_liver_max_line"] = lv.scaled.idxmax()
N["mouse_n_lines"] = int(gl("mouse_n_lines"))
N["mouse_min"] = r2(gl("mouse_rhoq_min"))
N["mouse_max"] = r2(gl("mouse_rhoq_max"))
N["mouse_median"] = r2(gl("mouse_rhoq_median"))
N["mouse_n_lines_above95"] = int(gl("mouse_n_lines_above95"))
N["mouse_recall_min_pct"] = round(100 * gl("mouse_recall_min"))
N["mouse_recall_max_pct"] = round(100 * gl("mouse_recall_max"))
N["mouse_lines_n_labs"] = int(ml.lab.nunique())
N["mouse_n_screens"] = int(len(pd.read_csv(RES / "mouse_screens.tsv", sep="\t")))

# copies
hum = cop[(cop.species == "human") & ~cop.spliced]
N["human_n_copies"] = int(len(hum))
N["human_copy_identity_min_pct"] = pct(hum.identity.min())
N["human_copy_identity_max_pct"] = pct(hum.identity.max())
for sp in ("bonobo", "orangutan", "mouse"):
    N[f"{sp}_n_copies"] = int(((cop.species == sp) & ~cop.spliced).sum())
N["chr14_copy_start_mb"] = round(float(hum[hum.chrom == "chr14"].start.iloc[0]) / 1e6, 2)
host = str(hum[hum.chrom == "chr14"].host_mane_position.iloc[0]).split()   # e.g. "LRR1 ENST00000298288 intron 1"
N["chr14_copy_host"] = {"gene": host[0], "mane_transcript": host[1], "region": host[2], "number": int(host[3])}
c2 = sorted(hum[hum.chrom == "chr2"].start.tolist())
N["chr2_copy_a_mb"] = round(c2[0] / 1e6, 2)
N["chr2_copy_b_mb"] = round(c2[1] / 1e6, 2)
N["chr2_copies_gap_mb"] = round((c2[1] - c2[0]) / 1e6, 2)
N["cds_n_protospacers"] = int(len(cen))
N["cds_n_cut_any_copy"] = int((cen.copies_le2mm > 0).sum())
N["cds_n_cut_all_copies"] = int((cen.copies_le2mm == 3).sum())

# guides
names = {
    "ACCGTCTTCGACCACTACGC": "avana_clean", "GCTGATGCTCAAGTGCGTGG": "avana_4site_a", "GGTAAGATAAAGGCCTCAGA": "avana_4site_b",
    "TGCCAACGACGCCTTCCCGG": "avana_2site", "GCGTAGTGGTCGAAGACGG": "ky_unique_1", "TGCAGTCAGCGTCACCGTG": "ky_unique_2",
    "CGGTCATTGGGTAAGATAA": "ky_2site", "GAGGCTTACCTGCGTAGTGGTCG": "humagne_clean", "TCAGGAAGACTATGACCGTCTGA": "humagne_2site",
}
for _, r in S.iterrows():
    k = names[r.guide]
    N[f"{k}_score"] = r2(r.global_scaled)
    N[f"{k}_score3"] = r3(r.global_scaled)
    N[f"{k}_model_median"] = r2(r.model_median_scaled)
    N[f"{k}_n_models"] = int(r.n_models)
    N[f"{k}_copies_cut"] = int(r.copies_cut)
    N[f"{k}_n_alignments"] = int(r.n_alignments)
    if r.chronos_efficacy == r.chronos_efficacy:
        N[f"{k}_chronos_efficacy"] = r2(r.chronos_efficacy)
cut = S[S.copies_cut > 0]
non = S[S.copies_cut == 0]
N["n_guides_cutting"] = int(len(cut))
N["n_guides_noncutting"] = int(len(non))
N["cutting_min"] = r2(cut.global_scaled.min())
N["cutting_max"] = r2(cut.global_scaled.max())
N["cas9_cutting_min"] = r2(cut[cut.library != "Humagne"].global_scaled.min())
N["noncutting_min"] = r2(non.global_scaled.min())
N["noncutting_max"] = r2(non.global_scaled.max())
N["n_guides_ge_0_7"] = int((S.global_scaled >= 0.7).sum())
N["n_guides_ge_0_7_cut_all_three"] = int(((S.global_scaled >= 0.7) & (S.copies_cut == 3)).sum())
N["avana_n_screened_models"] = int(S[S.library == "Avana"].n_models.max())
N["ky_n_screened_models"] = int(S[S.library == "KY"].n_models.max())
N["humagne_n_screened_models"] = int(S[S.library == "Humagne"].n_models.max())
N["same_models_n"] = int(same.n_models.max())
N["same_avana_clean"] = r2(same.loc["ACCGTCTTCGACCACTACGC", "median_scaled"])
N["same_ky_unique_1"] = r2(same.loc["GCGTAGTGGTCGAAGACGG", "median_scaled"])
N["same_ky_unique_2"] = r2(same.loc["TGCAGTCAGCGTCACCGTG", "median_scaled"])
# mismatch detail of the guides DepMap lists as unique
cps = [l for l in sites.locus.unique() if l != "RHOQ"]
for g, k in (("GCGTAGTGGTCGAAGACGG", "ky_unique_1"), ("TGCAGTCAGCGTCACCGTG", "ky_unique_2"), ("ACCGTCTTCGACCACTACGC", "avana_clean")):
    sub = sites[(sites.guide == g) & sites.locus.isin(cps)]
    N[f"{k}_copy_mm_max"] = int(sub.any_n_mm.max())
    N[f"{k}_copy_mm_min"] = int(sub.any_n_mm.min())
    pos = [int(x) for v in sub.any_mm_pos.astype(str) for x in v.split(",") if x not in ("", "nan")]
    N[f"{k}_mm_pos_min"] = min(pos)
    N[f"{k}_mm_pos_max"] = max(pos)

# controls
for lib in ("Avana", "KY", "Humagne"):
    for _, r in inert[(inert.library == lib) & (inert.n > 0)].iterrows():
        a = str(r.alignments).replace("+", "plus")
        N[f"inert_{lib.lower()}_{a}_median"] = r2(r["median"])
        N[f"inert_{lib.lower()}_{a}_n"] = int(r.n)
for lib in ("Avana", "KY", "Humagne"):
    N[f"essential_single_{lib.lower()}_pct_below_0_3"] = pct(ess.loc[lib, "frac_below_0_3"])
    N[f"essential_single_{lib.lower()}_n"] = int(ess.loc[lib, "n_guides"])
N["tp53_wt_n"] = int(tp.loc["TP53 wild type", "n"])
N["tp53_mut_n"] = int(tp.loc["TP53 mutant", "n"])
N["tp53_wt_cutting"] = r2(tp.loc["TP53 wild type", "cutting"])
N["tp53_mut_cutting"] = r2(tp.loc["TP53 mutant", "cutting"])
N["tp53_wt_noncutting"] = r2(tp.loc["TP53 wild type", "non_cutting"])
N["tp53_mut_noncutting"] = r2(tp.loc["TP53 mutant", "non_cutting"])
N["tp53_wt_difference"] = r2(tp.loc["TP53 wild type", "difference"])
N["tp53_mut_difference"] = r2(tp.loc["TP53 mutant", "difference"])
N["tp53_difference_gap"] = r2(tp.loc["TP53 wild type", "difference"] - tp.loc["TP53 mutant", "difference"])
N["tp53_p_difference"] = float(f"{gl('tp53_mwu_p_difference'):.1e}")
N["tp53_p_noncutting"] = r2(gl("tp53_mwu_p_noncutting"))
N["avana_liver_n"] = int(gl("avana_liver_n"))
N["avana_liver_clean"] = r2(gl("avana_liver_median_ACCGTCTTCGACCACTACGC"))
liv_cut = [gl(f"avana_liver_median_{g}") for g in cut[cut.library == "Avana"].guide]
N["avana_liver_cutting_min"] = r2(min(liv_cut))
N["avana_liver_cutting_max"] = r2(max(liv_cut))
json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
