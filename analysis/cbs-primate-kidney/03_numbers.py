"""Collect the values quoted on the page into analysis/cbs-primate-kidney/numbers.json. Reads only results/ tables."""
import json

import numpy as np
import pandas as pd

from common import AN, PT, RES

ad = pd.read_csv(RES / "atlas_adult.tsv", sep="\t")
st = pd.read_csv(RES / "atlas_stage_medians.tsv", sep="\t")
apt = pd.read_csv(RES / "atlas_pt_scaled.tsv", sep="\t")
br = pd.read_csv(RES / "bulk_ratios.tsv", sep="\t")
bv = pd.read_csv(RES / "bulk_values.tsv", sep="\t")
gh = pd.read_csv(RES / "gtex_vs_hpa.tsv", sep="\t")
mk = pd.read_csv(RES / "merkin_kidney_cbs.tsv", sep="\t")


def f(x):
    return float(x)


def rng(s):
    return [f(np.min(s)), f(np.max(s))]


N = {}
cbs = ad[ad.gene == "CBS"].set_index("species")
N["atlas_adult"] = {sp: {"kidney": f(r.kidney_median), "kidney_n": int(r.kidney_n), "kidney_range": [f(r.kidney_min), f(r.kidney_max)],
                         "liver": f(r.liver_median), "liver_n": int(r.liver_n), "kidney_over_liver": f(r.kidney_over_liver)}
                    for sp, r in cbs.iterrows()}
N["atlas_adult"]["human"]["kidney_over_liver_age_matched"] = f(cbs.loc["human", "kidney_over_liver_age_matched"])
k = cbs.kidney_median
N["atlas_fold"] = {"mouse_over_macaque": f(k["mouse"] / k["macaque"]), "rat_over_macaque": f(k["rat"] / k["macaque"]),
                   "mouse_over_human": f(k["mouse"] / k["human"]), "rat_over_human": f(k["rat"] / k["human"]),
                   "rodent_over_primate_range": [f(min(k["mouse"], k["rat"]) / max(k["human"], k["macaque"])),
                                                 f(max(k["mouse"], k["rat"]) / min(k["human"], k["macaque"]))]}
apt = apt.set_index("species")
N["atlas_pt"] = {sp: {"cbs_over_pt": f(r.cbs_over_pt), "pt_scale": f(r.pt_scale), "n_markers": int(r.n_markers)}
                 for sp, r in apt.iterrows()}

# developmental trajectory (stage medians of kidney CBS)
kc = st[(st.gene == "CBS") & (st.organ == "Kidney")]
traj = {}
for sp, d in kc.groupby("species"):
    traj[sp] = {s: f(v) for s, v in zip(d.stage, d["median"])}
N["trajectory"] = traj
N["stage_n_range"] = [int(kc[kc.species.isin(["human", "macaque", "mouse", "rat"])]["n"].min()),
                      int(kc[kc.species.isin(["human", "macaque", "mouse", "rat"])]["n"].max())]
mac = kc[kc.species == "macaque"]
N["trajectory_summary"] = {
    "macaque_fetal_range": rng(mac[mac.stage.str.startswith("e")]["median"]),
    "macaque_adult_range": rng(mac[mac.stage.isin(["P1095", "P3285", "P5475", "P8030"])]["median"]),
    "mouse_fetal_range": rng(kc[(kc.species == "mouse") & kc.stage.str.startswith("e")]["median"]),
    "mouse_p28_over_p14": f(traj["mouse"]["P28"] / traj["mouse"]["P14"]),
    "human_postnatal_range": rng(kc[(kc.species == "human") & ~kc.stage.str.endswith("wpc")]["median"]),
    "human_fetal_max": f(kc[(kc.species == "human") & kc.stage.str.endswith("wpc")]["median"].max()),
}

# kidney-to-liver ratios and proximal-tubule scaled CBS in the other datasets
br = br.set_index(["dataset", "species"])
N["bulk"] = {f"{ds}_{sp}": {"kidney_cbs": f(r.kidney_cbs), "liver_cbs": f(r.liver_cbs), "kidney_over_liver": f(r.kidney_over_liver),
                            "cbs_over_pt": f(r.cbs_over_pt), "n_kidney": int(r.n_kidney), "n_liver": int(r.n_liver)}
             for (ds, sp), r in br.iterrows()}
N["merkin_groups"] = {f"{r.species}_{r.organ}": [] for _, r in mk.iterrows()}
for _, r in mk.iterrows():
    N["merkin_groups"][f"{r.species}_{r.organ}"].append(f(r.cbs_tpm))
N["merkin_groups"] = {k2: sorted(v) for k2, v in N["merkin_groups"].items()}
N["merkin_fold"] = {"mouse_over_macaque": f(br.loc[("Merkin", "mouse"), "kidney_cbs"] / br.loc[("Merkin", "macaque"), "kidney_cbs"]),
                    "rat_over_macaque": f(br.loc[("Merkin", "rat"), "kidney_cbs"] / br.loc[("Merkin", "macaque"), "kidney_cbs"]),
                    "cow_over_macaque": f(br.loc[("Merkin", "cow"), "kidney_cbs"] / br.loc[("Merkin", "macaque"), "kidney_cbs"])}

# pooled ranges across datasets: primates (human, macaque) and rodents (mouse, rat)
ratios = [(("atlas", sp), cbs.loc[sp, "kidney_over_liver"]) for sp in cbs.index]
ratios += [((ds, sp), r.kidney_over_liver) for (ds, sp), r in br.iterrows() if ds != "HPA_consensus"]
pts = [(("atlas", sp), r.cbs_over_pt) for sp, r in apt.iterrows()]
pts += [((ds, sp), r.cbs_over_pt) for (ds, sp), r in br.iterrows() if ds not in ("HPA_consensus", "GTEx_portal")]
for name, lst in (("kidney_over_liver", ratios), ("cbs_over_pt", pts)):
    prim = [v for (ds, sp), v in lst if sp in ("human", "macaque")]
    rod = [v for (ds, sp), v in lst if sp in ("mouse", "rat")]
    N[f"{name}_ranges"] = {"primate": rng(prim), "rodent": rng(rod), "n_primate": len(prim), "n_rodent": len(rod),
                           "primate_median": f(np.median(prim)), "rodent_median": f(np.median(rod)),
                           "fold_of_medians": f(np.median(rod) / np.median(prim)),
                           "fold_min_rodent_over_max_primate": f(min(rod) / max(prim)),
                           "fold_max_rodent_over_min_primate": f(max(rod) / min(prim))}
# percentage forms of the kidney-to-liver ranges (the page shows them as percentages of the liver level)
N["kidney_over_liver_ranges"]["primate_pct"] = [100 * v for v in N["kidney_over_liver_ranges"]["primate"]]
N["kidney_over_liver_ranges"]["rodent_pct"] = [100 * v for v in N["kidney_over_liver_ranges"]["rodent"]]

# GTEx portal against HPA's processing of GTEx data for the same tissues
N["gtex_vs_hpa"] = {}
for g, d in gh.groupby("gene"):
    N["gtex_vs_hpa"][g] = {"hpa_over_portal_range": rng(d.hpa_over_portal),
                           "by_tissue": {t: {"portal": f(a), "hpa": f(b), "ratio": f(c)}
                                         for t, a, b, c in zip(d.tissue, d.gtex_portal_tpm, d.hpa_gtex_tpm, d.hpa_over_portal)}}
N["gtex_portal_kidney_over_liver"] = f(br.loc[("GTEx_portal", "human"), "kidney_over_liver"])
# the same ratio from HPA's processing of GTEx in TPM, the unit of the portal comparison (bulk ratios above use nTPM)
cb = gh[gh.gene == "CBS"].set_index("tissue")
N["hpa_gtex_tpm_kidney_over_liver"] = f(cb.loc["kidney", "hpa_gtex_tpm"] / cb.loc["liver", "hpa_gtex_tpm"])

# CTH, the other transsulfuration enzyme, in adult kidney (atlas medians and HPA)
cth = ad[ad.gene == "CTH"].set_index("species")
N["cth_kidney_atlas"] = {sp: f(v) for sp, v in cth.kidney_median.items()}
N["cth_kidney_hpa"] = f(bv[(bv.dataset == "HPA") & (bv.gene == "CTH") & (bv.organ == "kidney")].value.iloc[0])
N["n_pt_markers"] = len(PT)

json.dump(N, open(AN / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps({k2: N[k2] for k2 in ["atlas_fold", "kidney_over_liver_ranges", "cbs_over_pt_ranges", "trajectory_summary"]}, indent=1))
