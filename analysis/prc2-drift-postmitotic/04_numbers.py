"""Collect every number shown on the page into numbers.json (rounded as displayed)."""
import json

import pandas as pd

from common import HERE, RES

H1 = {(h["label"], h["which"], h["pos_filter"]): h for h in json.load(open(RES / "H1_paired.json"))}
H2 = json.load(open(RES / "H2_dispersion.json"))
PH = json.load(open(RES / "phylo.json"))
D = pd.read_csv(RES / "dispersion_cohorts.tsv", sep="\t")
S = pd.read_csv(RES / "samples_used.tsv.gz", sep="\t")
st = pd.read_csv(RES / "strata_orig_lists.tsv", sep="\t")
r2 = lambda x: round(float(x), 2)  # noqa: E731
r3 = lambda x: round(float(x), 3)  # noqa: E731
sig = lambda x: float(f"{x:.2g}")  # noqa: E731

N = dict(**json.load(open(RES / "sets.json")), n_species_used=int(S.organism.nunique()),
         n_prc2_cpgs=sum(1 for _ in open(RES / "prc2_set.txt")) - 1,
         n_strata=len(st), n_strata_species=int(st.organism.nunique()))
for lab, key in [("main", ("orig_lists", "k0", True)), ("all_strata", ("orig_lists", "k0", False)),
                 ("strict", ("strict_no_liver_fibro", "k0", True)), ("strict_all", ("strict_no_liver_fibro", "k0", False)),
                 ("window", ("orig_lists_agewindow_matched", "k0", True)),
                 ("window_all", ("orig_lists_agewindow_matched", "k0", False)),
                 ("arocm", ("orig_lists", "arocm", True)), ("arocm_all", ("orig_lists", "arocm", False))]:
    h = H1[key]
    N[lab] = dict(n_species=h["n_species"], n_lower=h["n_lower"], median_ratio=r2(h["median_ratio"]),
                  wilcoxon_p=sig(h["wilcoxon_p"]))
N["main"]["median_ratio_3"] = r3(H1[("orig_lists", "k0", True)]["median_ratio"])
N["main"]["species"] = {d["organism"]: dict(Mit=d["Mit"], PM=d["PM"], ratio=r2(d["ratio"]))
                        for d in H1[("orig_lists", "k0", True)]["species"]}
rat = [v["ratio"] for v in N["main"]["species"].values()]
N["main"]["ratio_min"], N["main"]["ratio_max"] = min(rat), max(rat)
p = PH["orig_lists|k0|posTrue"]
N["phylo"] = dict(n=p["n"], p_ML=sig(p["p_ML"]), p_BM=sig(p["p_BM"]), ratio_ML=r2(p["ratio_ML"]),
                  ratio_BM=r2(p["ratio_BM"]), p_lr_ML=sig(p["p_lr_ML"]), p_lr_BM=sig(p["p_lr_BM"]))
vals = [PH[k][f] for k in PH if k.startswith(("orig_lists|k0", "strict_no_liver_fibro|k0")) for f in ("p_ML", "p_lr_ML")]
N["phylo"]["p_ML_range"] = [sig(min(vals)), sig(max(vals))]
vals = [PH[k][f] for k in PH if k.startswith(("orig_lists|k0", "strict_no_liver_fibro|k0")) for f in ("p_BM", "p_lr_BM")]
N["phylo"]["p_BM_range"] = [r2(min(vals)), r2(max(vals))]
for c in ["PM", "Mit"]:
    e = PH[f"exp|{c}|median_pos"]
    N[f"exponent_{c}"] = dict(n_species=e["n"], alpha=r2(e["alpha_MLS_only"]), se=r2(e["se2"]), p=sig(e["p2"]),
                              alpha_mass=r2(e["alpha_MLS_adjmass"]), p_mass=sig(e["p"]))
for col, lab in [("rho_disp_PRC2_M", "disp_prc2_M"), ("rho_disp_PRC2_beta", "disp_prc2_beta"),
                 ("rho_disp_NON_M", "disp_non_M"), ("rho_disp_NON_M_nochip", "disp_non_M_nochip"),
                 ("rho_disp_PRC2_M_nochip", "disp_prc2_M_nochip"), ("rho_disp_PRC2_M_stud", "disp_prc2_M_stud"),
                 ("rho_dir", "dir")]:
    h = H2[col]
    N[lab] = dict(mit_med=r3(h["mit_med"]), mit_n=h["mit_n"], mit_p0=sig(h["mit_p0"]), pm_med=r3(h["pm_med"]),
                  pm_n=h["pm_n"], pm_p0=sig(h["pm_p0"]), mw_p=sig(h["mw_p"]))
N["disp_n_cohorts"] = len(D)
N["disp_n_species"] = int(D.organism.nunique())
N["disp_pm_species"] = H2["pm_species"]
N["disp_pm_n_species"] = len(H2["pm_species"])
N["disp_by_tissue_prc2_M"] = {t: v["rho_disp_PRC2_M"] for t, v in H2["by_tissue"].items()}
pmD = D[D.cls == "PM"]
brain = pmD[~pmD.tissue.isin(["Heart", "Muscle"])]
N["disp_pm_brain"] = dict(n=len(brain), med=r3(brain.rho_disp_PRC2_M.median()))
mb = brain[brain.organism == "Mus musculus"]
N["disp_mouse_brain_nochip"] = dict(n=len(mb), min=r3(mb.rho_disp_PRC2_M_nochip.min()), max=r3(mb.rho_disp_PRC2_M_nochip.max()))
N["disp_pm_heart_muscle"] = dict(n=int(pmD.tissue.isin(["Heart", "Muscle"]).sum()),
                                 med=r3(pmD[pmD.tissue.isin(["Heart", "Muscle"])].rho_disp_PRC2_M.median()))
N["disp_matched"] = dict(n=H2["matched_check"]["mit_matched_n"], med=r3(H2["matched_check"]["mit_matched_med"]),
                         mw_p=sig(H2["matched_check"]["mw_p"]))
N["disp_noblood"] = dict(n=H2["mit_noblood"]["n"], med=r3(H2["mit_noblood"]["med"]), mw_p=sig(H2["mit_noblood"]["mw_p"]))
N["disp_paired_prc2_minus_non_M"] = dict(med=r3(H2["paired_PRC2_minus_NON_mit_M"]["med"]),
                                         p=sig(H2["paired_PRC2_minus_NON_mit_M"]["p"]))
h = H1[("orig_lists", "k0", True)]
N["main"]["median_Mit"] = float(f"{h['median_Mit']:.2g}")
N["main"]["median_PM"] = float(f"{h['median_PM']:.2g}")
ms = st[st.organism == "Mus musculus"].set_index("tissue")
N["mouse_k0"] = dict(Blood=float(f"{ms.loc['Blood', 'k0']:.2g}"), CerebralCortex=float(f"{ms.loc['CerebralCortex', 'k0']:.2g}"))
hs = st[st.organism == "Homo sapiens"].set_index("tissue")
N["human_age_range"] = dict(blood=[round(hs.loc["Blood", "amin"]), round(hs.loc["Blood", "amax"])],
                            brain=[round(hs.loc[["Cerebellum", "CerebralCortex"], "amin"].min()),
                                   round(hs.loc[["Cerebellum", "CerebralCortex"], "amax"].max())])
json.dump(N, open(HERE / "numbers.json", "w"), indent=1)
print(json.dumps(N, indent=1))
