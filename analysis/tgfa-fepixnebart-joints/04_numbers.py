"""Collect every value shown on the web page into numbers.json (from results/)."""
import json

import numpy as np
import pandas as pd

from common import AN, EQTLCAT_NOT_READ, IN, RES

O = json.loads((RES / "ot_signs.json").read_text())
S = json.loads((RES / "coloc_sanity.json").read_text())
T = json.loads((RES / "trial.json").read_text())
R = pd.read_csv(RES / "coloc.tsv", sep="\t")
L = pd.read_csv(RES / "leads.tsv", sep="\t")


def r2(x):
    """Round to two significant digits (p values)."""
    return float(f"{x:.2g}")


def r3(x):
    return round(float(x), 3)


def counts(d):
    signed = d["minus"] + d["plus"]
    return dict(n=d["n"], signed=signed, concordant=d["minus"], opposite=d["plus"], unsigned=d["unsigned"], n_gwas=d["n_gwas"],
                n_biosamples=d["n_biosamples"], pct_concordant_signed=round(100 * d["minus"] / signed, 1) if signed else None)


N = {}
# --- Open Targets colocalizations (H4 >= 0.8) ---
oa, jsw = O["OA_nontestis_eqtl"], O["JSW_nontestis_eqtl"]
top = O["JSW_top"]
N["ot"] = dict(
    n_pairs=O["n_pairs"], n_pairs_h4=O["n_pairs_h4"], n_gwas_h4=O["n_gwas_h4"],
    oa=counts(oa),
    oa_projects=O["OA_nontestis_projects"],
    oa_opposite_study_pairs=O["OA_opposite_studies"].get("GCST90297779"),
    oa_without_opposite_study=counts(O["OA_nontestis_without_opposite_study"]),
    oa_finngen=counts(O["OA_nontestis_finngen"]),
    oa_composite=counts(O["OA_composite"]),
    oa_composite_n_gwas=len(O["OA_composite_traits"]),
    oa_without_composites=counts(O["OA_nontestis_without_composites"]),
    # for joint space the concordant sign is +1 (TGFA-raising allele widens the joint space)
    jsw=dict(n=jsw["n"], concordant=jsw["plus"], opposite=jsw["minus"], unsigned=jsw["unsigned"], n_gwas=jsw["n_gwas"],
             n_biosamples=jsw["n_biosamples"]),
    testis_oa=dict(n=O["OA_testis_eqtl"]["n"], opposite=O["OA_testis_eqtl"]["plus"],
                   concordant=O["OA_testis_eqtl"]["minus"], unsigned=O["OA_testis_eqtl"]["unsigned"],
                   h4_max=round(O["OA_testis_eqtl_h4_max"], 2), qtl_studies=O["OA_testis_eqtl_studies"]),
    oa_by_quant={q: counts(v) for q, v in O["OA_nontestis_by_quant"].items()},
    jsw_top=dict(h4=round(top["h4"], 4), h4_2=round(top["h4"], 3), p=r2(top["gwas_p"]), n=top["gwas_n"],
                 qtl_beta=r3(top["shared_qtl_beta"]), gwas_beta=r3(top["shared_gwas_beta"]),
                 biosample=top["qtl_biosample"]),
    jsw_gwas=[dict(study=x["gwas_study"], n=x["n_samples"], p=r2(x["p"])) for x in O["JSW_gwas_studies"]],
    oa_best_p=r2(O["OA_best_p"]["p"]), oa_best_hip_or_knee_p=r2(O["OA_best_hip_p"]["p"]),
    sign_agree=O["own_vs_ot_sign_agree"], sign_n=O["own_vs_ot_sign_n"],
    by_biosample={k: counts(v) for k, v in O["OA_by_biosample"].items()},
)

# --- own colocalization with FinnGen R12 ---
hip, knee = "M13_ARTHTROSIS_COX", "M13_ARTHROSIS_KNEE"
pp_hip = R[f"{hip}_PP4"]
h8, h5 = R[pp_hip >= 0.8], R[pp_hip >= 0.5]


def row(study, group, trait=None):
    x = R[(R.study == study) & (R.group == group)]
    if trait is not None:
        x = x[x.trait == trait]
    x = x.sort_values(f"{hip}_PP4", ascending=False).iloc[0]
    return x


def lead(study, group, trait=None, rs="rs3771501"):
    x = L[(L.study == study) & (L.group == group) & (L.rsid == rs)]
    if trait is not None:
        x = x[x.trait == trait]
    x = x.sort_values("p").iloc[0]
    return dict(beta_risk=round(float(x.beta_risk), 2), beta_risk3=r3(x.beta_risk), p=r2(x.p), n=int(x.n))


key = {"rosmap": ("ROSMAP", "brain_naive"), "commonmind": ("CommonMind", "DLPFC_naive"),
       "nk": ("Gilchrist_2021", "NK-cell_naive"), "nk_probe2": ("Gilchrist_2021", "NK-cell_naive", "ILMN_1805175"), "cartilage_low": ("Steinberg_2020", "low_grade_cartilage_naive"),
       "cartilage_high": ("Steinberg_2020", "high_grade_cartilage_naive"), "synovium": ("Steinberg_2020", "synovium_naive"),
       "testis": ("GTEx_v10", "testis"), "hipsci": ("HipSci", "iPSC"), "ipscore": ("iPSCORE", "iPSC"),
       "gtex_amygdala": ("GTEx_v10", "brain_amygdala"), "gtex_acc": ("GTEx_v10", "brain_anterior_cingulate_cortex")}
ds = {}
for k, (st, gr, *tr) in key.items():
    x = row(st, gr, *tr)
    ds[k] = dict(pp4_hip=r3(x[f"{hip}_PP4"]), pp4_knee=r3(x[f"{knee}_PP4"]), pp3_hip=float(f"{x[f'{hip}_PP3']:.6f}"),
                 qtl_lead=x.qtl_lead, qtl_min_p=r2(x.qtl_min_p), n=int(x.n), rs3771501=lead(st, gr, *tr))
steinberg = R[R.study == "Steinberg_2020"]
lr = L[L.rsid == "rs3771501"].merge(R[["dataset_id", "trait", "brain"]], on=["dataset_id", "trait"])
low = lr[(lr.beta_risk < 0) & (lr.p < 1e-3)]
N["coloc"] = dict(
    n_traits=len(R), n_datasets=int(R.dataset_id.nunique()),
    hip_pp4_08=dict(n=len(h8), n_brain=int(h8.brain.sum()), n_nonbrain=int((~h8.brain).sum()),
                    all_protective_up=bool((h8[f"{hip}_dir_top"] == -1).all())),
    hip_pp4_05=dict(n=len(h5), all_protective_up=bool((h5[f"{hip}_dir_top"] == -1).all())),
    knee_pp4_08=int((R[f"{knee}_PP4"] >= 0.8).sum()),
    max_hip=r3(pp_hip.max()), max_knee=r3(R[f"{knee}_PP4"].max()),
    steinberg_max_pp4=r3(steinberg[[f"{hip}_PP4", f"{knee}_PP4", "M13_ARTHROSIS_PP4"]].max().max()),
    steinberg_n=sorted(int(v) for v in steinberg.n.unique()),
    lowering_p001=len(low), lowering_p001_brain=int(low.brain.sum()), lowering_p001_nonbrain=int((~low.brain).sum()),
    raising_p001=int(((lr.beta_risk > 0) & (lr.p < 1e-3)).sum()),
    datasets=ds,
)
meta = pd.read_csv(IN / "eqtlcat" / "dataset_metadata_r8.tsv", sep="\t").set_index("dataset_id")
nr = meta.loc[EQTLCAT_NOT_READ]
N["eqtlcat_not_read"] = dict(n=len(nr), max_n=int(nr.sample_size.max()),
                             max_n_study=str(nr.loc[nr.sample_size.idxmax(), "study_label"]))
N["finngen"] = {ph: dict(lead=v["lead"], lead_p=r2(v["lead_p"]), rs3771501_beta_alt=r3(v["rs3771501_beta_alt"]),
                         rs3771501_p=r2(v["rs3771501_p"]), nsnp=v["nsnp"])
                for ph, v in S.items() if ph != "hip_vs_knee"}
N["finngen"]["hip_vs_knee_pp4"] = r3(S["hip_vs_knee"]["pp"][4])

# --- trial records ---
t = T["NCT04456686"]
arms = t["arms"]
drug, pbo = arms[0], arms[1]
a_d, a_p = t["arthralgia"][drug], t["arthralgia"][pbo]
N["trial"] = dict(
    n_drug=t["at_risk"][drug], n_placebo=t["at_risk"][pbo], n_total=t["at_risk"][drug] + t["at_risk"][pbo],
    nrs_drug=t["primary_result"]["values"][drug], nrs_placebo=t["primary_result"]["values"][pbo],
    nrs_diff=float(t["primary_result"]["analyses"][0]["param"]), weeks=t["primary_weeks"],
    outcome_weeks_max=max(t["outcome_weeks"]), ae_weeks=t["ae_weeks"], n_outcomes=t["n_outcomes"],
    n_structural=len(t["structural_outcomes"]),
    arthralgia_drug=a_d[0], arthralgia_placebo=a_p[0],
    arthralgia_drug_pct=round(100 * a_d[0] / a_d[1], 1), arthralgia_placebo_pct=round(100 * a_p[0] / a_p[1], 1),
    master_protocol_status=T["NCT05986292"]["status"], master_protocol_n_outcomes=T["NCT05986292"]["n_outcomes"],
    master_protocol_structural=len(T["NCT05986292"]["structural_outcomes"]),
)

(AN / "numbers.json").write_text(json.dumps(N, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o)))
print(json.dumps(N["coloc"]["hip_pp4_08"]), N["coloc"]["lowering_p001"], N["coloc"]["raising_p001"])
