"""IMPC Stk10 knockout mice (homozygous, CCP-IMG): blood counts and spleen immunophenotyping.

Inputs (dl/impc/): IMPC statistical results for Stk10 (all procedures) and per-animal haematology values of the
knockouts and of their matched controls (same centre and metadata group).
Outputs (results/):
  impc_blood.json            IMPC's mixed-model results and sex-specific means for blood counts
  impc_blood_animals.tsv     per-animal lymphocyte, neutrophil and white cell counts (knockouts and controls)
  impc_spleen.tsv            spleen immunophenotyping: knockout/control ratio of mean counts per sample, by sex,
                             and IMPC's test of the share of live leukocytes where IMPC processed one
"""
import json

import pandas as pd

from common import DL, RES, dump

docs = json.load(open(DL / "impc" / "stat_results_Stk10.json"))["response"]["docs"]
sr = pd.DataFrame(docs)
sr = sr[(sr.phenotyping_center == "CCP-IMG") & (sr.zygosity == "homozygote")]

# ------------------------------------------------------------------ blood (IMPC_HEM_002)
hem = sr[sr.procedure_name == "Hematology"].set_index("parameter_name")
blood = {}
for name, key in [("Lymphocyte cell count", "lymphocyte_count"), ("Lymphocyte differential count", "lymphocyte_pct"),
                  ("White blood cell count", "wbc"), ("Neutrophil cell count", "neutrophil_count"),
                  ("Monocyte cell count", "monocyte_count"), ("Platelet count", "platelet_count")]:
    r = hem.loc[name]
    blood[key] = dict(estimate=float(r.genotype_effect_parameter_estimate), p=float(r.p_value), status=r.status,
                      f_ctrl=float(r.female_control_mean), f_mut=float(r.female_mutant_mean),
                      m_ctrl=float(r.male_control_mean), m_mut=float(r.male_mutant_mean),
                      n_f_mut=int(r.female_mutant_count), n_m_mut=int(r.male_mutant_count),
                      n_f_ctrl=int(r.female_control_count), n_m_ctrl=int(r.male_control_count),
                      f_change=float(r.female_mutant_mean / r.female_control_mean - 1),
                      m_change=float(r.male_mutant_mean / r.male_control_mean - 1),
                      allele=r.allele_symbol, method=r.statistical_method)
dump(blood, "impc_blood.json")
print(json.dumps({k: {kk: v[kk] for kk in ("estimate", "p", "f_change", "m_change")} for k, v in blood.items()}, indent=1), flush=True)

# per-animal values
mut = pd.DataFrame(json.load(open(DL / "impc" / "experiment_Stk10_hematology_mutants.json")))
mut = mut[mut.zygosity == "homozygote"]
rows = []
for pid, key in [("IMPC_HEM_032_001", "lymphocyte_count"), ("IMPC_HEM_030_001", "neutrophil_count"), ("IMPC_HEM_001_001", "wbc")]:
    ctrl = pd.DataFrame(json.load(open(DL / "impc" / f"experiment_controls_{pid}.json")))
    m = mut[mut.parameter_stable_id == pid]
    for grp, d in [("knockout", m), ("control", ctrl)]:
        for r in d.itertuples():
            rows.append(dict(parameter=key, group=grp, sex=r.sex, value=float(r.data_point), animal=r.external_sample_id))
an = pd.DataFrame(rows).sort_values(["parameter", "group", "sex", "animal", "value"]).reset_index(drop=True)
an.to_csv(RES / "impc_blood_animals.tsv", sep="\t", index=False)
cnt = an.groupby(["parameter", "group", "sex"]).value.agg(["size", "mean", "median"])
print(cnt.to_string(), flush=True)
# The per-animal knockout means must equal IMPC's reported means (same animals).
for key in ["lymphocyte_count", "neutrophil_count", "wbc"]:
    for sex, col in [("female", "f_mut"), ("male", "m_mut")]:
        mm = an[(an.parameter == key) & (an.group == "knockout") & (an.sex == sex)].value.mean()
        if abs(mm - blood[key][col]) > 1e-6:
            raise SystemExit(f"per-animal mean {mm} differs from IMPC's {blood[key][col]} ({key}, {sex})")
blood_animals = {f"{k}_{g}_{s}": dict(n=int(r["size"]), mean=float(r["mean"]), median=float(r["median"]))
                 for (k, g, s), r in cnt.iterrows()}
dump(blood_animals, "impc_blood_animals.json")

# ------------------------------------------------------------------ spleen immunophenotyping (CCP_IMM_001)
imm = sr[sr.procedure_name == "Immunophenotyping - one panel"].set_index("parameter_name")
SPL = ["T cells", "CD4 T cells", "CD8+ T cells", "Naïve CD8+ T cells", "Effector CD8+ T cells", "B cells",
       "Follicular B cells", "Marginal zone B cells", "NK cells", "NKT cells (panel A)"]
pct_names = {n: n.replace("NKT cells (panel A)", "NKT cells") + " - % of live leukocytes" for n in SPL}
rows = []
for n in SPL:
    r = imm.loc[f"{n} - cell count"]
    pr = imm.loc[pct_names[n]] if pct_names[n] in imm.index else None
    rows.append(dict(population=n, f_ratio=float(r.female_mutant_mean / r.female_control_mean),
                     m_ratio=float(r.male_mutant_mean / r.male_control_mean),
                     n_f_mut=int(r.female_mutant_count), n_m_mut=int(r.male_mutant_count),
                     pct_status=None if pr is None else pr.status,
                     pct_p=None if pr is None or pd.isna(pr.p_value) else float(pr.p_value),
                     pct_estimate=None if pr is None or pd.isna(pr.genotype_effect_parameter_estimate) else float(pr.genotype_effect_parameter_estimate)))
spl = pd.DataFrame(rows)
spl.to_csv(RES / "impc_spleen.tsv", sep="\t", index=False)
print(spl.to_string(), flush=True)
live = imm.loc["Live cells - cell count"]
ow = sr[(sr.procedure_name == "Organ Weight") & (sr.parameter_name == "Spleen weight")].iloc[0]
n_proc = int((imm.status == "Successful").sum())
sig = imm[(imm.status == "Successful") & (pd.to_numeric(imm.p_value) < 0.05)]
dump(dict(live_cells_f=[float(live.female_control_mean), float(live.female_mutant_mean)],
          live_cells_m=[float(live.male_control_mean), float(live.male_mutant_mean)],
          spleen_weight_p=float(ow.p_value), spleen_weight_f=[float(ow.female_control_mean), float(ow.female_mutant_mean)],
          spleen_weight_m=[float(ow.male_control_mean), float(ow.male_mutant_mean)],
          n_imm_parameters=int(len(imm)), n_imm_processed=n_proc, n_imm_p05=int(len(sig)),
          imm_p05=sorted(sig.index.tolist())), "impc_spleen.json")
print("processed immunophenotyping parameters", n_proc, "of", len(imm), "; p<0.05:", sorted(sig.index.tolist()), flush=True)
print("spleen weight p", ow.p_value, flush=True)
