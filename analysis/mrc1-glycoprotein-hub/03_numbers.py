"""Collect every number the page cites into numbers.json.

Inputs: results/*.tsv (01_sets.py, 02_analysis.py). Output: numbers.json.
"""
import json
from pathlib import Path

import pandas as pd

A = Path(__file__).resolve().parent
RES = A / "results"
N = {}

panel = pd.read_csv(RES / "panel.tsv", sep="\t")
pa = pd.read_csv(RES / "panel_annotation.tsv", sep="\t")
hub = pd.read_csv(RES / "hub_effects.tsv", sep="\t")
win = pd.read_csv(RES / "region_rows.tsv", sep="\t")
N["panel_studies"] = int(len(panel))
N["panel_mapped"] = int(len(pa))
N["panel_rest"] = int((~pa.hub).sum())
N["hub_n"] = int(len(hub))
N["hub_raised"] = int((hub.beta > 0).sum())
N["hub_lowered"] = hub.loc[hub.beta < 0, "protein"].tolist()
N["hub_median_beta_raised"] = float(hub.loc[hub.beta > 0, "beta"].median())
N["hub_max_beta"] = float(hub.beta.max())
N["hub_min_beta_raised"] = float(hub.loc[hub.beta > 0, "beta"].min())
N["hub_freq_G"] = float(hub["RISK ALLELE FREQUENCY"].median())
N["window_proteins"] = int(win.protein.nunique())
N["window_variants"] = int(win.SNPS.nunique())
N["window_placed_by_rsid"] = sorted(set(win.loc[win.position_source == "summary statistics", "SNPS"]))
h = hub.set_index("protein")
N["hub_effects"] = {p: dict(beta=float(h.loc[p, "beta"]), p=float(h.loc[p, "p"]))
                    for p in ["BCAN", "CNTN2", "NRCAM", "NFASC", "L1CAM", "ACAN", "NELL1", "PLXNB2", "SEMA6A", "DPP6",
                              "GOT1", "DCTPP1", "TPK1", "CLEC4G"] if p in h.index}
N["neural_adhesion_proteins"] = hub.loc[hub.neural_adhesion == True, "protein"].tolist()  # noqa: E712
N["non_glyco_proteins"] = hub.loc[hub.glyco == False, "protein"].tolist()                 # noqa: E712
N["cytosolic_proteins"] = hub.loc[hub.cytosolic == True, "protein"].tolist()              # noqa: E712
N["not_secreted_or_membrane"] = hub.loc[hub.secreted_or_membrane == False, "protein"].tolist()  # noqa: E712

en = pd.read_csv(RES / "enrichment.tsv", sep="\t").set_index("cls")
N["enrichment"] = {c: {k: (float(v) if isinstance(v, float) else int(v)) for k, v in en.loc[c].items()}
                   for c in en.index}
N["glyco_about"] = int(round(N["enrichment"]["glyco"]["hub_with"], -1))   # "about 150 glycoproteins"
wi = pd.read_csv(RES / "enrichment_within.tsv", sep="\t")
N["enrichment_within"] = {f"{r.stratum}:{r.cls}": dict(hub_with=int(r.hub_with), hub_total=int(r.hub_total),
                                                        rest_with=int(r.rest_with), rest_total=int(r.rest_total),
                                                        hub_frac=float(r.hub_frac), rest_frac=float(r.rest_frac),
                                                        odds_ratio=float(r.odds_ratio), p=float(r.p))
                          for r in wi.itertuples()}

pt = pd.read_csv(RES / "point_rows.tsv", sep="\t").set_index("measure")
N["point"] = {m: dict(beta=float(r.beta), se=float(r.se), z=float(r.z), p=float(r.p), freq_G=float(r.freq_G), n=int(r.n))
              for m, r in pt.iterrows()}

rv = pd.read_csv(RES / "region_variants.tsv", sep="\t")
N["region_n_variants"] = int(len(rv))
N["region_patterns"] = {k: int(v) for k, v in rv.pattern.value_counts().items()}
N["region_patterns_lists"] = {k: g.rsid.tolist() for k, g in rv.groupby("pattern")}
r = rv.set_index("rsid")
N["region"] = {s: dict(allele=r.loc[s, "bcan_raising_allele"], freq=float(r.loc[s, "freq"]),
                       MRC1_beta=float(r.loc[s, "MRC1_beta"]), MRC1_z=float(r.loc[s, "MRC1_z"]),
                       BCAN_beta=float(r.loc[s, "BCAN_beta"]), BCAN_z=float(r.loc[s, "BCAN_z"]),
                       CNTN2_beta=float(r.loc[s, "CNTN2_beta"]), CNTN2_z=float(r.loc[s, "CNTN2_z"]))
               for s in ["rs56278466", "rs201477480", "rs181922661", "rs12359178", "rs181242111", "rs369705328", "rs4748422", "rs72778312",
                         "rs72778339", "rs10827902", "rs61843988"]}
N["mrc1_region_lead"] = str(pd.read_csv(RES / "mrc1_region_lead.tsv", sep="\t").rs_id.iloc[0])
same = rv[rv.pattern == "same direction"]
N["same_direction_freq_range"] = [float(same.freq.min()), float(same.freq.max())]

iv = pd.read_csv(RES / "interval_rows.tsv", sep="\t")
N["interval"] = {t.split(" levels")[0]: dict(beta=float(b), p=float(p), ci=c, freq=float(f))
                 for t, b, p, c, f in zip(iv["DISEASE/TRAIT"], iv["OR or BETA"], iv["P-VALUE"], iv["95% CI (TEXT)"],
                                          iv["RISK ALLELE FREQUENCY"])}

af = pd.read_csv(RES / "allele_frequencies.tsv", sep="\t").set_index("population")
N["freq_G"] = {k: float(v) for k, v in af.freq_G.items()}
gt = pd.read_csv(RES / "gtex_spleen.tsv", sep="\t").iloc[0]
N["gtex_spleen"] = dict(nes=float(gt.nes_G), p=float(gt.p), n=int(gt.n))

json.dump(N, open(A / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps({k: N[k] for k in ["hub_n", "hub_raised", "hub_lowered", "region_patterns", "window_proteins",
                                    "hub_median_beta_raised", "same_direction_freq_range"]}, indent=1))
print(N["not_secreted_or_membrane"], N["non_glyco_proteins"])
