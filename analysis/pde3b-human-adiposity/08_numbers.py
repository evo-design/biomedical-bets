"""Step 8: collect every number shown on the page into numbers.json (reads results/ only)."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import HERE, RES  # noqa: E402


def py(x):
    x = x.item() if hasattr(x, "item") else x
    return int(x) if isinstance(x, float) and x.is_integer() and abs(x) > 1 else x


N = {}
B = pd.read_csv(RES / "backman_pde3b_masks.tsv", sep="\t")
N["backman"] = {t: {m: {"beta": float(r.beta), "se": float(r.se), "p": float(r.p), "aaf": float(r.aaf),
                        "aaf_pct": float(100 * r.aaf)}
                    for m, r in g.set_index("mask").iterrows()} for t, g in B.groupby("trait")}
C = pd.read_csv(RES / "backman_allele_contrast.tsv", sep="\t").set_index("trait")
N["contrast"] = {t: {c: float(C.loc[t, c]) for c in C.columns} for t in C.index}
for t in C.index:   # UK Biobank frequency of the alleles between the 0.01% and 0.1% cutoffs (p.Arg783Ter), in percent
    N["contrast"][t]["aaf_stop_implied_pct"] = float(100 * C.loc[t, "aaf_stop_implied"])
A = pd.read_csv(RES / "backman_adiposity_masks.tsv", sep="\t")
N["adiposity_masks"] = {"n": int(len(A)), "n_positive": int((A.beta > 0).sum()),
                        "n_sig_negative": int((A.hi95 < 0).sum()), "n_per_trait": int(len(A) // 2)}
G = pd.read_csv(RES / "gnomad_plof_frequencies.tsv", sep="\t")
N["gnomad"] = {"n_hc_plof": int(len(G)), "stop_nfe_af_pct": float(100 * G.nfe_af.iloc[0]),
               "stop_nfe_ac": int(G.nfe_ac.iloc[0]), "next_nfe_af_pct": float(100 * G.nfe_af.iloc[1]),
               "next_hgvsp": G.hgvsp.iloc[1]}
F = pd.read_csv(RES / "finngen_r783x.tsv", sep="\t").set_index("trait")
N["finngen"] = {t: {"beta": float(F.loc[t, "beta"]), "se": float(F.loc[t, "se"]), "p": float(F.loc[t, "p"]),
                    "af": float(F.loc[t, "af_alt"]), "af_pct": float(100 * F.loc[t, "af_alt"])} for t in F.index}
AB = pd.read_csv(RES / "aou_gene_burden.tsv", sep="\t")
N["aou_burden"] = {t: {str(r.max_maf): {"p": float(r.pvalue_burden), "direction": r.burden_direction,
                                        "z": float(r.z_signed), "mac": int(r.mac)} for _, r in g.iterrows()}
                   for t, g in AB.groupby("analysis_id")}
R = pd.read_csv(RES / "aou_random_calibration.tsv", sep="\t")
N["aou_random"] = {str(r.max_maf): {"n": int(r.n_random), "n_p_below_005": int(r.n_p_below_005),
                                    "expected_below_005": float(0.05 * r.n_random), "min_p": float(r.min_p)}
                   for _, r in R.iterrows()}
V = pd.read_csv(RES / "aou_r783x.tsv", sep="\t").set_index("trait")
N["aou_r783x"] = {t: {"beta": float(V.loc[t, "beta"]), "se": float(V.loc[t, "se"]), "p": float(V.loc[t, "p"]),
                      "n": int(V.loc[t, "n"])} for t in V.index}
P = pd.read_csv(RES / "r783x_pooled.tsv", sep="\t")
N["pooled"] = {t: {r.source: {k: float(r[k]) for k in ("beta", "se", "p", "Q", "Q_p") if pd.notna(r[k])}
                   for _, r in g.iterrows()} for t, g in P.groupby("trait")}
I = pd.read_csv(RES / "impc_dxa.tsv", sep="\t").set_index("parameter_name")
N["impc"] = {k: {"p": float(I.loc[k, "p_value"]), "estimate": float(I.loc[k, "genotype_effect_parameter_estimate"])}
             for k in I.index}
N["impc"]["n_mutant_male"] = int(I.male_mutant_count.iloc[0])
N["impc"]["n_mutant_female"] = int(I.female_mutant_count.iloc[0])
N["impc"]["n_control"] = int(I.male_control_count.iloc[0] + I.female_control_count.iloc[0])

with open(HERE / "numbers.json", "w") as f:
    json.dump(N, f, indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True)[:3000])
