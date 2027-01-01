"""Step 8: collect every number shown on the page into numbers.json (reads results/ only)."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import HERE, RES  # noqa: E402


def py(x):
    return x.item() if hasattr(x, "item") else x


N = {}
S = pd.read_csv(RES / "gene_summary.tsv", sep="\t").iloc[0]
N["gene"] = {k: py(S[k]) for k in S.index}

V = pd.read_csv(RES / "homozygote_vetting.tsv", sep="\t").set_index("key")
N["variants"] = {}
for k, r in V.iterrows():
    d = {c: py(r[c]) for c in V.columns if pd.notna(r[c])}
    d["total_ac"] = int(r.exome_ac + r.genome_ac)
    d["het_ab_frac_035_065"] = float(r.het_ab_035_065 / r.het_ab_n)
    d["exome_af"] = float(r.exome_ac / r.exome_an)
    N["variants"][k] = d
vet = V[V.passes]
N["n_vetted_variants"] = int(len(vet))
N["n_vetted_homozygotes"] = int(vet.hom.sum())
N["n_vetted_ab_ok"] = int(vet.ab_ok.sum())

F = pd.read_csv(RES / "variant_frequencies.tsv", sep="\t").set_index("key")
N["frequencies"] = {k: {c: py(F.loc[k, c]) for c in F.columns if pd.notna(F.loc[k, c])} for k in F.index}
for k in F.index:
    N["frequencies"][k]["fin_af_pct"] = float(100 * F.loc[k, "fin_af"])

T = pd.read_csv(RES / "pext_tissues.tsv", sep="\t").set_index("tissue")
N["pext"] = {"region_mean": float(T.region_mean.iloc[0]), "gene_max_region_mean": float(T.gene_max_region_mean.iloc[0]),
             "heart_lv": float(T.loc["heart_left_ventricle", "pext"]),
             "heart_aa": float(T.loc["heart_atrial_appendage", "pext"]),
             "coronary_artery": float(T.loc["artery_coronary", "pext"]),
             "muscle": float(T.loc["muscle_skeletal", "pext"]), "n_tissues": int(len(T))}

E = pd.read_csv(RES / "finngen_endpoints.tsv", sep="\t")
N["finngen"] = {}
for k, g in E.groupby("key"):
    N["finngen"][k] = {r.endpoint: {"beta": float(r.beta), "se": float(r.sebeta), "p": float(r.pval), "or": float(r["or"]),
                                    "or_lo": float(r.or_lo), "or_hi": float(r.or_hi), "af": float(r.af_alt)}
                       for _, r in g.iterrows()}
Ph = pd.read_csv(RES / "finngen_phewas.tsv", sep="\t").set_index("key")
N["phewas"] = {k: {c: py(Ph.loc[k, c]) for c in Ph.columns} for k in Ph.index}
for k in Ph.index:
    N["phewas"][k]["af_pct"] = float(100 * Ph.loc[k, "af"])
R = pd.read_csv(RES / "finngen_region_summary.tsv", sep="\t").iloc[0]
N["region"] = {k: (int(py(R[k])) if isinstance(py(R[k]), float) and float(py(R[k])).is_integer() and k.startswith(("n_", "fs_rank", "top_common_pos")) else py(R[k])) for k in R.index}
L = pd.read_csv(RES / "finngen_ld_check.tsv", sep="\t")
strong = L[L.r2 >= 0.2].copy()
assert strong.pval.notna().all(), "an LD partner has no coronary atherosclerosis result"
N["ld_check"] = {"n_r2_ge_02": int(len(strong)),
                 "partners": [{"variant": r.variation2, "distance_kb": float(r.distance_kb), "r2": float(r.r2),
                               "p": float(r.pval), "z": float(r.z), "z_expected": float(r.z_expected_if_fs_causal),
                               "fs_z_expected": float(r.fs_z_expected_if_partner_causal)}
                              for _, r in strong.iterrows()],
                 "max_abs_dev": float((strong.z - strong.z_expected_if_fs_causal).abs().max()),
                 "max_fs_z_if_partner": float(strong.fs_z_expected_if_partner_causal.max()),
                 "min_partner_p": float(strong.pval.min())}

top = strong[strong.r2 >= 0.4]
N["ld_check"]["top"] = {"n": int(len(top)), "dist_kb_abs_min": float(top.distance_kb.abs().min()),
                        "dist_kb_abs_max": float(top.distance_kb.abs().max()), "r2_min": float(top.r2.min()),
                        "r2_max": float(top.r2.max()), "z_min": float(top.z.min()), "z_max": float(top.z.max()),
                        "z_expected_min": float(top.z_expected_if_fs_causal.min()),
                        "z_expected_max": float(top.z_expected_if_fs_causal.max()),
                        "af_min": float(top.af_alt.min()), "af_max": float(top.af_alt.max())}

G = pd.read_csv(RES / "genebass_selected.tsv", sep="\t")
N["genebass"] = {g: {str(r.phenocode): {"beta": float(r.BETA_Burden), "p": float(r.Pvalue_Burden), "z": float(r.z_signed)}
                     for _, r in d.iterrows()} for g, d in G.groupby("gene")}
GS = pd.read_csv(RES / "genebass_summary.tsv", sep="\t").set_index("gene")
for g in GS.index:
    N["genebass"][g]["summary"] = {c: py(GS.loc[g, c]) for c in GS.columns}

FB = pd.read_csv(RES / "finngen_lof_burden.tsv", sep="\t")
N["finngen_lof_burden"] = {"n_variants_in_set": int(FB.n_variants_in_set.iloc[0]),
                           "set_is_frameshift_only": bool(FB.set_is_frameshift_only.iloc[0]),
                           "endpoints": {str(r.endpoint): {"burden_beta": float(r.burden_beta),
                                                           "burden_p": float(r.burden_p),
                                                           "frameshift_beta": float(r.frameshift_beta),
                                                           "frameshift_p": float(r.frameshift_p)}
                                         for _, r in FB.iterrows()}}

with open(HERE / "numbers.json", "w") as f:
    json.dump(N, f, indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
