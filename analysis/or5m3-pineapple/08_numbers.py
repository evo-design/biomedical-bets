"""Collect every number shown on the page into numbers.json (values from results/ only)."""
import csv
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import HERE, RES  # noqa: E402
from scipy.stats import norm  # noqa: E402


def tsv(name):
    with open(RES / name) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def kv(name, val="value"):
    return {r["key"]: r[val] for r in tsv(name)}


def P(z):
    return 2 * norm.sf(abs(z))


def sci(p):
    """p-value kept to three significant digits (shown on the page as, e.g., 4.9 x 10^-31)."""
    return float(f"{p:.3g}")


N = {}
# ---- 1000 Genomes haplotypes
pops = {r["pop"]: r for r in tsv("haplotype_r2_by_population.tsv")}
N["hap"] = {p: {k: (float(v) if "." in v else int(v)) for k, v in r.items() if k != "pop"} for p, r in pops.items()}
N["hap_r2_union_rounded"] = {p: round(float(r["r2_lead_union"]), 3) for p, r in pops.items()}
N["g1k_eur_people"] = int(pops["EUR"]["n_hap"]) // 2
N["eur_lead_with_84F_or_3S"] = int(pops["EUR"]["lead_haplotypes"]) - int(pops["EUR"]["lead_without_either"])
N["g1k_people"] = sum(int(r["n_hap"]) for r in pops.values()) // 2
N["hap_both_on_one_haplotype_all_pops"] = sum(int(r["both_on_one_haplotype"]) for r in pops.values())
lead_h = tsv("lead_haplotypes_eur.tsv")
groups = {}
for r in lead_h:
    k = (r["OR5M3_84F"], r["OR5M3_3S"], r["OR5M10_I313T"], r["OR5M10_fs116"], r["OR5M1_fs143"], r["OR5M11_Y126X"],
         r["OR5M9_missense_x4"])
    groups[k] = int(r["n_lead_haplotypes"])
N["eur_lead_haplotypes"] = {
    "A_84F_I313T_fs143": groups[("1", "0", "1", "0", "1", "0", "0")],
    "B_3S_OR5M9_Y126X_fs116": groups[("0", "1", "0", "1", "0", "1", "1")],
    "Aprime_84F_only": groups[("1", "0", "0", "0", "0", "0", "0")],
    "total": sum(groups.values()),
    "other": sum(groups.values()) - groups[("1", "0", "1", "0", "1", "0", "0")] - groups[("0", "1", "0", "1", "0", "1", "1")]
    - groups[("1", "0", "0", "0", "0", "0", "0")]}
tags = tsv("coding_tags_eur.tsv")
non = [t for t in tags if t["gene"] != "OR5M3"]
best = max(non, key=lambda t: float(t["r2_lead"]))
N["best_other_gene_coding_tag"] = {"gene": best["gene"], "aa": best["aa"], "r2_lead": round(float(best["r2_lead"]), 3)}
un = [u for u in tsv("gene_unions_eur.tsv") if u["gene"] != "OR5M3"]
bu = max(un, key=lambda u: float(u["best_pair_r2"]) if u["best_pair_r2"] != "nan" else -1)
N["best_other_gene_union"] = {"gene": bu["gene"], "pair": bu["pair"], "r2_lead": round(float(bu["best_pair_r2"]), 3)}
w3 = {r["min_r2_with_3S"]: r for r in tsv("coding_with_3S_eur.tsv")}
N["coding_with_3S_r2_0.9"] = {"variants": int(w3["0.9"]["n_variants_other_genes"]), "genes": int(w3["0.9"]["n_other_genes"])}
r2_3s = {(t["gene"], t["aa"]): round(float(t["r2_3S"]), 3) for t in tags}
N["r2_with_3S"] = {"OR5M9_K270R": r2_3s[("OR5M9", "K270R")], "OR5M11_Y126X": r2_3s[("OR5M11", "Y126*")],
                   "OR5M10_fs116": r2_3s[("OR5M10", "ASM116X")]}
N["r2_with_lead"] = {"OR5M3_84F": round(float(pops["EUR"]["r2_lead_84F"]), 3), "OR5M3_3S": round(float(pops["EUR"]["r2_lead_3S"]), 3)}
N["eur_freq"] = {"lead": round(float(pops["EUR"]["f_lead"]), 3), "84F": round(float(pops["EUR"]["f_84F"]), 3),
                 "3S": round(float(pops["EUR"]["f_3S"]), 3)}

# ---- Forster odor identification
k = kv("forster_pineapple_key.tsv")
f = {key: float(v) if key != "residual_max_variant" else v for key, v in k.items()}
N["pineapple"] = {
    "lead_z": round(f["lead_z"], 2), "lead_p": sci(f["lead_p_file"]), "lead_beta": round(f["lead_beta_minor"], 3),
    "lead_n": int(f["lead_n"]), "lead_chi2": round(f["lead_chi2"], 1),
    "z_84F": round(f["z_84F"], 2), "p_84F": sci(f["p_84F_file"]), "beta_84F": round(f["beta_84F"], 3),
    "z_3S": round(f["z_3S"], 2), "p_3S": sci(f["p_3S_file"]), "beta_3S": round(f["beta_3S"], 3),
    "joint_chi2_pair": round(f["joint_chi2_pair"], 1), "z_pred_lead_from_pair": round(f["z_pred_lead_from_pair"], 2),
    "z_pred_3S_84F_only": round(f["z_pred_3S_84F_only"], 2),
    "n_qc_variants": int(f["n_qc_variants"]), "residual_max_abs_z_after_pair": round(f["residual_max_abs_z_after_pair"], 2),
    "L2_pos38": int(f["L2_pos38"]), "L2_z": round(f["L2_z"], 2), "L2_z_given_lead": round(f["L2_z_given_lead"], 2),
    "L2_z_given_pair": round(f["L2_z_given_pair"], 2), "lead_z_given_L2": round(f["lead_z_given_L2"], 2),
    "L2_r2_lead": round(f["L2_r2_lead"], 2), "L2_p": sci(P(f["L2_z"]))}
N["pineapple"]["se_84F"] = round(f["se_84F"], 3)
N["pineapple"]["se_3S"] = round(f["se_3S"], 3)
N["pineapple"]["r_lead_3S"] = round(f["r_lead_3S"], 2)
N["pineapple"]["L2_distance_mb"] = round((f["lead_pos38"] - f["L2_pos38"]) / 1e6, 2)
od = {r["odor"]: r for r in tsv("forster_13_odors.tsv")}
N["odors"] = {o: {c: round(float(v), 2) for c, v in r.items() if c.startswith("z") or c.startswith("joint") or c == "het_z"}
              for o, r in od.items()}
N["odors_p"] = {o: {"het_p": sci(float(r["het_p"])), "p_3S": sci(float(r["p_3S"])), "p_lead": round(float(r["p_lead"]), 3)}
                for o, r in od.items()}
others = [o for o in od if o not in ("pineapple", "SCORE")]
N["other_odors"] = {"n": len(others), "min_p_lead": round(min(float(od[o]["p_lead"]) for o in others), 3),
                    "min_p_lead_odor": min(others, key=lambda o: float(od[o]["p_lead"])),
                    "n_p_below_0.1": sum(float(od[o]["p_lead"]) < 0.1 for o in others)}
N["pineapple_het_p"] = round(float(od["pineapple"]["het_p"]), 2)
N["pineapple_het_p_ref_af"] = round(float(od["pineapple"]["p_het_ref_af"]), 2)  # scaled by 1000 Genomes frequencies
models = tsv("forster_models.tsv")
N["models"] = {}
for r in models:
    key = f"{r['odor']}: {r['model']}"
    N["models"][key] = {"chi2": round(float(r["chi2"]), 1), "chi2_2dp": round(float(r["chi2"]), 2)}
    if r["p"]:
        N["models"][key]["p"] = sci(float(r["p"]))
        N["models"][key]["p_2dp"] = round(float(r["p"]), 2)

# ---- UK Biobank
c = {r["variant"]: r for r in tsv("ukb_coffee.tsv")}
N["coffee"] = {v: round(float(r["z"]), 2) for v, r in c.items()}
um = {r["key"]: r for r in tsv("ukb_models.tsv")}
N["coffee_models"] = {key: round(float(r["value"]), 2) for key, r in um.items()}
N["coffee_models_p"] = {key: round(float(r["p"]), 3) for key, r in um.items() if r["p"]}
N["coffee_lead_p"] = sci(P(float(c["lead"]["z"])))
s = {r["variant"]: r for r in tsv("strawberry_liking.tsv")}
N["strawberry"] = {"lead_z": round(float(s["lead"]["z"]), 2), "lead_p": sci(float(s["lead"]["p"])),
                   "3S_z": round(float(s["3S"]["z"]), 2), "3S_given_lead_z": round(float(s["3S_given_lead"]["z"]), 2),
                   "n": int(s["lead"]["n"])}
up = tsv("uniprot_or5m3.tsv")[0]
N["uniprot_OR5M3"] = {"n_glycosylation_site": int(up["carbohyd_position"]), "length": int(up["length"])}
(HERE / "numbers.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(json.dumps(N, indent=1, sort_keys=True)[:6000])
