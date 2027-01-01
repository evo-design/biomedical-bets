"""Collect the values shown on the page into numbers.json (rounding done here, from results/)."""
import ast
import json
from pathlib import Path

import pandas as pd

A = Path(__file__).resolve().parent
R = A / "results"
c = pd.read_csv(R / "contrasts.tsv", sep="\t").set_index(["contrast", "panel"])
arms = pd.read_csv(R / "poetic_arms.tsv", sep="\t").set_index("panel")
corr = pd.read_csv(R / "correlations.tsv", sep="\t").set_index(["subset", "reference"])
mcf7 = pd.read_csv(R / "mcf7.tsv", sep="\t").set_index(["panel", "condition"])
traj = pd.read_csv(R / "neopalana_scores.tsv", sep="\t")
gc = pd.read_csv(R / "gene_changes.tsv", sep="\t")


def r(x, n):
    return round(float(x), n)


def contrast(name):
    out = {}
    for panel in ("TNF", "E2F", "IEG", "IL6_IL1B", "TNF_other"):
        row = c.loc[(name, panel)]
        out[panel] = {"genes": int(row.genes), "pairs": int(row.pairs), "n_up": int(row.n_up),
                      "mean_change": r(row.mean_change, 3), "wilcoxon_p": float(f"{row.wilcoxon_p:.2g}"),
                      "sd_change": r(row.change_over_pre_sd, 2), "sd_lo": r(row.sd_lo, 2), "sd_hi": r(row.sd_hi, 2)}
    return out


con = {k: contrast(k) for k in ("poetic_none", "poetic_ai", "edinburgh", "neo_surgery", "neo_palbo", "neo_anastrozole")}
sd = {k: float(c.loc[(k, "TNF"), "change_over_pre_sd"]) for k in con}   # unrounded, so ratios are rounded once
# SEED and N_BOOT are read from 01_scores.py, where they are set and used.
const = {t.id: n.value.value for n in ast.parse((A / "01_scores.py").read_text()).body
         if isinstance(n, ast.Assign) for t in n.targets if isinstance(t, ast.Name) and t.id in ("SEED", "N_BOOT")}
assert set(const) == {"SEED", "N_BOOT"}, const
out = {
    "poetic_arms": {
        p: {"n_ai": int(arms.loc[p, "n_ai"]), "n_none": int(arms.loc[p, "n_none"]),
            "mean_ai": r(arms.loc[p, "mean_ai"], 3), "mean_none": r(arms.loc[p, "mean_none"], 3),
            "diff": r(arms.loc[p, "diff"], 4 if p == "TNF" else 3), "boot_lo": r(arms.loc[p, "boot_lo"], 3),
            "boot_hi": r(arms.loc[p, "boot_hi"], 3), "mwu_p": float(f"{arms.loc[p, 'mwu_p']:.2g}")}
        for p in ("TNF", "E2F")},
    "contrasts": con,
    "poetic_n_paired": int(arms.loc["TNF", "n_ai"] + arms.loc["TNF", "n_none"]),
    "sd_ratio_neo_over_poetic_none": r(sd["neo_surgery"] / sd["poetic_none"], 1),
    "sd_ratio_neo_over_edinburgh": r(sd["neo_surgery"] / sd["edinburgh"], 1),
    "rho_all": {ref: r(corr.loc[("all", ref), "rho"], 3) for ref in
                ("poetic_untreated", "edinburgh_untreated", "poetic_ai", "mcf7_palbo_d21", "mcf7_palbo_fulv_d18",
                 "mcf7_doxo_d14")},
    "rho_no_ieg": {ref: r(corr.loc[("no_ieg_no_secreted", ref), "rho"], 3) for ref in
                   ("poetic_untreated", "edinburgh_untreated", "poetic_ai", "mcf7_palbo_d21", "mcf7_palbo_fulv_d18",
                    "mcf7_doxo_d14")},
    "rho_diff_ci": [r(corr.loc[("all", "diff_poetic_untreated_minus_mcf7_d21_lo"), "rho"], 2),
                    r(corr.loc[("all", "diff_poetic_untreated_minus_mcf7_d21_hi"), "rho"], 2)],
    "n_genes_rho_all": int(corr.loc[("all", "poetic_untreated"), "genes"]),
    "n_genes_rho_no_ieg": int(corr.loc[("no_ieg_no_secreted", "poetic_untreated"), "genes"]),
    "n_ieg_in_rho": int(gc.ieg.sum()),
    "mcf7": {"tnf_d21": r(mcf7.loc[("TNF", "day21.Palbo"), "change_vs_cycling"], 2),
             "e2f_d21": r(mcf7.loc[("E2F", "day21.Palbo"), "change_vs_cycling"], 2),
             "n_d21": int(mcf7.loc[("TNF", "day21.Palbo"), "n_rep"]),
             "n_cycling": int(mcf7.loc[("TNF", "day21.Palbo"), "n_cycling"])},
    "neopalana_arrays": int(len(traj)),
    "neopalana_patients": int(traj.pid.nunique()),
    "neopalana_timepoint_counts": {k: int(v) for k, v in traj.time.value_counts().sort_index().items()},
    "n_boot": int(const["N_BOOT"]), "seed": int(const["SEED"]),
}
json.dump(out, open(A / "numbers.json", "w"), indent=1)
print(json.dumps(out, indent=1))
