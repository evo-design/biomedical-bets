"""Collect every number shown on the page into numbers.json (from results/). Rounded values are computed here."""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
V = pd.read_csv(RES / "variants.tsv", sep="\t")
B = pd.read_csv(RES / "burden.tsv", sep="\t")
S = json.loads((RES / "summary.json").read_text())
N = {}


def r(x, d):
    return float(round(float(x), d))


def sci(p, d=1):
    return float(f"{p:.{d}e}")


def v(rs, source, trait):
    x = V[(V.rsid == rs) & (V.source.str.startswith(source)) & (V.trait == trait)]
    assert len(x) == 1, (rs, source, trait)
    return x.iloc[0]


def b(gene, source, trait):
    x = B[(B.gene == gene) & (B.source == source) & (B.trait == trait)]
    assert len(x) == 1, (gene, source, trait)
    return x.iloc[0]


KEYS = {"rs190196077": "fam", "rs17250977": "ankh", "rs146886108": "r187q"}
for rs, k in KEYS.items():
    d = {}
    for t in ["glucose", "hba1c", "mch", "t2d_e11"]:
        x = v(rs, "Pan-UKB", t)
        d[t] = {"beta": r(x.beta, 3 if abs(x.beta) < 0.1 else 2), "beta4": r(x.beta, 4), "se": r(x.se, 4),
                "p": sci(x.p), "p2": r(x.p, 2), "z": r(x.beta / x.se, 1)}
    d["eaf_pct"] = r(100 * v(rs, "Pan-UKB", "glucose").eaf, 1)
    d["eaf_pct2"] = r(100 * v(rs, "Pan-UKB", "glucose").eaf, 2)
    for t in ["fasting_glucose", "glucose_2h"]:
        x = v(rs, "MAGIC", t)
        d[t] = {"beta": r(x.beta, 4 if abs(x.beta) < 0.1 else 3), "beta3": r(x.beta, 3), "se": r(x.se, 4),
                "p": r(x.p, 4), "p2": r(x.p, 3), "n": int(round(x.n))}
    src = "exome GWAS" if rs == "rs146886108" else "fine-mapping"
    x = v(rs, src, "citrate")
    d["citrate"] = {"beta": r(x.beta, 3), "se": r(x.se, 4), "p": sci(x.p) if x.p > 1e-300 else 0.0, "p3": r(x.p, 3)}
    if rs == "rs146886108":
        d["citrate"]["n"] = int(x.n)
    N[k] = d
N["fam"]["citrate"]["pip"] = r(S["st5_fam_pip"], 2)
N["ankh"]["citrate"]["log10p"] = int(round(-__import__("math").log10(v("rs17250977", "fine-mapping", "citrate").p)))

N["contrast"] = {"glucose_z": r(S["diff_glucose_z"], 2), "glucose_p": sci(S["diff_glucose_p"]),
                 "hba1c_z": r(S["diff_hba1c_z"], 1), "hba1c_p": sci(S["diff_hba1c_p"]),
                 "fg_z": r(S["diff_fasting_glucose_z"], 1), "fg_p": sci(S["diff_fasting_glucose_p"]),
                 "iu_p": sci(S["iu_glucose_p"]), "n_tests": S["scan_factor"], "n_scan_pairs": S["scan_n_pairs"],
                 "n_scan_variants": S["scan_n_variants"], "n_scan_outcomes": S["scan_n_outcomes"],
                 "iu_p_corrected": r(S["iu_glucose_p_corrected"], 3),
                 "glucose_ratio_ankh": r(N["ankh"]["glucose"]["beta4"] / N["ankh"]["citrate"]["beta"], 2),
                 "glucose_ratio_fam": r(N["fam"]["glucose"]["beta4"] / N["fam"]["citrate"]["beta"], 2)}
# MAGIC reports P values that for some rows differ from those implied by beta / SE; record both, and the fasting glucose
# contrast with standard errors implied by the reported P values
from scipy.stats import norm  # noqa: E402
fg_a, fg_b = v("rs190196077", "MAGIC", "fasting_glucose"), v("rs17250977", "MAGIC", "fasting_glucose")
h2_a = v("rs190196077", "MAGIC", "glucose_2h")


def p_wald(x):
    return float(2 * norm.sf(abs(x.beta / x.se)))


def se_from_p(x):
    return float(abs(x.beta) / norm.isf(x.p / 2))


z_pse = (fg_a.beta - fg_b.beta) / (se_from_p(fg_a) ** 2 + se_from_p(fg_b) ** 2) ** 0.5
N["magic_p_check"] = {"ankh_fg_p_wald": r(p_wald(fg_b), 3), "fam_fg_p_wald": r(p_wald(fg_a), 4),
                      "fam_2h_p_wald": r(p_wald(h2_a), 3),
                      "fg_z_pimplied_se": r(z_pse, 1), "fg_p_pimplied_se": sci(float(2 * norm.sf(abs(z_pse))))}
N["st5_glucose"] = {"pos": S["st5_glucose_pos"], "pip": r(S["st5_glucose_pip"], 2), "beta": r(S["st5_glucose_beta"], 3),
                    "kb_from_fam": r((S["st5_glucose_pos"] - 306160) / 1000, 1)}

N["burden"] = {}
for g in ["FAM234A", "ANKH", "SLC13A5"]:
    d = {}
    for t in ["glucose", "hba1c"]:
        x = b(g, "Genebass pLoF", t)
        d[f"gb_{t}_p"] = sci(x.p) if x.p < 0.001 else r(x.p, 4 if x.p < 0.01 else 2)
        d[f"gb_{t}_dir"] = x.direction
        d[f"gb_{t}_z"] = r(x.z, 1)
        x = b(g, "All of Us pLoF", t)
        d[f"aou_{t}_p"] = sci(x.p) if x.p < 0.001 else r(x.p, 2)
        d[f"aou_{t}_dir"] = x.direction
        d[f"aou_{t}_mac"] = int(x.mac)
        d[f"aou_{t}_z"] = r(x.z, 1)
    d["gb_n_variants"] = int(b(g, "Genebass pLoF", "glucose").n_variants)
    x = b(g, "Citrate burden (ST8)", "citrate")
    d["citrate_beta"] = r(x.beta, 2)
    d["citrate_beta3"] = r(x.beta, 3)
    N["burden"][g] = d
N["burden"]["FAM234A"]["gb_n_tests"] = S["gb_fam_n_tests"]
N["burden"]["FAM234A"]["gb_glucose_rank"] = S["gb_fam_glucose_rank"]
for t in ["mcv", "mch"]:
    for ann in ["pLoF", "synonymous"]:
        x = b("FAM234A", f"All of Us {ann}", t)
        N["burden"]["FAM234A"][f"aou_{ann}_{t}_p"] = sci(x.p) if x.p < 0.001 else r(x.p, 2)
        N["burden"]["FAM234A"][f"aou_{ann}_{t}_dir"] = x.direction
for t in ["mcv", "mch"]:  # the same red-cell check in UK Biobank exomes
    x = b("FAM234A", "Genebass pLoF", t)
    N["burden"]["FAM234A"][f"gb_{t}_p"] = sci(x.p) if x.p < 0.001 else r(x.p, 4 if x.p < 0.01 else 3)
    N["burden"]["FAM234A"][f"gb_{t}_dir"] = x.direction
x = b("FAM234A", "All of Us synonymous", "glucose")
N["burden"]["FAM234A"]["aou_synonymous_glucose_p"] = r(x.p, 2)
N["aou"] = {"n_glucose": S["aou_n_glucose"], "n_hba1c": S["aou_n_hba1c"], "max_maf_pct": 1}

(HERE / "numbers.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(json.dumps(N, indent=1, sort_keys=True))
