"""Step 3: numbers.json, every value shown on the page, computed from results/ (seconds)."""
import json
import math
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import A, RES  # noqa: E402


def t(name):
    return pd.read_csv(RES / name, sep="\t")


def sci(log10p):
    """Mantissa (1 decimal place) and exponent of a P value given as -log10 P."""
    e = math.floor(-log10p)
    m = 10 ** (-log10p - e)
    if round(m, 1) >= 10:
        m, e = m / 10, e + 1
    return {"mantissa": round(m, 1), "exponent": e, "value": round(m, 1) * 10.0 ** e}


def r(x, d=3):
    return round(float(x), d)


ms = t("lead_ms.tsv").set_index("gene")
aff = t("affinity.tsv")
cov = t("coverage.tsv").set_index("hgnc_symbol")
tr = t("tryptic.tsv").set_index("rule")
fr = t("freq.tsv")
h = t("height.tsv")
ann = t("annotation.tsv").iloc[0]

N = {}
lead = ms.iloc[0]
N["cohort"] = {"n": int(lead.N), "eaf": r(lead.EAF), "eaf_pct": r(100 * lead.EAF, 1), "eaf_nfe": float(lead.EAF_NFE),
               "eaf_nfe_pct": r(100 * lead.EAF_NFE, 2), "n_trans_targets": len(ms),
               "carriers_pct_approx": r(100 * (1 - (1 - lead.EAF) ** 2), 0)}
N["lead_ms"] = {g: {"beta": r(x.BETA, 2), "beta3": r(x.BETA), "lo": r(x.lo, 2), "hi": r(x.hi, 2),
                    "log10p": r(x.LOG10P, 1), "p": sci(x.LOG10P), "pip": r(x.PIP, 2), "cs_variants": int(x["Variants in CS"]),
                    "peptides": int(x["Number supporting peptides"]), "missing_pct": r(cov.loc[g, "missing.per.mac5"], 1)}
                for g, x in ms.iterrows()}
x = aff.iloc[0]
N["affinity"] = {"PAPSS1_SomaLogic": {"beta": r(x["BETA.affinity"], 2), "beta3": r(x["BETA.affinity"]),
                                      "log10p": r(x["LOG10P.affinity"], 1), "p": sci(x["LOG10P.affinity"]),
                                      "n": int(x["N.affinity"]), "spearman": r(x["Spearman corr."], 2),
                                      "lo": r(x["BETA.affinity"] - 1.959964 * x["SE.affinity"], 2),
                                      "hi": r(x["BETA.affinity"] + 1.959964 * x["SE.affinity"], 2),
                                      "significant": bool(x.significant)},
                 "n_trans_lookups": int(x.n_trans_lookups)}
N["tryptic"] = {k: {"n_PAPSS1": int(v.n_PAPSS1), "n_PAPSS2": int(v.n_PAPSS2), "n_shared": int(v.n_shared),
                    "pct_PAPSS1": r(v.pct_PAPSS1, 1), "pct_PAPSS2": r(v.pct_PAPSS2, 1)} for k, v in tr.iterrows()}
N["tryptic"]["lengths"] = {"PAPSS1": int(tr.len_PAPSS1.iloc[0]), "PAPSS2": int(tr.len_PAPSS2.iloc[0])}
N["freq_chromosomes"] = {p: int(2 * n) for s, p, n in zip(fr.source, fr.population, fr.n)
                         if s == "1000 Genomes phase 3" and pd.notna(n)}
N["freq_chromosomes"]["samples_total"] = int(t("onekg_samples.tsv").panel_samples.iloc[0])
# "about 9% in South Asians": median of the South Asian frequencies (source study, 1000 Genomes BEB, PJL and SAS,
# gnomAD SAS), rounded to a whole percent
sas = fr[fr.population.isin(["British Bangladeshi and Pakistani", "BEB", "PJL", "SAS"])].freq
if len(sas) != 5:
    raise ValueError(f"expected 5 South Asian frequency rows, found {len(sas)}")
N["freq_sas"] = {"n_rows": int(len(sas)), "median_pct": r(100 * float(sas.median()), 1),
                 "min_pct": r(100 * float(sas.min()), 1), "max_pct": r(100 * float(sas.max()), 1),
                 "pct_approx": r(100 * float(sas.median()), 0)}
N["freq"] = {f"{s}|{p}": {"freq": r(f, 4) if f >= 0.001 else float(f"{f:.2g}"), "pct": r(100 * f, 1) if f >= 0.001 else float(f"{100 * f:.2g}"),
                          **({"n": int(n)} if pd.notna(n) else {})} for s, p, f, n in zip(fr.source, fr.population, fr.freq, fr.n)}
hh = h.iloc[0]
N["height"] = {"study": hh.study, "n": int(hh.n), "beta": r(hh.beta, 3), "beta4": r(hh.beta, 4), "se": r(hh.se, 4),
               "p": {"mantissa": r(hh.p_mantissa, 1), "exponent": int(hh.p_exponent),
                     "value": float(f"{round(hh.p_mantissa, 1)}e{int(hh.p_exponent)}")},
               "eaf": r(hh.eaf, 3), "pip": r(hh.pip, 2)}
N["annotation"] = {"herc1_length": int(ann.herc1_length), "residue": 76, "effector_gene": ann.effector_gene,
                   "effector_score": r(ann.effector_score, 1), "proxy": ann.proxy, "proxy_r2": r(ann.proxy_r2, 2)}

out = A / "numbers.json"
out.write_text(json.dumps(N, indent=1) + "\n")
print(f"wrote {out}")
