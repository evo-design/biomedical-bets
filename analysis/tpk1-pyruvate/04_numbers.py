"""Step 04: every number shown on the tpk1-pyruvate page, from results/, into numbers.json.

Effects are per T allele of rs10232406 (7:144831518 A>T, GRCh38) unless named otherwise; P values keep two significant
digits (scientific below 0.001).
"""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def sci(p, d=1):
    return float(f"{p:.{d}e}")


def pval(p):
    p = float(p)
    if p < 0.001:
        return sci(p)
    return float(f"{p:.2g}") if p < 0.1 else round(p, 2)


def r(x, d):
    return round(float(x), d)


G = json.load(open(RES / "gwas_summary.json"))
E = json.load(open(RES / "expression.json"))
U = pd.read_csv(RES / "ukb_20_measures.tsv", sep="\t")
C = pd.read_csv(RES / "cohorts.tsv", sep="\t")
CO = pd.read_csv(RES / "ot_coloc.tsv", sep="\t")
W = pd.read_csv(RES / "ot_gwas_window.tsv", sep="\t")
T = pd.read_csv(RES / "ot_target.tsv", sep="\t").set_index("approvedSymbol")


def eff(d):
    return {"beta": r(d.beta, 4), "se": r(d.se, 4), "z": r(d.z, 2), "p": pval(d.p)}


N = {}
u = U[U.variant == "rs10232406"].set_index("measure")
u2 = U[U.variant == "rs7806443"].set_index("measure")
N["ukb"] = {
    "n": int(G["ukb_n"]), "eaf_T_pct": r(100 * u.loc["Alanine", "eaf_T"], 1), "n_measures": G["n_measures"],
    "bonferroni": G["bonferroni"], "n_gw": len(G["gw_measures"]), "n_bonf": len(G["bonf_measures"]),
    "alanine": {**eff(u.loc["Alanine"]), "mlog10p": r(u.loc["Alanine", "mlog10p"], 1)},
    "pyruvate": eff(u.loc["Pyruvate"]),
    "pyruvate_lead": {"rsid": G["lead_pyruvate_rsid"], **eff(u2.loc["Pyruvate"]), "mlog10p": r(u2.loc["Pyruvate", "mlog10p"], 2)},
    "measures": {m: eff(u.loc[m]) for m in u.index},
}
c = C[C.variant == "rs10232406"]
N["cohorts"] = {f"{s}|{m}": eff(d) for (s, m), d in c.set_index(["study", "measure"]).iterrows()}
prot = c[c.measure == "TPK1 protein"].iloc[0]
N["protein"] = {"beta": r(prot.beta, 3), "se": r(prot.se, 4), "z": r(prot.z, 1), "n": int(prot.n), "p_below": 1e-300}
N["expression"] = {
    "eqtlgen_z": r(E["rs10232406"]["eqtlgen_z"], 1), "eqtlgen_n": E["rs10232406"]["eqtlgen_n"],
    "gtex_tissues": E["rs10232406"]["gtex_tpk1_tissues"], "gtex_negative": E["rs10232406"]["gtex_tpk1_negative"],
    "gtex_nes_min": r(E["rs10232406"]["gtex_tpk1_nes_min"], 2), "gtex_nes_max": r(E["rs10232406"]["gtex_tpk1_nes_max"], 2),
    "eqtlgen_other_genes": E["rs10232406"]["eqtlgen_other_genes"], "gtex_other_genes": E["rs10232406"]["gtex_other_genes"],
}

# ------------------------------------------------------------------ Open Targets colocalization
N["ot"] = {"n_window_gwas_sets": int(len(W)), "window_start_mb": 144.3, "window_end_mb": 145.4}
for key, sid in [("alanine", "GCST90497095"), ("pyruvate", "GCST90499326")]:
    q = CO[(CO.left_studyId == sid) & (CO.rightStudyType != "gwas")]
    lead = q.left_lead.iloc[0]
    bytype = {}
    for t, d in q.groupby("rightStudyType"):
        bytype[t] = {"n": int(len(d)), "mean_sign": r(d.betaRatioSignAverage.mean(), 3),
                     "n_negative": int((d.betaRatioSignAverage < 0).sum())}
    N["ot"][key] = {"study": sid, "lead": lead, "n_rows": int(len(q)), "genes": sorted(q.right_approvedSymbol.dropna().unique()),
                    "n_tpk1": int((q.right_approvedSymbol == "TPK1").sum()), "h4_max": r(q.h4.max(), 3),
                    "n_h4_08": int((q.h4 >= 0.8).sum()), "mean_sign": r(q.betaRatioSignAverage.mean(), 3),
                    "n_projects": int(q.right_projectId.nunique()), "n_biosamples": int(q.right_biosampleFromSourceId.nunique()),
                    "by_type": bytype}
tpk1 = T.loc["TPK1"]
N["tpk1"] = {"start": int(tpk1.gstart), "end": int(tpk1.gend), "strand": int(tpk1.gstrand),
             "lead_from_5prime_kb": r((tpk1.gend - 144831518) / 1000, 1)}

json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1))
