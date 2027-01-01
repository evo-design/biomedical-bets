"""Collect every number shown on the page into numbers.json (read by the figure scripts and tools/check_numbers.py)."""
import json
import math
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import HERE, MODULE, OTHER_EPI, RES, SITES, SUBSTRATES  # noqa: E402

P = pd.read_csv(RES / "protein_effects.tsv", sep="\t")
G = pd.read_csv(RES / "gallstone_effects.tsv", sep="\t")
C = pd.read_csv(RES / "ot_credible_sets.tsv", sep="\t")
K = pd.read_csv(RES / "coloc.tsv", sep="\t")
X = pd.read_csv(RES / "gtex_eqtl.tsv", sep="\t")
H = pd.read_csv(RES / "hubs.tsv", sep="\t")


def eff(prot, site="MARCHF8"):
    r = P[(P.protein == prot) & (P.site == site)].iloc[0]
    # p is the P value deposited with the summary statistics; p_from_z is the two-sided P implied by beta / se
    return {"beta": r.beta, "se": r.se, "p": r.p, "lo": r.beta - 1.96 * r.se, "hi": r.beta + 1.96 * r.se,
            "p_from_z": math.erfc(abs(r.beta / r.se) / math.sqrt(2))}


N = {}
N["n_loya"] = int(P.n.iloc[0])
N["n_proteins"] = int(P.protein.nunique())
N["n_module"] = len(MODULE)
N["n_substrates"] = len(SUBSTRATES)
N["n_other_epi"] = len(OTHER_EPI)
N["proteins_marchf8"] = {p: eff(p) for p in sorted(P.protein.unique())}
m = P[P.site == "MARCHF8"]
N["marchf8_module_n_p_below_1e5"] = int((m[m.group == "module"].p < 1e-5).sum())
N["marchf8_other_n_p_below_1e5"] = int((m[m.group == "other"].p < 1e-5).sum())
N["marchf8_substrate_n_p_below_1e5"] = int((m[m.group == "substrate"].p < 1e-5).sum())
N["marchf8_other_min_p"] = float(m[m.group == "other"].p.min())
# the module rule: the intestinal epithelial proteins on the panel with P < 1e-5 at rs11239528 are exactly MODULE
epi = m[m.protein.isin(MODULE + OTHER_EPI)]
if sorted(epi[epi.p < 1e-5].protein) != sorted(MODULE):
    raise RuntimeError(f"module rule fails: {sorted(epi[epi.p < 1e-5].protein)} against {sorted(MODULE)}")
N["n_epithelial"] = int(len(epi))
# rs2291428 (MARCHF8 p.Phe277Leu), which leads the EpCAM and GPA33 credible sets, and its LD with rs11239528
hv = pd.read_csv(RES / "haplotype_variant.tsv", sep="\t").iloc[0]
aa = hv.amino_acids.split("/")
N["rs2291428"] = {"protein_start": int(hv.protein_start), "ref_aa": aa[0], "alt_aa": aa[1],
                  "transcript": hv.transcript, "r2_eur": round(float(hv.r2), 2),
                  "ensembl_release": int(hv.ensembl_release)}

# module effects at the three sites and their mean
N["module_by_site"] = {}
for s in SITES:
    e = {p: eff(p, s) for p in MODULE + ["TFRC"]}
    N["module_by_site"][s] = {"proteins": e, "mean_module_beta": float(sum(e[p]["beta"] for p in MODULE) / len(MODULE))}

# gallstone disease
N["gallstones"] = {}
for _, r in G.iterrows():
    N["gallstones"].setdefault(r.site, {})[r.cohort] = {"beta": r.beta, "se": r.se, "p": r.p,
                                                       "or": math.exp(r.beta), "or_lo": math.exp(r.beta - 1.96 * r.se),
                                                       "or_hi": math.exp(r.beta + 1.96 * r.se)}
# case and control counts parsed from the GWAS Catalog study record (initial_sample_size)
note = G[G.cohort == "UKB"].note.iloc[0]
mc = re.fullmatch(r"([\d,]+) [^,]* cases, ([\d,]+) [^,]* controls", note)
if mc is None:
    raise RuntimeError(f"unexpected UK Biobank sample description: {note}")
N["ukb_cases"], N["ukb_controls"] = (int(x.replace(",", "")) for x in mc.groups())

# Open Targets credible sets
pq = C[C.kind == "ukbppp_pqtl"].set_index("target")
N["ukbppp"] = {t: {"lead": r.lead_rs, "lead_beta": r.lead_beta, "lead_p": r.lead_p, "var_beta": r.var_beta,
                   "n": int(r.n)} for t, r in pq.iterrows()}
k80 = C[(C.kind == "gallstone") & C.trait.str.contains("K80")].iloc[0]
N["ukb_k80_credible_set"] = {"lead": k80.lead_rs, "beta": k80.lead_beta, "p": k80.lead_p}
N["n_gallstone_credible_sets"] = int((C.kind == "gallstone").sum())
fg = C[(C.kind == "gallstone") & (C.projectId == "FINNGEN_R12")].iloc[0]
N["finngen_cases"], N["finngen_n"] = int(fg.n_cases), int(fg.n)
N["finngen_controls"] = N["finngen_n"] - N["finngen_cases"]
ced = C[(C.kind == "qtl_WASHC2C") & (C.projectId == "CEDAR")].iloc[0]
N["cedar_washc2c"] = {"biosample": ced.biosample, "lead": ced.lead_rs, "lead_beta": ced.lead_beta,
                      "lead_p": ced.lead_p, "var_beta": ced.var_beta, "var_p": ced.var_p, "n": int(ced.n)}
N["n_washc2c_qtl_credible_sets"] = int((C.kind == "qtl_WASHC2C").sum())
N["n_marchf8_qtl_credible_sets"] = int((C.kind == "qtl_MARCHF8").sum())
mq = C[C.kind == "qtl_MARCHF8"]
N["marchf8_qtl_biosamples"] = sorted(set(mq.biosample))
ba = C[(C.kind == "bile_acid_sulfate") & C.trait.str.startswith("Glycochenodeoxycholate")].iloc[0]
N["gcdca3s"] = {"lead": ba.lead_rs, "lead_beta": ba.lead_beta, "lead_p": ba.lead_p, "var_beta": ba.var_beta,
                "n": int(ba.n)}

# colocalisation
g = K[K.kind == "gallstone"]
N["coloc_gallstone"] = {"n_pairs": int(len(g)), "n_pairs_h4_ge_0.8": int((g.h4 >= 0.8).sum()),
                        "min_h4": float(g.h4.min()), "max_h4": float(g.h4.max()),
                        "max_h4_by_protein": {p: float(x.h4.max()) for p, x in g.groupby("protein")},
                        "n_gallstone_sets_per_protein": {p: int(len(x)) for p, x in g.groupby("protein")}}
b = K[(K.kind == "bile_acid_sulfate") & K.other_trait.str.startswith("Glycochenodeoxycholate")]
N["coloc_gcdca3s"] = {p: float(x.h4.max()) for p, x in b.groupby("protein")}
N["n_ba_sets_per_protein"] = {p: int(len(x)) for p, x in K[K.kind == "bile_acid_sulfate"].groupby("protein")}
N["coloc_n_eqtl_rows"] = int(K.kind.str.startswith("qtl_").sum())
h = K[K.kind == "cholesterol"]  # total and HDL cholesterol GWAS credible sets that colocalise with the protein sets
N["coloc_cholesterol"] = {"n_pairs": int(len(h)), "min_h4": float(h.h4.min()), "max_h4": float(h.h4.max()),
                          "n_sets_per_protein": {p: int(len(x)) for p, x in h.groupby("protein")},
                          "max_h4_by_protein": {p: float(x.h4.max()) for p, x in h.groupby("protein")}}

# GTEx v10
N["gtex_v10"] = {f"{r.gene}_{r.tissue}": {"nes": r.nes, "se": r.se, "p": r.p, "n": int(r.n)} for _, r in X.iterrows()}

# genome-wide hub scan
N["hubs"] = {"n_windows": int(len(H)), "n_all_six": int((H.n_prot == 6).sum()),
             "marchf8_n_prot": int(H[H.bin == "10:45Mb"].n_prot.iloc[0]),
             "marchf8_rank_by_n_prot": int((H.n_prot > H[H.bin == "10:45Mb"].n_prot.iloc[0]).sum() + 1),
             "n_windows_ge5": int((H.n_prot >= 5).sum())}

(HERE / "numbers.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(json.dumps({k: N[k] for k in ("hubs", "coloc_gallstone", "coloc_gcdca3s", "gcdca3s")}, indent=1))
