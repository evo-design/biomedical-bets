"""Collect every number shown on the page into numbers.json (values at full precision; the page rounds them)."""
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import HERE, RES

al = pd.read_csv(RES / "allelic_series.tsv", sep="\t")
ra = pd.read_csv(RES / "ratios.tsv", sep="\t")
co = pd.read_csv(RES / "coloc.tsv", sep="\t")
top = pd.read_csv(RES / "top_variants.tsv", sep="\t")
rep = pd.read_csv(RES / "replication.tsv", sep="\t")
cat = pd.read_csv(RES / "catalog_rows.tsv", sep="\t")
gt = pd.read_csv(RES / "gtex_eqtl.tsv", sep="\t")
ld = pd.read_csv(RES / "ld.tsv", sep="\t")
ld1 = pd.read_csv(RES / "ld_1kg_eur.tsv", sep="\t")
jt = pd.read_csv(RES / "joint.tsv", sep="\t")
rld = pd.read_csv(RES / "ratios_ld.tsv", sep="\t")
sn = pd.read_csv(RES / "study_n.tsv", sep="\t").set_index("acc")


def n_of(acc):
    return int(sn.loc[acc, "n"])


def eff(r):
    return {"beta": r.beta, "se": r.se, "z": r.z, "p": r.p, "eaf": r.eaf, "eaf_pct": 100 * r.eaf}


N = {"ukb_n": n_of("GCST90470895")}
N["series"] = {f"{r.lead}_{r.protein}": eff(r) for r in al.itertuples()}
u = al[(al.lead == "rs2685412") & (al.protein == "TNC")].iloc[0]
N["tnc_variance_explained_pct"] = 100 * 2 * u.eaf * (1 - u.eaf) * u.beta ** 2  # SD scale, so var(TNC) = 1
N["series_inverse_counts"] = {lig: int(((al.protein == lig) & (al.beta > 0)).sum()) for lig in ["TNC", "MATN2", "TNN"]}
N["series_inverse_total"] = sum(N["series_inverse_counts"].values())
N["series_comparisons"] = 3 * al.lead.nunique()
N["ratios"] = {f"{r.ligand}_{r.lead}": {"ratio": r.ratio, "se": r.se} for r in ra.itertuples()}
N["ratio_summary"] = {lig: {"ivw": g.ivw.iloc[0], "ivw_se": g.ivw_se.iloc[0], "Q": g.Q.iloc[0], "pQ": g.pQ.iloc[0],
                            "min": g.ratio.min(), "max": g.ratio.max()} for lig, g in ra.groupby("ligand")}
N["coloc"] = {f"{r.trait1}_{r.trait2}": {"PP3": r.PP3, "PP4": r.PP4, "nsnps": int(r.nsnps)} for r in co.itertuples()}
N["top"] = {r.protein: {"rsid": r.top_rsid, "z": r.top_z, "n_variants": int(r.n_variants),
                        "n_p_lt_5e8": int(r.n_p_lt_5e8)} for r in top.itertuples()}
ok = rep[rep.status == "ok"]
N["replication"] = {f"{r.cohort}_{r.protein}_{r.variant}": dict(eff(r), n=int(r.n)) for r in ok.itertuples()}
N["catalog"] = {f"{r.acc}_{r.variant}": {"beta": r.beta, "p": r.p, "n": int(r.n), "allele": r.allele}
                for r in cat.itertuples()}
f = cat[(cat.acc == "GCST90249798") & (cat.variant == "rs2685412")].iloc[0]
N["fenland_rs2685412_G_beta"] = -f.beta if f.allele == "C" else f.beta  # rs2685412 is C/G; the page reports G
s = gt[(gt.gene == "SCARA5")]
N["gtex"] = {f"{r.release}_{r.gene}_{r.tissue}": {"nes": r.nes, "p": r.p} for r in gt.itertuples()}
N["gtex_scara5"] = {rel: {"n_tissues": int((s.release == rel).sum()), "n_negative": int(((s.release == rel) &
                                                                                         (s.nes < 0)).sum()),
                          "nes_min": s[s.release == rel].nes.min(), "nes_max": s[s.release == rel].nes.max()}
                    for rel in ["v8", "v10"]}
N["ld"] = {f"{r.variant1}_{r.variant2}": r.r2 for r in ld.itertuples()}
N["ld_dprime"] = {f"{r.variant1}_{r.variant2}": r.d_prime for r in ld.itertuples()}
N["ld_1kg_eur"] = {f"{r.variant1}_{r.variant2}": {"r": r.r, "r2": r.r2} for r in ld1.itertuples()}
N["kg_eur_n"] = int(ld1.n_haplotypes.iloc[0]) // 2
N["joint"] = {f"{r.lead}_{r.protein}": {"beta_joint": r.beta_joint, "z_joint": r.z_joint} for r in jt.itertuples()}
N["ratio_ld"] = {r.ligand: {"gls": r.gls, "gls_se": r.gls_se, "Q": r.Q_gls, "pQ": r.pQ_gls} for r in rld.itertuples()}
N["n_genes_window"] = len(pd.read_csv(RES / "genes.tsv", sep="\t"))

with open(HERE / "numbers.json", "w") as f:
    json.dump(N, f, indent=1, sort_keys=True)
    f.write("\n")
print(json.dumps({k: N[k] for k in ["series_inverse_counts", "ratio_summary", "ratio_ld", "gtex_scara5", "ld"]}, indent=1))
