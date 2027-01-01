"""Collect every number shown on the tspan14-type1-proteins page into numbers.json (reads results/ only)."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.stats import binomtest

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import AD2_RS, AD_RS, CD_RS, GENE, HERE, LEAD_RS, TOPO, YANG_RS, read_tsv  # noqa: E402


def r(x, k=3):
    return float(round(float(x), k))


def sig(x, k=2):
    return float(f"{float(x):.{k - 1}e}")


N = {}

# --- topology of the 25 targets
T = read_tsv("topology_tests.tsv")
t = T[T.locus == GENE].set_index("feature")
N["topology"] = {f: {"k": int(t.loc[f, "k"]), "n": int(t.loc[f, "n"]), "K_bg": int(t.loc[f, "K_bg"]),
                     "N_bg": int(t.loc[f, "N_bg"]), "OR": r(t.loc[f, "OR"], 1), "p": sig(t.loc[f, "p"]),
                     "bg_pct": r(100 * t.loc[f, "K_bg"] / t.loc[f, "N_bg"], 1)}
                 for f in ("typeI", "typeI_ft")}
N["topology"]["non_typeI"] = t.loc["typeI", "out"].split(";")
N["topology"]["typeI_targets"] = t.loc["typeI", "in"].split(";")
bg = read_tsv("background.tsv").set_index("symbol")["class"]
N["known_substrates_measured"] = {s: bool(s in bg.index) for s in ("NOTCH1", "APP", "TREM2", "GP6")}

# --- measured panel (Loya et al. protein studies in the GWAS Catalog)
P = read_tsv("panel.tsv").iloc[0]
N["panel"] = {"n_studies": int(P.n_studies), "n_symbols": int(P.n_symbols)}

# --- hotspots
H = read_tsv("hotspots.tsv")
nm = H[~H.mhc].copy()
me = nm[nm.locus == GENE].iloc[0]
oth = nm[nm.locus != GENE]
nxt = oth.sort_values(TOPO).iloc[-1]
N["hotspots"] = {"n_all": int(len(H)), "n_nonmhc": int(len(nm)), "share": r(me[TOPO], 2), "n_targets": int(me.n),
                 "rank": int((nm[TOPO] > me[TOPO]).sum()) + 1, "rank_all": int((H[TOPO] > me[TOPO]).sum()) + 1,
                 "next_share": r(nxt[TOPO], 2), "next_chr": int(nxt.chr), "next_n": int(nxt.n),
                 "median_share": r(nm[TOPO].median(), 2), "peak": int(me.peak)}

# --- clearance-receptor hotspots
O = read_tsv("overlap.tsv").iloc[0]
N["overlap"] = {"shared_ASGR1": int(O.shared_ASGR1), "shared_MRC1": int(O.shared_MRC1),
                "shared_either": int(O.shared_either), "n_unshared": int(O.n_unshared),
                "unshared_typeI": int(O.unshared_topo), "unshared": O.unshared.split(";"),
                "ref_union_n": int(O.ref_union_n), "ref_union_typeI": int(O.ref_union_topo),
                "ref_union_pct": r(100 * O.ref_union_topo / O.ref_union_n, 1), "fisher_p": sig(O.fisher_p),
                "ASGR1_pct": r(100 * O.ASGR1_topo_share, 1), "MRC1_pct": r(100 * O.MRC1_topo_share, 1),
                "n_ASGR1": int(O.n_ASGR1), "n_MRC1": int(O.n_MRC1)}

# --- direction at the lead and the disease alleles
D = read_tsv("direction.tsv").set_index("target")
dirn = {}
for lab, rs in (("lead", LEAD_RS), ("ad", AD_RS), ("cd", CD_RS)):
    b = D[f"{lab}_beta"]
    up = int((b > 0).sum())
    dirn[lab] = {"snp": rs, "allele": D[f"{lab}_allele"].iloc[0], "eaf": r(D[f"{lab}_eaf"].median(), 3),
                 "eaf_pct": r(100 * D[f"{lab}_eaf"].median(), 1), "n_up": up, "n_down": int((b < 0).sum()),
                 "down_list": sorted(b.index[b < 0]), "binom_p": sig(binomtest(up, len(b), 0.5).pvalue),
                 "n_p5e8": int((D[f"{lab}_p"] <= 5e-8).sum()),
                 "max_p": sig(D[f"{lab}_p"].max()),
                 "targets": {p: {"beta": r(x[f"{lab}_beta"], 3), "se": r(x[f"{lab}_se"], 4), "z": r(x[f"{lab}_z"], 1),
                                 "p": sig(x[f"{lab}_p"])} for p, x in D.iterrows()}}
    up_beta = b[b > 0]
    dirn[lab]["beta_min_up"] = r(up_beta.min(), 3)
    dirn[lab]["beta_max_up"] = r(up_beta.max(), 3)
    dirn[lab]["beta_median"] = r(b.median(), 3)
N["direction"] = dirn
N["direction"]["corr_lead_ad"] = r(np.corrcoef(D.lead_z, D.ad_z)[0, 1], 2)
N["direction"]["corr_lead_cd"] = r(np.corrcoef(D.lead_z, D.cd_z)[0, 1], 2)

# --- replication
R = read_tsv("replication_summary.tsv").set_index("cohort")
RR = read_tsv("replication.tsv")
N["replication"] = {c: {"n": int(R.loc[c, "n_assays"]), "n_targets": int(R.loc[c, "n_targets"]),
                        "concordant": int(R.loc[c, "n_concordant"]), "binom_p": sig(R.loc[c, "binom_p"]),
                        "concordant_p05": int(R.loc[c, "n_concordant_p05"]),
                        "stouffer_z": r(R.loc[c, "stouffer_z"], 2), "stouffer_p": sig(R.loc[c, "stouffer_p"]),
                        "obs_exp": r(R.loc[c, "obs_exp"], 2),
                        "targets_concordant": int(R.loc[c, "n_targets_concordant"]),
                        "stouffer_z_targets": r(R.loc[c, "stouffer_z_targets"], 2),
                        "stouffer_p_targets": sig(R.loc[c, "stouffer_p_targets"]),
                        "eaf": r(RR[RR.cohort == c].eaf.median(), 3),
                        "n_min": int(RR[RR.cohort == c].n.min()), "n_max": int(RR[RR.cohort == c].n.max()),
                        "expected_absz_min": r(RR[RR.cohort == c].expected_z.abs().min(), 1),
                        "expected_absz_max": r(RR[RR.cohort == c].expected_z.abs().max(), 1),
                        "assays": {f"{x.target}_{x.accession}": {"target": x.target, "beta": r(x.beta, 3),
                                                                 "z": r(x.z, 2), "p": sig(x.p),
                                                                 "expected_z": r(x.expected_z, 1),
                                                                 "concordant": bool(x.concordant)}
                                   for x in RR[RR.cohort == c].itertuples()}}
                   for c in R.index}

# --- blood eQTLs
Q = read_tsv("eqtlgen.tsv")
N["eqtlgen"] = {f"{x.SNP}_{x.GeneSymbol}": {"z": r(x.Zscore, 1), "p": sig(x.Pvalue), "allele": x.AssessedAllele,
                                             "n": int(x.NrSamples)} for x in Q.itertuples()}

# --- Open Targets: QTL overlap and disease colocalization
B = read_tsv("clpp_best.tsv")
piv = B.pivot_table(index="target", columns="qtl_gene", values="clpp", aggfunc="max").fillna(0.0)
top = piv.idxmax(axis=1)
oth = piv.drop(columns=[GENE])
N["clpp"] = {"n_targets_with_sets": int(len(piv)), "n_ge01": int((piv[GENE] >= 0.1).sum()),
             "n_top": int((top == GENE).sum()),
             "values": {k: r(v, 3) for k, v in piv[GENE].sort_values(ascending=False).items()},
             "max_other_gene": r(oth.max().max(), 3), "max_other_gene_name": str(oth.max().idxmax()),
             "max_other_target": str(oth[oth.max().idxmax()].idxmax()),
             "max_PRXL2A": r(piv["PRXL2A"].max(), 3) if "PRXL2A" in piv else 0.0}
bt = B[B.qtl_gene == GENE].set_index("target")
N["clpp"]["tspan14_n_shared"] = {k: int(v) for k, v in bt.n_shared.items()}
N["clpp"]["tspan14_study_types"] = {k: int(v) for k, v in bt.studyType.value_counts().items()}
N["clpp"]["n_eqtl"] = int((bt.studyType == "eqtl").sum())
N["clpp"]["n_splice_or_usage"] = int(bt.studyType.isin(["sqtl", "tuqtl", "scsqtl", "sctuqtl"]).sum())
N["clpp"]["n_set_choice_disease"] = int((B.drop_duplicates("target").set_choice == "disease H4").sum())
# every target credible set, not only the one kept per target
BS = read_tsv("clpp_by_set.tsv")
ps = BS.pivot_table(index=["target", "credibleSetId_t"], columns="qtl_gene", values="clpp", aggfunc="max").fillna(0.0)
tops = ps.idxmax(axis=1)
N["clpp"]["by_set"] = {"n_sets": int(len(ps)), "n_top": int((tops == GENE).sum()),
                       "max_tspan14": r(ps[GENE].max(), 3), "max_tspan14_target": str(ps[GENE].idxmax()[0]),
                       "exceptions": {f"{t}": {"gene": str(tops[(t, s)]), "clpp": r(ps.loc[(t, s)].max(), 3),
                                               "tspan14": r(ps.loc[(t, s), GENE], 3)}
                                      for (t, s) in ps.index[tops != GENE]}}

C = read_tsv("disease_coloc.tsv")
# Alzheimer's: any trait naming it; Crohn's or IBD: the two disease traits only (pleiotropy traits left out)
C["disease"] = np.where(C.o_traitFromSource.str.contains(r"(?i)alzheimer"), "ad",
                        np.where(C.o_traitFromSource.isin(["Crohn's disease", "Inflammatory bowel disease"]), "ibd", ""))
C = C[C.disease != ""]
N["disease_coloc"] = {}
for dz, g in C.groupby("disease"):
    mx = g.groupby("gene").h4.max()
    strong = g[g.h4 >= 0.8]
    N["disease_coloc"][dz] = {"n_rows": int(len(g)), "n_targets_h4_08": int((mx >= 0.8).sum()),
                              "targets_h4_08": sorted(mx.index[mx >= 0.8]),
                              "h4_min": r(mx[mx >= 0.8].min(), 3), "h4_max": r(mx.max(), 3),
                              "sign_values": sorted(set(float(x) for x in strong.betaRatioSignAverage.dropna()))}
both = set(N["disease_coloc"]["ad"]["targets_h4_08"]) | set(N["disease_coloc"]["ibd"]["targets_h4_08"])
N["disease_coloc"]["n_targets_any"] = len(both)

# --- linkage disequilibrium and the disease GWAS rows
L = read_tsv("ld.tsv")
N["ld"] = {f"{x.snp_a}_{x.snp_b}": r(x.r2, 3) for x in L.itertuples()}
A = read_tsv("disease_alleles.tsv")


def gw(rs, author, trait):
    b = A[(A.SNPS == rs) & A["FIRST AUTHOR"].str.startswith(author) & (A["DISEASE/TRAIT"] == trait)]
    b = b.sort_values("P").iloc[0]
    return {"allele": b["STRONGEST SNP-RISK ALLELE"], "or": r(b["OR or BETA"], 2), "p": sig(b.P),
            "raf": r(b["RISK ALLELE FREQUENCY"], 3), "raf_pct": r(100 * float(b["RISK ALLELE FREQUENCY"]), 1)}


N["gwas"] = {"ad": gw(AD_RS, "Bellenguez", "Alzheimer's disease"), "cd": gw(CD_RS, "Liu JZ", "Crohn's disease")}
N["snps"] = {"lead": LEAD_RS, "ad": AD_RS, "ad2": AD2_RS, "cd": CD_RS, "yang": YANG_RS}
N["n_targets"] = int(len(D))
N["ukbppp_n"] = {"min": int(D.n.min()), "max": int(D.n.max())}
N["window_kb"] = 250

(HERE / "numbers.json").write_text(json.dumps(N, indent=1, sort_keys=True) + "\n")
print(json.dumps({k: N[k] for k in ("topology", "hotspots", "overlap", "clpp")}, indent=1, sort_keys=True)[:4000])
