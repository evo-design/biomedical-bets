"""Step 2: are the plasma proteins tied to the NINJ1 locus in nanoparticle mass spectrometry unusually small?

Reads  the sheets written by 01_tables.py (ST1 protein groups, ST9 pQTLs), UniProt human Swiss-Prot and the Korff
       et al. 2025 contamination marker panels (Dataset EV3).
Writes results/hits.tsv            the NINJ1-locus trans protein groups with their canonical length
       results/universe.tsv        every measured protein group (missingness <= 30%) with a UniProt length
       results/clusters.tsv        median length of the targets of each trans cluster with >= 7 protein groups
       results/strat_medians.tsv   10,000 medians of stratum-matched control sets (resampling, below)
       results/numbers_02.json

Methods:
  * NINJ1-locus set: trans rows of ST9 whose lead variant lies within 1 Mb of chr9:93,122,219 (the NINJ1 3'-UTR
    proxy the study names). Background: ST1 protein groups with at most 30% missing values (missing.per.mac5 is in
    percent). Length: UniProt canonical length of the group's Swiss-Prot accession.
  * Stratified resampling: strata are quintiles of mean abundance x quintiles of missingness x tertiles of the number
    of precursors x a soluble-cytoplasmic flag (UniProt location includes "Cytoplasm", no transmembrane segment, no
    signal peptide); each control set draws one non-target protein from the stratum of every target.
  * Logistic regression: target ~ log length + sqrt(missingness) + mean + SD + log precursors + soluble flag
    (all standardised).
  * Nearest-neighbour matching: the 20 nearest non-targets on standardised technical features (sqrt missingness,
    mean, SD, log mean precursors), optionally within the same cytoplasmic class (UniProt "Cytoplasm" or "Cytosol",
    no transmembrane segment, no signal peptide); medians of 20,000 resampled sets.
  * Other trans clusters: ST9 trans rows binned by chromosome and 1 Mb of lead position; bins with >= 7 protein groups.
"""
import numpy as np
import pandas as pd
from statsmodels.discrete.discrete_model import Logit
from statsmodels.tools.tools import add_constant
from scipy.stats import fisher_exact, mannwhitneyu

from common import (KORFF, MAX_MISSING_PCT, MIN_CLUSTER, NINJ1_CHR, NINJ1_POS, RES, WINDOW, num, table, uniprot,
                    write_json)

out = {}
up = uniprot()
st1 = num(table("ST1"), ["missing.per.mac5", "mean.l2.mac5", "sd.l2.mac5", "num.pre.well1.mac5",
                         "num.pre.well2.mac5"])
st9 = table("ST9")
st9["chr"] = st9["Chromsome"].str.replace(r"\.0$", "", regex=True)
st9["pos"] = pd.to_numeric(st9["Position (hg38)"]).astype("int64")
out["st1_groups"] = len(st1)
out["uniprot_entries"] = len(up)
out["st9_rows"] = len(st9)

# ------------------------------------------------------------------ the NINJ1-locus trans targets
tr = st9[st9["cis/trans"] == "trans"]
nin = tr[(tr["chr"] == NINJ1_CHR) & ((tr["pos"] - NINJ1_POS).abs() <= WINDOW)]
hits = set(nin["Seer ID"])
out["trans_rows"] = len(tr)
out["trans_groups"] = tr["Seer ID"].nunique()
out["ninj1_rows"] = len(nin)
out["ninj1_groups"] = len(hits)
leads = nin.groupby("Variant ID").size().sort_values(ascending=False)
out["ninj1_lead_variants"] = len(leads)
out["ninj1_lead_counts"] = {k: int(v) for k, v in leads.items()}
out["ninj1_lead_gene_all_NINJ1"] = bool((nin["SYMBOL.lead"] == "NINJ1").all())
for w in (2_000_000, 5_000_000):
    ww = tr[(tr["chr"] == NINJ1_CHR) & ((tr["pos"] - NINJ1_POS).abs() <= w)]
    out[f"ninj1_groups_within_{w // 1_000_000}mb"] = ww["Seer ID"].nunique()
nn = num(nin.copy(), ["N", "EAF", "EAF - NFE (gnomAD)", "BETA", "LOG10P"])
out["ninj1_n_max"] = float(nn["N"].max())
out["ninj1_n_min"] = float(nn["N"].min())
out["ninj1_beta_median"] = float(nn["BETA"].median())
out["ninj1_log10p_max"] = float(nn["LOG10P"].max())
for v, g in nn.groupby("Variant ID"):
    out[f"lead_{v}_eaf"] = float(g["EAF"].iloc[0])
    out[f"lead_{v}_eaf_nfe"] = float(g["EAF - NFE (gnomAD)"].iloc[0])
    out[f"lead_{v}_ea"] = str(g["EA"].iloc[0])
out["ninj1_effect_positive"] = int((nn["BETA"] > 0).sum())
print(f"NINJ1-locus trans rows {len(nin)}, protein groups {len(hits)}, lead variants {dict(leads)}")
if len(hits) == 0:
    raise SystemExit("no NINJ1-locus trans rows found")

# ------------------------------------------------------------------ lengths and the background
st1["aa"] = st1["uniprotswissprot"].map(up["Length"])
st1["cyto"] = st1["uniprotswissprot"].map(up["cyto"])
st1["tm"] = st1["uniprotswissprot"].map(up["tm"])
st1["sig"] = st1["uniprotswissprot"].map(up["sig"])
st1["soluble"] = st1["cyto"].eq(True) & st1["tm"].eq(False) & st1["sig"].eq(False)
st1["npre"] = np.log1p(st1["num.pre.well1.mac5"].fillna(0) + st1["num.pre.well2.mac5"].fillna(0))
uni = st1[(st1["missing.per.mac5"] <= MAX_MISSING_PCT)].copy()
out["universe_groups"] = len(uni)
uni = uni[uni["aa"].notna()].copy()
uni["hit"] = uni["prot.id"].isin(hits)
h, o = uni[uni.hit], uni[~uni.hit]
ot = o[o["prot.id"].isin(set(tr["Seer ID"]))]
unmapped = sorted(hits - set(uni["prot.id"]))
out["hits_unmapped"] = unmapped
out["hits_n"] = len(h)
out["others_n"] = len(o)
out["other_trans_n"] = len(ot)
for key, d in (("hits", h), ("others", o), ("other_trans", ot)):
    out[f"{key}_median_aa"] = float(d.aa.median())
    out[f"{key}_q25_aa"] = float(d.aa.quantile(0.25))
    out[f"{key}_q75_aa"] = float(d.aa.quantile(0.75))
    out[f"{key}_le250"] = int((d.aa <= 250).sum())
    out[f"{key}_le250_pct"] = 100 * float((d.aa <= 250).mean())
out["hits_le300"] = int((h.aa <= 300).sum())
out["hits_max_aa"] = float(h.aa.max())
out["hits_min_aa"] = float(h.aa.min())
out["mwu_p_hits_vs_others"] = float(mannwhitneyu(h.aa, o.aa).pvalue)
out["mwu_p_hits_vs_other_trans"] = float(mannwhitneyu(h.aa, ot.aa).pvalue)
out["hits_soluble"] = int(h.soluble.sum())
out["others_soluble"] = int(o.soluble.sum())
out["hits_soluble_pct"] = 100 * out["hits_soluble"] / len(h)
out["others_soluble_pct"] = 100 * out["others_soluble"] / len(o)
for c in ["missing.per.mac5", "mean.l2.mac5", "sd.l2.mac5", "npre"]:
    out[f"hits_median_{c}"] = float(h[c].median())
    out[f"others_median_{c}"] = float(o[c].median())
print(f"hits n={len(h)} median {h.aa.median()} vs others n={len(o)} median {o.aa.median()} "
      f"P={out['mwu_p_hits_vs_others']:.3g}; other trans n={len(ot)} median {ot.aa.median()} "
      f"P={out['mwu_p_hits_vs_other_trans']:.3g}; <=250 aa {out['hits_le250']}")

lead_of = nin.set_index("Seer ID")["Variant ID"].to_dict()
ht = h[["prot.id", "hgnc_symbol", "uniprotswissprot", "aa", "soluble", "missing.per.mac5", "mean.l2.mac5"]].copy()
ht["lead_variant"] = ht["prot.id"].map(lead_of)
ht.sort_values("aa").to_csv(RES / "hits.tsv", sep="\t", index=False)
uni[["prot.id", "hgnc_symbol", "uniprotswissprot", "aa", "hit", "soluble", "missing.per.mac5", "mean.l2.mac5",
     "sd.l2.mac5", "npre"]].assign(other_trans=lambda d: d["prot.id"].isin(set(ot["prot.id"]))).to_csv(
    RES / "universe.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ (1) logistic regression with technical covariates
X = uni[["missing.per.mac5", "mean.l2.mac5", "sd.l2.mac5", "npre"]].astype(float).copy()
X["sqrt_missing"] = np.sqrt(X.pop("missing.per.mac5"))
X["soluble"] = uni["soluble"].astype(float)
X["log_aa"] = np.log(uni["aa"].astype(float))
X = (X - X.mean()) / X.std()
m0 = Logit(uni["hit"].astype(float), add_constant(X[["log_aa"]])).fit(disp=0)
m1 = Logit(uni["hit"].astype(float), add_constant(X)).fit(disp=0)
out["logit_unadj_coef"] = float(m0.params["log_aa"])
out["logit_unadj_p"] = float(m0.pvalues["log_aa"])
out["logit_adj_coef"] = float(m1.params["log_aa"])
out["logit_adj_se"] = float(m1.bse["log_aa"])
out["logit_adj_p"] = float(m1.pvalues["log_aa"])
out["logit_adj_soluble_coef"] = float(m1.params["soluble"])
out["logit_adj_soluble_p"] = float(m1.pvalues["soluble"])
print(f"logistic: log length coef {m1.params['log_aa']:.3f} (SE {m1.bse['log_aa']:.3f}) P {m1.pvalues['log_aa']:.3g}")

# ------------------------------------------------------------------ (2) stratified resampling
u2 = uni.copy()
u2["q_mean"] = pd.qcut(u2["mean.l2.mac5"], 5, labels=False, duplicates="drop")
u2["q_miss"] = pd.qcut(u2["missing.per.mac5"].rank(method="first"), 5, labels=False)
u2["q_pre"] = pd.qcut(u2["npre"].rank(method="first"), 3, labels=False)
u2["stratum"] = u2[["q_mean", "q_miss", "q_pre"]].astype(str).agg("_".join, axis=1) + "_" + u2["soluble"].astype(str)
rng = np.random.default_rng(160)
pools = {s: g[~g.hit].aa.to_numpy() for s, g in u2.groupby("stratum")}
hs = u2[u2.hit]
empty = [s for s in hs.stratum if len(pools.get(s, [])) == 0]
if empty:
    raise ValueError(f"target strata with no controls: {empty}")
B = 10000
meds = np.empty(B)
for b in range(B):
    meds[b] = np.median([rng.choice(pools[s]) for s in hs.stratum])
obs = float(hs.aa.median())
out["strat_draws"] = B
out["strat_median_of_medians"] = float(np.median(meds))
out["strat_lo95"] = float(np.quantile(meds, 0.025))
out["strat_hi95"] = float(np.quantile(meds, 0.975))
out["strat_min"] = float(meds.min())
out["strat_le_obs"] = int((meds <= obs).sum())
out["strat_min_pool"] = int(min(len(pools[s]) for s in hs.stratum))
pd.DataFrame({"median_aa": meds}).to_csv(RES / "strat_medians.tsv", sep="\t", index=False)
print(f"stratified resampling: median of medians {np.median(meds):.1f} "
      f"({out['strat_lo95']:.1f}-{out['strat_hi95']:.1f}); <= {obs}: {out['strat_le_obs']} of {B}")

# ------------------------------------------------------------------ (3) nearest-neighbour matching
st1n = st1.copy()


def cyto_nn(a):
    if not isinstance(a, str) or a not in up.index:
        return np.nan
    r = up.loc[a]
    cc, tm, sp = r["Subcellular location [CC]"], r["Transmembrane"], r["Signal peptide"]
    return float(("Cytoplasm" in cc or "Cytosol" in cc) and tm == "" and sp == "")


acc = st1n["uniprotswissprot"].map(lambda a: a.split(";")[0] if isinstance(a, str) and a else None)
st1n["len"] = acc.map(lambda a: float(up.loc[a, "Length"]) if a in up.index else np.nan)
st1n["cyto_nn"] = acc.map(cyto_nn)
st1n["prec"] = np.log1p(st1n[["num.pre.well1.mac5", "num.pre.well2.mac5"]].mean(axis=1))
st1n["sqmiss"] = np.sqrt(st1n["missing.per.mac5"])
dd = st1n.dropna(subset=["len", "cyto_nn", "sqmiss", "mean.l2.mac5", "sd.l2.mac5", "prec"]).copy()
H = dd[dd["prot.id"].isin(hits)]
C = dd[~dd["prot.id"].isin(hits)]
out["nn_hits"] = len(H)
out["nn_controls"] = len(C)
out["nn_hits_cyto_pct"] = 100 * float(H["cyto_nn"].mean())
out["nn_controls_cyto_pct"] = 100 * float(C["cyto_nn"].mean())
rng = np.random.default_rng(266)
feature_sets = {"base": ["sqmiss", "mean.l2.mac5", "sd.l2.mac5"],
                "prec": ["sqmiss", "mean.l2.mac5", "sd.l2.mac5", "prec"]}
for name, f in feature_sets.items():
    for exact in (False, True):
        Z = (dd[f] - dd[f].mean()) / dd[f].std()
        zH, zC = Z.loc[H.index].values, Z.loc[C.index].values
        idx = []
        for i, hh in enumerate(H.index):
            dist = np.sqrt(((zC - zH[i]) ** 2).sum(1))
            if exact:
                dist[C["cyto_nn"].values != H.loc[hh, "cyto_nn"]] = np.inf
            idx.append(np.argsort(dist)[:20])
        lens = C["len"].values[np.array(idx)]
        draws = rng.integers(0, 20, size=(20000, len(H)))
        mm = np.median(lens[np.arange(len(H))[None, :], draws], axis=1)
        key = f"nn_{name}_{'cyto' if exact else 'any'}"
        out[f"{key}_pooled_median"] = float(np.median(lens))
        out[f"{key}_resampled_median"] = float(np.median(mm))
        out[f"{key}_min"] = float(mm.min())
        out[f"{key}_le_obs"] = int((mm <= obs).sum())
        print(f"nearest neighbours {key}: pooled median {np.median(lens):.0f}, resampled {np.median(mm):.0f}, "
              f"min {mm.min():.0f}, <= {obs}: {(mm <= obs).sum()} of 20000")
out["nn_draws"] = 20000

# ------------------------------------------------------------------ (4) other trans clusters in the same study
st9t = tr.copy()
st9t["bin"] = st9t["chr"] + ":" + (st9t["pos"] // 1_000_000).astype(str)
len_all = st1n.set_index("prot.id")["len"]
rows = []
for b, g in st9t.groupby("bin"):
    ids = set(g["Seer ID"])
    if len(ids) < MIN_CLUSTER:
        continue
    ll = len_all.reindex(sorted(ids)).dropna()
    lead = g["SYMBOL.lead"].value_counts().index[0]
    rows.append(dict(bin=b, lead_gene=lead, groups=len(ids), with_length=len(ll), median_aa=float(ll.median()),
                     ninj1=(b == f"{NINJ1_CHR}:{NINJ1_POS // 1_000_000}")))
cl = pd.DataFrame(rows).sort_values("median_aa")
cl.to_csv(RES / "clusters.tsv", sep="\t", index=False)
print(cl.to_string(index=False))
oc = cl[~cl.ninj1]
out["clusters_n"] = len(cl)
out["other_clusters_n"] = len(oc)
out["other_clusters_min_median"] = float(oc.median_aa.min())
out["other_clusters_max_median"] = float(oc.median_aa.max())
out["ninj1_cluster_groups"] = int(cl[cl.ninj1].groups.iloc[0])
out["ninj1_cluster_median"] = float(cl[cl.ninj1].median_aa.iloc[0])
for r in cl.itertuples():
    out[f"cluster_{r.lead_gene}_median"] = r.median_aa
    out[f"cluster_{r.lead_gene}_groups"] = r.groups

# ------------------------------------------------------------------ (5) blood-cell contamination markers (Korff 2025)
mk = {}
for sh in ["Platelets", "Erythrocytes", "PBMCs"]:
    d = pd.read_excel(KORFF, sheet_name=sh, header=0)
    mk[sh] = set(a for x in d["Majority protein ID"].dropna().astype(str) for a in x.split(";"))
    out[f"markers_panel_{sh}_rows"] = len(d)
allm = set().union(*mk.values())
uni["marker"] = uni["uniprotswissprot"].isin(allm)
tab = pd.crosstab(uni.hit, uni.marker)
orr, pf = fisher_exact(tab.values)
out["markers_in_universe"] = int(uni.marker.sum())
out["markers_among_hits"] = int((uni.hit & uni.marker).sum())
out["markers_fisher_or"] = float(orr)
out["markers_fisher_p"] = float(pf)
out["marker_hits"] = sorted(uni[uni.hit & uni.marker].hgnc_symbol)
hx, ox = uni[uni.hit & ~uni.marker], uni[~uni.hit & ~uni.marker]
out["nomarker_hits_n"] = len(hx)
out["nomarker_others_n"] = len(ox)
out["nomarker_hits_median_aa"] = float(hx.aa.median())
out["nomarker_others_median_aa"] = float(ox.aa.median())
out["nomarker_mwu_p"] = float(mannwhitneyu(hx.aa, ox.aa).pvalue)
print(f"contamination markers among targets {out['markers_among_hits']} (OR {orr:.2f}, P {pf:.2g}); without them "
      f"{hx.aa.median()} vs {ox.aa.median()} P {out['nomarker_mwu_p']:.3g}")

write_json(out, RES / "numbers_02.json")
