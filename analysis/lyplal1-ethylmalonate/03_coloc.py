"""Step 03: does the ethylmalonate signal share a causal variant with expression of LYPLAL1 or its neighbours?

Approximate Bayes factor colocalisation (Giambartolomei et al. 2014) of CLSA plasma ethylmalonate against
eQTL Catalogue gene-expression summary statistics for eleven GTEx v8 tissues, for LYPLAL1, LYPLAL1-DT and LYPLAL1-AS1,
over the variants the two files share within +-300 kb of rs12080335. Priors p1 = p2 = 1e-4, p12 = 1e-5; prior effect
standard deviation 0.15 for both traits; single causal variant per trait (the method's assumption).

Writes results/coloc.tsv and results/numbers_03.json.
"""
import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import logsumexp

from common import DL, GENES, POS, RESULTS, WINDOW, dump, load_gwas

P1, P2, P12, SD = 1e-4, 1e-4, 1e-5, 0.15
DATASETS = ["QTD000116", "QTD000121", "QTD000141", "QTD000216", "QTD000241", "QTD000261", "QTD000266", "QTD000271",
            "QTD000281", "QTD000341", "QTD000356"]


def log_abf(beta, se, w=SD ** 2):
    """Wakefield's log approximate Bayes factor for each variant."""
    v = se ** 2
    r = w / (v + w)
    return 0.5 * np.log(1 - r) + 0.5 * r * (beta / se) ** 2


def coloc(l1, l2):
    """Posterior probabilities of H0-H4 from per-variant log ABFs of two traits (same variants, same order)."""
    s1, s2, s12 = logsumexp(l1), logsumexp(l2), logsumexp(l1 + l2)
    d = s12 - s1 - s2
    lh3 = s1 + s2 + np.log1p(-np.exp(d)) if d < 0 else -np.inf   # sum over pairs of different variants
    lh = np.array([0.0, np.log(P1) + s1, np.log(P2) + s2, np.log(P1) + np.log(P2) + lh3, np.log(P12) + s12])
    return np.exp(lh - logsumexp(lh))


meta = pd.read_csv(DL / "eqtlcat" / "tabix_ftp_paths.tsv", sep="\t", dtype=str)
meta = meta[meta.dataset_id.isin(DATASETS) & (meta.quant_method == "ge")].set_index("dataset_id")
if len(meta) != len(DATASETS):
    raise SystemExit(f"{len(meta)} of {len(DATASETS)} datasets in the path table")
if not (meta.study_label == "GTEx").all():
    raise SystemExit("unexpected study labels: " + ", ".join(meta.study_label.unique()))

em = load_gwas("clsa_ethylmalonate")
em = em[(em.pos >= WINDOW[0]) & (em.pos <= WINDOW[1])]
rows = []
for q in DATASETS:
    e = pd.read_csv(DL / "eqtlcat" / f"{q}.tsv", sep="\t", dtype={"chromosome": str, "ref": str, "alt": str})
    if e.empty:
        raise SystemExit(f"empty eQTL extract {q}")
    e = e.dropna(subset=["beta", "se"])
    e = e[(e.position >= WINDOW[0]) & (e.position <= WINDOW[1])]
    for gid, g in e.groupby("gene_id"):
        m = g.merge(em, left_on="position", right_on="pos", suffixes=("_eq", "_em"))
        ok = ((m.alt == m.ea) & (m.ref == m.oa)) | ((m.alt == m.oa) & (m.ref == m.ea))
        m = m[ok].drop_duplicates(subset=["position", "ref", "alt"]).sort_values("position")
        if len(m) < 100:
            print(f"WARNING {q} {GENES[gid]}: only {len(m)} shared variants")
        pp = coloc(log_abf(m.beta_em.values, m.se_em.values), log_abf(m.beta_eq.values, m.se_eq.values))
        r = g[g.position == POS]
        r = r[((r.alt == "C") & (r.ref == "T")) | ((r.alt == "T") & (r.ref == "C"))]
        z_c = (r.beta.iloc[0] / r.se.iloc[0]) * (1 if r.alt.iloc[0] == "C" else -1) if len(r) == 1 else np.nan
        rows.append({"dataset": q, "tissue": meta.loc[q, "tissue_label"], "n_samples": int(meta.loc[q, "sample_size"]),
                     "gene": GENES[gid], "gene_id": gid, "n_variants": len(m), "eqtl_min_p": g.pvalue.min(),
                     "z_index_C": z_c, "p_index": (2 * stats.norm.sf(abs(z_c))) if np.isfinite(z_c) else np.nan,
                     "PP0": pp[0], "PP1": pp[1], "PP2": pp[2], "PP3": pp[3], "PP4": pp[4]})
co = pd.DataFrame(rows).sort_values(["gene", "PP4"], ascending=[True, False])
co.to_csv(RESULTS / "coloc.tsv", sep="\t", index=False, float_format="%.4g")

num = {"coloc_p1": P1, "coloc_p2": P2, "coloc_p12": P12, "coloc_prior_sd": SD, "coloc_pp4_threshold": 0.8,
       "coloc_n_tissues": len(DATASETS)}
C = co.set_index(["gene", "tissue"])
ly = co[co.gene == "LYPLAL1"]
num["coloc_lyplal1_n_tissues"] = len(ly)
num["coloc_lyplal1_n_pp4_gt_0.8"] = int((ly.PP4 > 0.8).sum())
for t, key in (("artery (tibial)", "artery"), ("fibroblast", "fibroblast"), ("liver", "liver"),
               ("kidney (cortex)", "kidney"), ("muscle", "muscle")):
    num[f"coloc_lyplal1_{key}_pp4"] = round(float(C.loc[("LYPLAL1", t), "PP4"]), 3)
    num[f"coloc_lyplal1_{key}_pp3"] = round(float(C.loc[("LYPLAL1", t), "PP3"]), 3)
rest = ly[~ly.tissue.isin(["artery (tibial)", "fibroblast"])]
num["coloc_lyplal1_other_max_pp4"] = round(float(rest.PP4.max()), 3)
num["coloc_lyplal1_other_max_pp4_tissue"] = rest.loc[rest.PP4.idxmax(), "tissue"]
num["coloc_n_variants_min"] = int(co.n_variants.min())
num["coloc_n_variants_max"] = int(co.n_variants.max())
num["coloc_n_variants_lyplal1_median"] = int(ly.n_variants.median())
num["eqtlcat_lyplal1_fibroblast_z_index"] = round(float(C.loc[("LYPLAL1", "fibroblast"), "z_index_C"]), 2)
num["eqtlcat_lyplal1_fibroblast_p_index"] = float(f"{C.loc[('LYPLAL1', 'fibroblast'), 'p_index']:.2g}")
num["eqtlcat_lyplal1_fibroblast_min_p"] = float(f"{C.loc[('LYPLAL1', 'fibroblast'), 'eqtl_min_p']:.2g}")
num["eqtlcat_lyplal1_artery_z_index"] = round(float(C.loc[("LYPLAL1", "artery (tibial)"), "z_index_C"]), 2)
# index-variant P values in tissues where the eQTL Catalogue and the GTEx portal disagree most
for (gname, t), key in {("LYPLAL1", "esophagus (mucosa)"): "lyplal1_esophagus", ("LYPLAL1", "thyroid"): "lyplal1_thyroid",
                        ("LYPLAL1-DT", "artery (tibial)"): "lyplal1_dt_artery"}.items():
    num[f"eqtlcat_{key}_p_index"] = float(f"{C.loc[(gname, t), 'p_index']:.2g}")
for gname, key in (("LYPLAL1-DT", "lyplal1_dt"), ("LYPLAL1-AS1", "lyplal1_as1")):
    s = co[co.gene == gname]
    num[f"coloc_{key}_n_tissues"] = len(s)
    num[f"coloc_{key}_tissues"] = sorted(s.tissue.tolist())
    num[f"coloc_{key}_max_pp4"] = round(float(s.PP4.max()), 3) if len(s) else None
    num[f"coloc_{key}_max_pp4_tissue"] = s.loc[s.PP4.idxmax(), "tissue"] if len(s) else None
    num[f"coloc_{key}_n_pp4_gt_0.8"] = int((s.PP4 > 0.8).sum())
    for t in s.tissue:
        k = t.replace(" (tibial)", "").replace(" (cortex)", "").replace(" (visceral)", "_visceral").replace(" (mucosa)", "")
        num[f"coloc_{key}_{k}_pp4"] = round(float(C.loc[(gname, t), "PP4"]), 3)
        num[f"coloc_{key}_{k}_pp3"] = round(float(C.loc[(gname, t), "PP3"]), 3)
dump(num, "numbers_03.json")
pd.set_option("display.width", 200)
print(co.round(3).to_string(index=False))
