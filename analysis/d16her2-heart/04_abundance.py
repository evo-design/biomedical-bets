#!/usr/bin/env python3
"""Absolute d16HER2 RNA in tumours and heart, with normalisations matched between TCGA and GTEx.

Per sample (GTEx and TCGA samples present in both Snaptron and the Toil recompute):
- ERBB2 TPM from Toil RSEM (TCGA and GTEx processed by one pipeline);
- d16HER2 TPM equivalent = ERBB2 TPM x the sample's junction share (results/sample_shares.tsv.gz, >= 20 reads);
- housekeeping-scaled versions: TPM divided by the geometric mean TPM of 11 housekeeping genes (common.HOUSEKEEPING),
  because a few very abundant transcripts in heart lower every other gene's TPM;
- recount3 version: ERBB2 junction reads (skip + mean inclusion) and skip reads per million junction reads of the
  sample (Snaptron junction_coverage), which does not depend on read length to first order.
Groups: GTEx heart atrial appendage, left ventricle, aorta, breast; TCGA-BRCA by clinical HER2 category; TCGA primary
tumours with ERBB2 amplification (GISTIC2 = 2) and without (GISTIC2 0 or 1), by project and pooled.
Ratios of group medians (tumour over heart) with bootstrap 95% CIs (2,000 resamples of samples within each group).
Outputs: results/abundance_samples.tsv.gz, abundance_groups.tsv, abundance_ratios.tsv, results/n04.json
"""
import json
from common import *

rng = np.random.default_rng(SEED)
S = pd.read_csv(RES / "sample_shares.tsv.gz", sep="\t", low_memory=False)
S = S[S.source.isin(["GTEx", "TCGA"])].copy()

# ------------------------------------------------------------------ join keys
# GTEx: SAMPID is the Toil sample name. TCGA: Toil uses the 15-character sample barcode (TCGA-XX-XXXX-01); recount3
# rows of the same sample (several aliquots) are summed before the share is recomputed.
S["key"] = np.where(S.source == "GTEx", S.SAMPID, S.tcga_barcode.astype(str).str[:15])
S["junction_coverage"] = pd.to_numeric(S.junction_coverage, errors="raise")
agg = {c: "sum" for c in ["skip", "inc1", "inc2", "flank1", "flank2", "junction_coverage"]}
agg.update({c: "first" for c in ["source", "group", "project", "tissue", "her2", "SMTSISCH"]})
K = S.groupby("key", as_index=False).agg(agg)
K["n_aliquots"] = S.groupby("key").size().reindex(K.key).to_numpy()
K["inc"] = (K.inc1 + K.inc2) / 2
K["inf"] = K.skip + K.inc
K["share"] = np.where(K.inf >= MIN_INF, K.skip / K.inf.where(K.inf > 0, 1), np.nan)
K["erbb2_jpm"] = K.inf / K.junction_coverage * 1e6
K["skip_jpm"] = K.skip / K.junction_coverage * 1e6

X = pd.read_csv(XENA / "toil_genes.tsv.gz", sep="\t", index_col=0)
tpm = 2 ** X - 0.001
tpm = tpm.clip(lower=0)
hk = np.exp(np.log(tpm[HOUSEKEEPING].clip(lower=0.01)).mean(axis=1))
iso = pd.read_csv(XENA / "toil_d16_isoform.tsv.gz", sep="\t", index_col=0)["ENST00000580074"]
gis = pd.read_csv(XENA / "gistic_erbb2.tsv.gz", sep="\t", index_col=0)["ERBB2"]

K = K[K.key.isin(tpm.index)].copy()
K["erbb2_tpm"] = tpm.loc[K.key, "ERBB2"].to_numpy()
K["hk_gmean_tpm"] = hk.loc[K.key].to_numpy()
K["erbb2_hk"] = K.erbb2_tpm / K.hk_gmean_tpm
K["d16_tpm"] = K.erbb2_tpm * K.share
K["d16_hk"] = K.erbb2_hk * K.share
K["d16_iso_tpm"] = (2 ** iso.reindex(K.key) - 0.001).clip(lower=0).to_numpy()
K["gistic_erbb2"] = gis.reindex(K.key).to_numpy()
for g, genes in MARKERS.items():
    for x in genes:
        K[f"tpm_{x}"] = tpm.loc[K.key, x].to_numpy()
K.sort_values("key").to_csv(RES / "abundance_samples.tsv.gz", sep="\t", index=False, compression=GZ, float_format="%.6g")

# ------------------------------------------------------------------ groups
tum = (K.source == "TCGA") & (K.tissue == "tumour")
groups = {
    "Heart AA": (K.group == "Heart - Atrial Appendage"),
    "Heart LV": (K.group == "Heart - Left Ventricle"),
    "Aorta": (K.group == "Artery - Aorta"),
    "GTEx breast": (K.group == "Breast - Mammary Tissue"),
    "BRCA HER2-positive": tum & (K.her2 == "HER2-positive"),
    "BRCA HER2-low": tum & (K.her2 == "HER2-low"),
    "BRCA HER2-zero": tum & (K.her2 == "HER2-zero"),
    "ERBB2-amplified tumours (all types)": tum & (K.gistic_erbb2 == 2),
    "ERBB2-amplified tumours, non-breast": tum & (K.gistic_erbb2 == 2) & (K.project != "TCGA-BRCA"),
    "ERBB2-not-amplified tumours (all types)": tum & K.gistic_erbb2.isin([0, 1]),
}
for p in ["TCGA-STAD", "TCGA-ESCA", "TCGA-UCEC", "TCGA-BLCA", "TCGA-LUAD", "TCGA-COAD"]:
    groups[f"{p} amplified"] = tum & (K.project == p) & (K.gistic_erbb2 == 2)
    groups[f"{p} not amplified"] = tum & (K.project == p) & K.gistic_erbb2.isin([0, 1])

MEAS = ["erbb2_tpm", "d16_tpm", "erbb2_hk", "d16_hk", "erbb2_jpm", "skip_jpm", "d16_iso_tpm", "share"]
rows, idx = [], {}
for name, m in groups.items():
    d = K[m & K.share.notna()]
    idx[name] = d
    if len(d) < 10:
        continue
    r = {"group": name, "n": int(len(d))}
    for c in MEAS:
        r[f"median_{c}"] = float(d[c].median())
    rows.append(r)
grp = pd.DataFrame(rows)
grp.to_csv(RES / "abundance_groups.tsv", sep="\t", index=False, float_format="%.6g")


def boot_ratio(a, b, col):
    a, b = a[col].to_numpy(), b[col].to_numpy()
    ia = rng.integers(0, len(a), size=(NBOOT, len(a)))
    ib = rng.integers(0, len(b), size=(NBOOT, len(b)))
    r = np.median(a[ia], axis=1) / np.median(b[ib], axis=1)
    return float(np.median(a) / np.median(b)), float(np.percentile(r, 2.5)), float(np.percentile(r, 97.5))


rat = []
for tname in [g for g in groups if g not in ("Heart AA", "Heart LV", "Aorta", "GTEx breast")]:
    if tname not in idx or len(idx[tname]) < 10:
        continue
    for hname in ["Heart AA", "Heart LV", "Aorta"]:
        for tot, d16 in [("erbb2_tpm", "d16_tpm"), ("erbb2_hk", "d16_hk"), ("erbb2_jpm", "skip_jpm")]:
            rt = boot_ratio(idx[tname], idx[hname], tot)
            rd = boot_ratio(idx[tname], idx[hname], d16)
            # ratio of ratios with joint bootstrap
            a, b = idx[tname], idx[hname]
            ia = rng.integers(0, len(a), size=(NBOOT, len(a)))
            ib = rng.integers(0, len(b), size=(NBOOT, len(b)))
            rr = ((np.median(a[d16].to_numpy()[ia], 1) / np.median(b[d16].to_numpy()[ib], 1)) /
                  (np.median(a[tot].to_numpy()[ia], 1) / np.median(b[tot].to_numpy()[ib], 1)))
            rat.append({"tumour": tname, "heart": hname, "normalisation": tot, "n_tumour": len(a), "n_heart": len(b),
                        "ratio_total": rt[0], "ratio_total_lo": rt[1], "ratio_total_hi": rt[2],
                        "ratio_d16": rd[0], "ratio_d16_lo": rd[1], "ratio_d16_hi": rd[2],
                        "d16_over_total": rd[0] / rt[0], "d16_over_total_lo": float(np.percentile(rr, 2.5)),
                        "d16_over_total_hi": float(np.percentile(rr, 97.5))})
rat = pd.DataFrame(rat)
rat.to_csv(RES / "abundance_ratios.tsv", sep="\t", index=False, float_format="%.6g")

# ------------------------------------------------------------------ numbers
N = {"n_matched_samples": int(len(K)), "n_gtex_matched": int((K.source == "GTEx").sum()),
     "n_tcga_matched": int((K.source == "TCGA").sum())}
G = grp.set_index("group")
N["groups"] = {g: {k: (int(v) if k == "n" else float(v)) for k, v in G.loc[g].items()} for g in G.index}
R = rat.set_index(["tumour", "heart", "normalisation"])
N["ratios"] = {f"{t} / {h} / {n}": {k: (float(v) if not isinstance(v, (int, np.integer)) else int(v))
                                    for k, v in R.loc[(t, h, n)].items()}
               for (t, h, n) in R.index}
# margin ratio R_d16 / R_HER2, HER2-positive breast over heart atrial appendage, Toil TPM; framed as smaller below 0.8,
# no gain from 0.8 to 1.25, and gain above 1.25 (stored under the K6_ keys)
k6 = R.loc[("BRCA HER2-positive", "Heart AA", "erbb2_tpm")]
N["K6_ratio_of_ratios"] = float(k6.d16_over_total)
N["K6_ratio_of_ratios_ci"] = [float(k6.d16_over_total_lo), float(k6.d16_over_total_hi)]
N["K6_framing"] = ("smaller" if k6.d16_over_total < 0.8 else "no gain" if k6.d16_over_total <= 1.25 else "gain")

# overlap: fraction of tumours whose d16HER2 TPM is at or below the heart atrial-appendage 90th percentile and median
aa = idx["Heart AA"]
for tname in ["BRCA HER2-positive", "BRCA HER2-low", "BRCA HER2-zero", "ERBB2-not-amplified tumours (all types)",
              "ERBB2-amplified tumours, non-breast"]:
    d = idx[tname]
    for meas in ["d16_tpm", "d16_hk"]:
        p90, p50 = float(aa[meas].quantile(0.9)), float(aa[meas].median())
        N.setdefault("overlap", {})[f"{tname} / {meas}"] = {
            "frac_le_heart_p90": float((d[meas] <= p90).mean()), "frac_le_heart_median": float((d[meas] <= p50).mean()),
            "heart_p90": p90, "heart_median": p50, "n": int(len(d))}

# heart d16HER2 relative to heart full-length HER2 (fraction of HER2-directed antigen a d16-selective agent would see)
N["heart_aa_d16_fraction_of_erbb2"] = float(aa.share.median())
# isoform model check: Toil RSEM fraction of ERBB2 assigned to the exon-16-skipping transcript
for g in ["Heart AA", "Heart LV", "BRCA HER2-positive", "BRCA HER2-low"]:
    d = idx[g]
    N.setdefault("rsem_isoform_fraction", {})[g] = float((d.d16_iso_tpm / d.erbb2_tpm).median())

json.dump(N, open(RES / "n04.json", "w"), indent=1, sort_keys=True, default=float)
show = rat[(rat.heart == "Heart AA") & rat.tumour.isin(["BRCA HER2-positive", "BRCA HER2-low", "BRCA HER2-zero",
                                                         "ERBB2-amplified tumours, non-breast"])]
print(show[["tumour", "normalisation", "ratio_total", "ratio_d16", "d16_over_total", "d16_over_total_lo",
            "d16_over_total_hi"]].to_string())
print(grp[["group", "n", "median_erbb2_tpm", "median_d16_tpm", "median_erbb2_hk", "median_share"]].to_string())
print(json.dumps({k: N[k] for k in ["K6_ratio_of_ratios", "K6_ratio_of_ratios_ci", "K6_framing", "overlap",
                                    "rsem_isoform_fraction", "n_matched_samples"]}, indent=1))
