"""Step 2: coronary associations of the CAPN2 frameshift p.Ser462AlafsTer44 and the missense p.Leu600Pro in FinnGen R12.

Inputs: rows of the FinnGen R12 summary statistics for the CAPN2 variants in nine cardiovascular endpoints; the
+/- 1 Mb region around the frameshift in coronary atherosclerosis (I9_CORATHER); the PheWeb variant pages (which list
endpoints with p < 0.05 only); and the FinnGen LD server (SISu v4.2 panel).

Outputs (results/):
  finngen_endpoints.tsv  log odds ratio, standard error, p, odds ratio and 95% interval per endpoint and variant
  finngen_phewas.tsv     per variant: number of endpoints, number listed at p < 0.05 and p < 0.01, the counts
                         expected by chance, and the ten strongest endpoints
  finngen_ld_check.tsv   variants within 1 Mb with r^2 >= 0.05 to the frameshift: their coronary atherosclerosis z
                         and the z expected if the frameshift alone caused the signal (r times the frameshift's z)
  finngen_region.tsv.gz  the region rows used by the figure (position, allele frequency, p, r^2 to the frameshift)
"""
import gzip
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from common import DL, LOF, MISSENSE, RES, load, write_tsv  # noqa: E402

LABEL = {"I9_CORATHER": "coronary atherosclerosis", "I9_ANGINA": "angina", "I9_IHD": "ischemic heart disease",
         "I9_ATHSCLE": "noncoronary atherosclerosis",  # FinnGen: excluding cerebral and coronary sclerosis
         "I9_CHD": "coronary heart disease",
         "I9_MI_STRICT": "myocardial infarction", "I9_HEARTFAIL": "heart failure", "I9_STR": "stroke",
         "C_STROKE": "stroke, broad"}
V = pd.read_csv(DL / "finngen_r12_capn2_variants.tsv", sep="\t")
V = V[V.key.isin(["fs462", "l600p", "dup_ex1"])].copy()
for c in ("beta", "sebeta", "pval", "af_alt"):
    V[c] = V[c].astype(float)
V["label"] = V.endpoint.map(LABEL)
V["z"] = V.beta / V.sebeta
V["or"] = np.exp(V.beta)
V["or_lo"] = np.exp(V.beta - 1.959964 * V.sebeta)
V["or_hi"] = np.exp(V.beta + 1.959964 * V.sebeta)
V["endpoint_order"] = V.endpoint.map({k: i for i, k in enumerate(LABEL)})
V = V.sort_values(["key", "endpoint_order"]).reset_index(drop=True)
missing = {(k, e) for k in ("fs462", "l600p") for e in LABEL} - set(zip(V.key, V.endpoint))
if missing:
    raise SystemExit(f"FinnGen rows missing: {sorted(missing)}")
write_tsv(V[["key", "endpoint", "label", "beta", "sebeta", "z", "pval", "or", "or_lo", "or_hi", "af_alt",
             "af_alt_cases", "af_alt_controls"]], "finngen_endpoints.tsv")
print(V[["key", "endpoint", "beta", "pval", "or"]].to_string(), flush=True)

rows = []
for key in ("fs462", "l600p"):
    d = load(f"finngen_r12_phewas_{key}.json")
    R = pd.DataFrame(d["results"])
    listed = R.dropna(subset=["pval"]).sort_values("pval")
    if listed.pval.max() >= 0.05:
        raise SystemExit("PheWeb rows above p 0.05: the page assumes only p < 0.05 rows are listed")
    top = listed.head(10)
    rows.append(dict(key=key, n_endpoints=len(R), n_p_below_005=len(listed),
                     n_p_below_001=int((listed.pval < 0.01).sum()), expected_below_005=0.05 * len(R),
                     expected_below_001=0.01 * len(R),
                     top10=";".join(f"{p}:{v:.3g}" for p, v in zip(top.phenocode, top.pval)),
                     top10_cardio=int(top.category.str.startswith("IX ").sum()),  # FinnGen category IX, circulatory system
                     af=float(d["variant"]["annotation"]["annot"]["AF"])))
Ph = pd.DataFrame(rows)
print(Ph.T.to_string(), flush=True)
write_tsv(Ph, "finngen_phewas.tsv")

# LD partners and the single-causal-variant check
ld = pd.DataFrame(load("finngen_ld_fs462.json")["ld"])
ld["pos"] = ld.variation2.str.split(":").str[1].astype(int)
ld["ref"] = ld.variation2.str.split(":").str[2]
ld["alt"] = ld.variation2.str.split(":").str[3]
reg = pd.read_csv(DL / "finngen_r12_I9_CORATHER_region.tsv.gz", sep="\t", dtype={"chrom": str})
reg["z"] = reg.beta / reg.sebeta
fs = reg[(reg.pos == int(LOF["fs462"].split("-")[1])) & (reg.alt == LOF["fs462"].split("-")[3])].iloc[0]
L = ld.merge(reg[["pos", "ref", "alt", "rsids", "nearest_genes", "af_alt", "beta", "sebeta", "pval", "z"]],
             on=["pos", "ref", "alt"], how="left")
L["z_expected_if_fs_causal"] = np.sqrt(L.r2) * fs.z
L["fs_z_expected_if_partner_causal"] = np.sqrt(L.r2) * L.z
L["distance_kb"] = (L.pos - fs.pos) / 1000
L = L.sort_values("r2", ascending=False).reset_index(drop=True)
write_tsv(L[["variation2", "pos", "distance_kb", "r2", "d_prime", "rsids", "nearest_genes", "af_alt", "beta", "pval",
             "z", "z_expected_if_fs_causal", "fs_z_expected_if_partner_causal"]], "finngen_ld_check.tsv")
print(L[["variation2", "distance_kb", "r2", "af_alt", "pval", "z", "z_expected_if_fs_causal"]].head(8).to_string(),
      flush=True)

allld = pd.DataFrame(load("finngen_ld_fs462_all.json")["ld"])
r2map = dict(zip(allld.variation2, allld.r2))
for k, v in (("l600p", MISSENSE), ("dup_ex1", "1-223712873-C-CCACGGTAGGAAGCG")):
    print(k, "r2 with the frameshift", r2map.get(v.replace("-", ":")), flush=True)

reg["variation"] = reg.chrom + ":" + reg.pos.astype(str) + ":" + reg.ref + ":" + reg.alt
reg["r2_fs"] = reg.variation.map(dict(zip(ld.variation2, ld.r2)))
common = reg[(reg.af_alt >= 0.01) & (reg.af_alt <= 0.99)]
topc = common.sort_values("pval").iloc[0]
near = reg[(reg.pos - fs.pos).abs() <= 500_000]
# Variants more strongly associated than the frameshift lie beyond the LD query window (+/- 500 kb), so their r^2 with
# the frameshift is bounded from allele frequencies: for minor allele frequencies p <= q, r^2 <= p(1-q) / ((1-p) q).
stronger = reg[reg.pval < fs.pval].copy()
pf = min(fs.af_alt, 1 - fs.af_alt)
q = np.minimum(stronger.af_alt, 1 - stronger.af_alt)
if (q < pf).any():
    raise SystemExit("a more strongly associated variant is rarer than the frameshift; the r^2 bound needs both orders")
stronger["r2_bound"] = pf * (1 - q) / ((1 - pf) * q)
summary = dict(n_region=len(reg), n_500kb=len(near), n_500kb_stronger=int((near.pval < fs.pval).sum()), fs_z=fs.z, fs_p=fs.pval, fs_rank=int((reg.pval < fs.pval).sum() + 1),
               n_rare_below_fs=int(((reg.af_alt < 0.01) & (reg.pval < fs.pval)).sum()),
               top_common_pos=int(topc.pos), top_common_p=float(topc.pval), top_common_af=float(topc.af_alt),
               top_common_distance_kb=float((topc.pos - fs.pos) / 1000),
               n_stronger=len(stronger), stronger_af_min=float(stronger.af_alt.min()),
               stronger_af_max=float(stronger.af_alt.max()),
               stronger_dist_kb_min=float((stronger.pos - fs.pos).min() / 1000),
               stronger_dist_kb_max=float((stronger.pos - fs.pos).max() / 1000),
               stronger_r2_bound_max=float(stronger.r2_bound.max()),
               within100kb_max_r2=float(ld[(ld.pos - fs.pos).abs() <= 100_000].r2.max()),
               max_r2=float(ld.r2.max()), max_r2_distance_kb=float((L.pos.iloc[0] - fs.pos) / 1000),
               n_ld_partners=len(ld), r2_l600p=float(r2map[MISSENSE.replace("-", ":")]),
               r2_dup=float(r2map["1:223712873:C:CCACGGTAGGAAGCG"]))
print(json.dumps(summary, indent=1), flush=True)
pd.DataFrame([summary]).to_csv(RES / "finngen_region_summary.tsv", sep="\t", index=False)
with gzip.GzipFile(RES / "finngen_region.tsv.gz", "wb", mtime=0) as f:  # mtime=0: byte-identical reruns
    f.write(reg[["pos", "af_alt", "pval", "r2_fs"]].sort_values("pos").to_csv(sep="\t", index=False).encode())
