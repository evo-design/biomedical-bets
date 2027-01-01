"""IL1A in adult liver from bulk RNA-seq of six species, GTEx, Tabula Muris Senis, and the rat BodyMap.

  Cardoso-Moreira et al. 2019  RPKM as submitted; IL1A one-to-one orthologs; adult liver samples (stages in common.py)
  GTEx v8                       per-sample TPM of IL1A in 226 livers (GTEx Portal API)
  Tabula Muris Senis bulk       counts -> TPM with gene length = median over RefSeq transcripts of summed exon length
                                (mm10 refGene); liver samples of mice aged 3 months or more with at least 100,000
                                reads assigned to genes (library QC); Spearman correlation of
                                Il1a with inflammation and Kupffer-cell genes across livers (TPM and, as a check,
                                counts per million)
  Other organs                  Tabula Muris Senis lung, spleen, and skin (same TPM method and library QC, mice aged 3
                                months or more) against GTEx v8 lung, spleen, and two skin sites
  Rat BodyMap (GSE53960)        submitted FPKM values rescaled to parts per million of each sample's total (the
                                submitted values sum to far more than 10^6); liver samples at 6, 21, and 104 weeks
Writes results/input_sha256.tsv, results/bulk_*.tsv (including bulk_other_organs.tsv), and results/bulk_summary.json.
"""
import gzip
import hashlib
import io
import json
import re
import statistics
import tarfile

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from common import DATA, RES, CM_SPECIES

out = {}
# ---------- input checksums
rows = []
for p in sorted(DATA.rglob("*")):
    if p.is_file():
        h = hashlib.sha256()
        with open(p, "rb") as fh:
            for b in iter(lambda: fh.read(1 << 22), b""):
                h.update(b)
        rows.append({"file": str(p.relative_to(DATA)), "bytes": p.stat().st_size, "sha256": h.hexdigest()})
pd.DataFrame(rows).to_csv(RES / "input_sha256.tsv", sep="\t", index=False)
print("inputs hashed:", len(rows), flush=True)

# ---------- Cardoso-Moreira adult liver
cm = []
for sp, (fn, gid, adult) in CM_SPECIES.items():
    with open(DATA / "arrayexpress" / fn) as fh:
        hdr = [h.strip('"') for h in fh.readline().split()]
        vals = None
        for line in fh:
            if line.split(" ", 1)[0].strip('"') == gid:
                vals = line.split()[1:]
                break
    if vals is None or len(vals) != len(hdr):
        raise ValueError(f"{sp}: IL1A row {gid} missing or malformed in {fn}")
    for h, v in zip(hdr, vals):
        organ, stage = h.split(".")[0], ".".join(h.split(".")[1:-1])
        if organ == "Liver" and stage in adult:
            cm.append({"species": sp, "sample": h, "stage": stage, "rpkm": float(v)})
cm = pd.DataFrame(cm)
cm.to_csv(RES / "bulk_cm_adult_liver.tsv", sep="\t", index=False)
cms = cm.groupby("species").rpkm.agg(["count", "median", "min", "max"]).reindex(list(CM_SPECIES))
assert cms["count"].min() > 0, cms
out["cm"] = {sp: {k: float(v) for k, v in r.items()} for sp, r in cms.iterrows()}
print(cms.round(3).to_string(), flush=True)

# ---------- GTEx v8 liver
g = json.load(open(DATA / "gtex" / "gtex_v8_liver_IL1A.json"))["data"]
assert len(g) == 1 and g[0]["geneSymbol"] == "IL1A" and g[0]["unit"] == "TPM" and g[0]["datasetId"] == "gtex_v8"
gt = np.array(g[0]["data"], dtype=float)
pd.DataFrame({"tpm": gt}).to_csv(RES / "bulk_gtex_liver_il1a.tsv", sep="\t", index=False)
out["gtex"] = {"n": len(gt), "median": float(np.median(gt)), "max": float(gt.max()), "n_ge1": int((gt >= 1).sum()),
               "p90": float(np.percentile(gt, 90)), "frac_zero": float((gt == 0).mean())}
print("GTEx", out["gtex"], flush=True)

# ---------- Tabula Muris Senis bulk
lens = {}
with gzip.open(DATA / "ucsc" / "mm10_refGene.txt.gz", "rt") as fh:
    for line in fh:
        f = line.split("\t")
        st = [int(x) for x in f[9].rstrip(",").split(",")]
        en = [int(x) for x in f[10].rstrip(",").split(",")]
        lens.setdefault(f[12], []).append(sum(e - s for s, e in zip(st, en)))
glen = {k: statistics.median(v) for k, v in lens.items()}
T = DATA / "geo" / "GSE132040"
cnt = pd.read_csv(T / "GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz", index_col=0)
cnt.columns = [c.split(".")[0] for c in cnt.columns]
cnt = cnt[~cnt.index.str.startswith("__")]
meta = pd.read_csv(T / "GSE132040_MACA_Bulk_metadata.csv.gz", dtype=str)
meta["organ"] = meta["source name"].str.split("_").str[0]
meta["age"] = pd.to_numeric(meta["characteristics: age"], errors="coerce")
sel = meta[(meta.organ == "Liver") & (meta.age >= 3) & meta["Sample name"].isin(cnt.columns)]
# library QC, applied to every liver sample: at least MIN_ASSIGNED reads assigned to genes
MIN_ASSIGNED = 100_000
assigned = cnt[sel["Sample name"]].sum(axis=0)
failed = assigned[assigned < MIN_ASSIGNED]
for smp, v in failed.items():
    print(f"QC: dropped {smp} ({int(v)} reads assigned to genes < {MIN_ASSIGNED})", flush=True)
sel = sel[~sel["Sample name"].isin(failed.index)]
X = cnt[sel["Sample name"]]
haslen = [gname for gname in X.index if gname in glen]
L = np.array([glen[gname] for gname in haslen]) / 1000.0
rate = X.loc[haslen].values / L[:, None]
tpm = pd.DataFrame(rate / rate.sum(0) * 1e6, index=haslen, columns=X.columns)
cpm = X / X.sum(axis=0) * 1e6
MG = ["Il1a", "Il1b", "Tnf", "Il6", "Cxcl1", "Cxcl2", "Ccl2", "Saa1", "Saa2", "Lcn2", "Orm2", "Clec4f", "Vsig4", "Cd5l",
      "Adgre1", "Ptprc", "Alb"]
missing = [m for m in MG if m not in tpm.index]
assert not missing, missing
tl = tpm.loc[MG].T
tl["age_mo"] = sel.set_index("Sample name").loc[tl.index, "age"].values
tl["sex"] = sel.set_index("Sample name").loc[tl.index, "characteristics: sex"].values
tl.to_csv(RES / "bulk_tms_liver_tpm.tsv", sep="\t", float_format="%.6g")
cor = []
for m in MG[1:]:
    r1, p1 = spearmanr(tpm.loc["Il1a"], tpm.loc[m])
    r2, p2 = spearmanr(cpm.loc["Il1a"], cpm.loc[m])
    cor.append({"gene": m, "rho_tpm": r1, "p_tpm": p1, "rho_cpm": r2, "p_cpm": p2})
cor = pd.DataFrame(cor)
cor.to_csv(RES / "bulk_tms_il1a_correlations.tsv", sep="\t", index=False, float_format="%.6g")
il = tpm.loc["Il1a"]
out["tms"] = {"n": int(len(il)), "n_failed_qc": int(len(failed)), "min_assigned_reads": MIN_ASSIGNED,
              "median": float(il.median()), "min": float(il.min()), "max": float(il.max()),
              "frac_ge2": float((il >= 2).mean()), "n_ages": int(tl.age_mo.nunique()),
              "median_3mo": float(il[tl.age_mo == 3].median()), "n_3mo": int((tl.age_mo == 3).sum()),
              "median_ge18mo": float(il[tl.age_mo >= 18].median()),
              "rho": {r.gene: {"tpm": float(r.rho_tpm), "cpm": float(r.rho_cpm), "p_tpm": float(r.p_tpm)}
                      for r in cor.itertuples()}}
print("TMS liver Il1a", {k: v for k, v in out["tms"].items() if k != "rho"}, flush=True)
print(cor.round(3).to_string(index=False), flush=True)

# ---------- other organs: Tabula Muris Senis lung, spleen, and skin against GTEx v8 (same TPM method and library QC)
ORGANS = {"Lung": ["Lung"], "Spleen": ["Spleen"],
          "Skin": ["Skin_Sun_Exposed_Lower_leg", "Skin_Not_Sun_Exposed_Suprapubic"]}
org_rows = []
for org, gtex_sites in ORGANS.items():
    so = meta[(meta.organ == org) & (meta.age >= 3) & meta["Sample name"].isin(cnt.columns)]
    Xo = cnt[so["Sample name"]]
    Xo = Xo.loc[:, Xo.sum(axis=0) >= MIN_ASSIGNED]
    ro = Xo.loc[haslen].values / L[:, None]
    il_o = pd.Series(ro[haslen.index("Il1a")] / ro.sum(0) * 1e6, index=Xo.columns)
    org_rows.append({"organ": org, "set": "mouse_tms", "site": org, "n": int(len(il_o)),
                     "median_tpm": float(il_o.median()), "min_tpm": float(il_o.min()), "max_tpm": float(il_o.max())})
    for site in gtex_sites:
        go = json.load(open(DATA / "gtex" / f"gtex_v8_{site}_IL1A.json"))["data"]
        assert len(go) == 1 and go[0]["geneSymbol"] == "IL1A" and go[0]["unit"] == "TPM" and go[0]["tissueSiteDetailId"] == site
        gv = np.array(go[0]["data"], dtype=float)
        org_rows.append({"organ": org, "set": "human_gtex", "site": site, "n": int(len(gv)),
                         "median_tpm": float(np.median(gv)), "min_tpm": float(gv.min()), "max_tpm": float(gv.max())})
org_df = pd.DataFrame(org_rows)
org_df.to_csv(RES / "bulk_other_organs.tsv", sep="\t", index=False, float_format="%.6g")
out["other_organs"] = org_rows
print(org_df.round(3).to_string(index=False), flush=True)

# ---------- rat BodyMap
rat = []
with tarfile.open(DATA / "geo" / "GSE53960" / "GSE53960_RAW.tar") as tf:
    for mem in tf.getmembers():
        m = re.match(r"GSM\d+_SEQC_Lvr_([FM])_(\d+)_(\d)\.txt\.gz$", mem.name)
        if not m or m.group(2) == "002":
            continue
        d = pd.read_csv(io.BytesIO(gzip.decompress(tf.extractfile(mem).read())), sep="\t", index_col=0).iloc[:, 0]
        d = d.groupby(level=0).sum()
        tot = d.sum()  # the submitted values are not on a per-million scale, so rescale them to parts per million
        rat.append({"sex": m.group(1), "age_wk": int(m.group(2)), "rep": int(m.group(3)), "fpkm": float(d["Il1a"]),
                    "ppm": float(d["Il1a"] / tot * 1e6), "Il1b_ppm": float(d["Il1b"] / tot * 1e6)})
rat = pd.DataFrame(rat).sort_values(["age_wk", "sex", "rep"])
rat.to_csv(RES / "bulk_rat_liver.tsv", sep="\t", index=False, float_format="%.6g")
out["rat"] = {"n": int(len(rat)), "median": float(rat.ppm.median()), "min": float(rat.ppm.min()),
              "max": float(rat.ppm.max()), "ages": sorted(int(a) for a in rat.age_wk.unique())}
print("rat liver Il1a", out["rat"], flush=True)
json.dump(out, open(RES / "bulk_summary.json", "w"), indent=1, sort_keys=True)
print("DONE", flush=True)
