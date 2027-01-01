"""Step 1: score every credible-set variant of the selected GWAS trait classes with mammal and primate phyloP.

Inputs (fetch_data.sh): Open Targets Platform 26.12 `study`, `credible_set`, `credible_set_variant`; UCSC hg38
phyloP447way (mammal-wide) and phyloP447wayPrimates (primate subtree) bigWigs.
Outputs:
  WORK/studies.tsv          GWAS studies assigned to a trait class
  WORK/bin_bg.parquet       per 1-Mb autosomal bin, the share of bases (with both scores) that are primate-specific
                            constrained (the regional background)
  WORK/csv.parquet          autosomal credible-set variant rows with both phyloP scores and the bin background
  results/thresholds.tsv    genome thresholds from 1,000,000 random autosomal positions (seed 2026)
  results/background_hist.tsv  2-D histogram of (mammal, primate) phyloP over the random positions
  results/study_counts.tsv  studies per class and source
A base is primate-specific constrained when primate phyloP >= the genome 95th percentile and mammal phyloP < the
genome median. About 12 minutes, under 40 GB.
"""
import glob
import sys
import os
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
import pyBigWig

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import BIN, BW, EXTRA, MAIN, N_BACKGROUND, OT, RES, SEED_BACKGROUND, WORK, write_tsv

WORK.mkdir(parents=True, exist_ok=True)
t0 = time.time()


def log(*a):
    print(f"[{time.time() - t0:7.1f}s]", *a, flush=True)


# 1) studies: GWAS only, classes by regex on traitFromSource (first match wins)
st = pd.read_parquet(OT / "study", columns=["studyId", "projectId", "studyType", "traitFromSource", "nCases",
                                            "nControls", "nSamples", "pubmedId", "publicationFirstAuthor"])
st = st[st.studyType == "gwas"].copy()
tl = st.traitFromSource.fillna("").str.lower()
st["cls"] = None
for k, rx in MAIN + EXTRA:
    m = tl.str.contains(rx, regex=True) & st.cls.isna()
    st.loc[m, "cls"] = k
st = st[st.cls.notna()].copy()
st["finngen"] = (st.studyId.str.upper().str.startswith("FINNGEN")
                 | st.projectId.fillna("").str.upper().str.contains("FINNGEN"))
st = st.sort_values("studyId").reset_index(drop=True)
st.to_csv(WORK / "studies.tsv", sep="\t", index=False)
cnt = st.groupby(["cls", "finngen"]).size().rename("n_studies").reset_index()
cnt["src"] = np.where(cnt.finngen, "FinnGen", "GWAS Catalog")
write_tsv(cnt[["cls", "src", "n_studies"]].sort_values(["cls", "src"]), RES / "study_counts.tsv")
log("studies selected", len(st), "GWAS Catalog", int((~st.finngen).sum()), "FinnGen", int(st.finngen.sum()))

# 2) credible sets of those studies
def read_plain(path, columns):
    """Read parquet columns, decoding dictionary-encoded columns to plain strings."""
    t = pq.read_table(path, columns=columns)
    return pa.table({n: (t[n].cast(pa.large_string()) if pa.types.is_dictionary(t.schema.field(n).type) else t[n])
                     for n in t.column_names}).to_pandas()


cs = read_plain(OT / "credible_set", ["id", "studyId", "fineMappingMethod", "leadVariantId"])
cs = cs[cs.studyId.isin(set(st.studyId))].rename(columns={"id": "credibleSetId"})
cs["fineMappingMethod"] = cs.fineMappingMethod.astype(str)
log("credible sets", len(cs), cs.fineMappingMethod.value_counts().to_dict())
idarr = pa.array(sorted(set(cs.credibleSetId)))

# 3) credible-set variants
parts = []
for f in sorted(glob.glob(str(OT / "credible_set_variant" / "*.parquet"))):
    t = pq.read_table(f, columns=["credibleSetId", "variantId", "posteriorProbability", "effectAlleleFrequency"])
    t = t.filter(pc.is_in(t["credibleSetId"], value_set=idarr))
    parts.append(t.to_pandas())
    log("read", os.path.basename(f), len(parts[-1]))
v = pd.concat(parts, ignore_index=True)
del parts
sp = v.variantId.str.split("_", n=3, expand=True)
v["chrom"] = "chr" + sp[0]
v["pos"] = pd.to_numeric(sp[1], errors="coerce")
v["snv"] = (sp[2].str.len() == 1) & (sp[3].str.len() == 1)
del sp
v = v[v.chrom.str.fullmatch(r"chr\d+") & v.pos.notna()].copy()
v["pos"] = v.pos.astype(np.int64)
log("variant rows (autosomal)", len(v))

bw_m = pyBigWig.open(str(BW / "hg38.phyloP447way.bw"))
bw_p = pyBigWig.open(str(BW / "hg38.phyloP447wayPrimates.bw"))
chroms = {c: n for c, n in bw_m.chroms().items() if re.fullmatch(r"chr\d+", c)}
names = sorted(chroms)

# 4) genome thresholds from random autosomal positions (0-based), positions with both scores
rng = np.random.default_rng(SEED_BACKGROUND)
lens = np.array([chroms[c] for c in names], float)
ci = rng.choice(len(names), size=N_BACKGROUND, p=lens / lens.sum())
bgm = np.empty(len(ci))
bgp = np.empty(len(ci))
for i, c_i in enumerate(ci):
    c = names[c_i]
    p = int(rng.integers(0, chroms[c]))
    a = bw_m.values(c, p, p + 1)[0]
    b = bw_p.values(c, p, p + 1)[0]
    bgm[i] = np.nan if a is None else a
    bgp[i] = np.nan if b is None else b
ok = ~np.isnan(bgm) & ~np.isnan(bgp)
thr = dict(n_random=len(ci), n_both=int(ok.sum()),
           mam_P50=float(np.quantile(bgm[ok], 0.5)), mam_P95=float(np.quantile(bgm[ok], 0.95)),
           pri_P50=float(np.quantile(bgp[ok], 0.5)), pri_P95=float(np.quantile(bgp[ok], 0.95)),
           pri_P99=float(np.quantile(bgp[ok], 0.99)))
Tm, Tp = thr["mam_P50"], thr["pri_P95"]
thr["genome_psc_rate"] = float(((bgp[ok] >= Tp) & (bgm[ok] < Tm)).mean())
# full precision: phyloP values are float32 and quantized, so the thresholds must be read back exactly
RES.mkdir(parents=True, exist_ok=True)
pd.DataFrame({"key": list(thr), "value": [float(x) for x in thr.values()]}).to_csv(
    RES / "thresholds.tsv", sep="\t", index=False, lineterminator="\n", float_format="%.17g")
log("thresholds", thr)
# 2-D histogram for the definition panel
me = np.round(np.arange(-6.0, 6.0001, 0.25), 2)
pe = np.round(np.arange(-4.0, 2.5001, 0.1), 2)
H, _, _ = np.histogram2d(np.clip(bgm[ok], -5.999, 5.999), np.clip(bgp[ok], -3.999, 2.499), bins=[me, pe])
hh = pd.DataFrame([(me[i], me[i + 1], pe[j], pe[j + 1], int(H[i, j]))
                   for i in range(len(me) - 1) for j in range(len(pe) - 1) if H[i, j] > 0],
                  columns=["mam_lo", "mam_hi", "pri_lo", "pri_hi", "n"])
write_tsv(hh, RES / "background_hist.tsv")

# 5) one pass over 1-Mb bins: regional background and the scores of every credible-set position
v["bin"] = (v.pos - 1) // BIN
upos = v[["chrom", "pos", "bin"]].drop_duplicates().sort_values(["chrom", "pos"]).reset_index(drop=True)
upos["mam"] = np.nan
upos["pri"] = np.nan
binrows = []
for c in names:
    n = chroms[c]
    sub_idx = upos.index[upos.chrom == c]
    sub = upos.loc[sub_idx]
    for b in range(0, (n - 1) // BIN + 1):
        s, e = b * BIN, min((b + 1) * BIN, n)
        am = bw_m.values(c, s, e, numpy=True)
        ap = bw_p.values(c, s, e, numpy=True)
        okb = ~np.isnan(am) & ~np.isnan(ap)
        binrows.append((c, b, int(okb.sum()), int(((ap >= Tp) & (am < Tm) & okb).sum())))
        m = sub.bin.values == b
        if m.any():
            off = sub.pos.values[m] - 1 - s
            upos.loc[sub_idx[m], "mam"] = am[off]
            upos.loc[sub_idx[m], "pri"] = ap[off]
    log("chrom done", c)
bb = pd.DataFrame(binrows, columns=["chrom", "bin", "n_both", "n_psc"])
bb["bg_psc"] = bb.n_psc / bb.n_both.replace(0, np.nan)
bb.to_parquet(WORK / "bin_bg.parquet")
log("all-base genome psc rate", bb.n_psc.sum() / bb.n_both.sum())

v = v.merge(upos[["chrom", "pos", "mam", "pri"]], on=["chrom", "pos"], how="left")
v = v.merge(bb[["chrom", "bin", "bg_psc"]], on=["chrom", "bin"], how="left")
v = v.merge(cs[["credibleSetId", "studyId", "fineMappingMethod", "leadVariantId"]], on="credibleSetId", how="left")
v = v.merge(st[["studyId", "cls", "finngen", "nSamples", "nCases"]], on="studyId", how="left")
v["is_lead"] = v.variantId.values == v.leadVariantId.astype(str).values
for col in ["credibleSetId", "studyId", "cls", "fineMappingMethod", "chrom"]:
    v[col] = v[col].astype("category")
v = v.drop(columns=["variantId", "leadVariantId"]).sort_values(["credibleSetId", "chrom", "pos"]).reset_index(drop=True)
v.to_parquet(WORK / "csv.parquet")
log("done rows", len(v), "missing mammal score", int(v.mam.isna().sum()), "missing primate score", int(v.pri.isna().sum()))
