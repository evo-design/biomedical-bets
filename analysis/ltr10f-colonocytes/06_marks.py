"""Bulk chromatin states and H3K27ac at every LTR10A/F copy (step 06).

Roadmap 15-state chromHMM (hg38 liftover): for each copy, which epigenomes place an active state (1_TssA, 6_EnhG or
7_Enh, the states Ivancevic et al. 2024 subtracted as "healthy adult" regulatory regions) over any of its bases.
"Adult tissue" epigenomes are Roadmap TYPE PrimaryTissue whose AGE field has no gestational week (GW), placenta
excluded. Colon and rectum epigenomes: E075 colonic mucosa, E101 and E102 rectal mucosa, E106 sigmoid colon.
ENCODE H3K27ac fold change over control (GRCh38): mean signal over each copy +/- 1 kb, and over the same windows
for shuffled matched intervals (replicates 0-9 of the 100 per copy) and for marker-gene promoters.

Writes results/copy_marks.tsv, results/marks_controls.tsv and DATA/ltr10f-colonocytes/marks_shuffles.tsv.gz (the same
annotations for the shuffled intervals).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

BASE = DATA / "ltr10f-colonocytes"
DL = BASE / "dl"
RES = Path(__file__).resolve().parent / "results"
RES.mkdir(exist_ok=True)
ACTIVE = {"1_TssA", "6_EnhG", "7_Enh"}
COLON = ["E075", "E101", "E102", "E106"]
H3K27AC = {"ENCFF004SRJ": "colonic mucosa 1", "ENCFF650EZM": "colonic mucosa 2", "ENCFF220ZKF": "colonic mucosa 3",
           "ENCFF705FGY": "rectal mucosa 1", "ENCFF907XXC": "rectal mucosa 2", "ENCFF417BKP": "HCT116"}
PAD = 1000
MARKERS = ["CA1", "CA2", "CA4", "SLC26A3", "SLC26A2", "AQP8", "CEACAM7", "GUCA2A", "GUCA2B", "KRT20"]

copies = pd.read_csv(BASE / "regions/ltr_copies.tsv.gz", sep="\t")
cp0 = copies[copies.subfamily.isin(["LTR10F", "LTR10A"])].reset_index(drop=True)
shuf = pd.read_csv(BASE / "regions/shuffles.tsv.gz", sep="\t")
sh10 = shuf[shuf.rep < 10].sort_values(["copy_id", "rep"]).reset_index(drop=True)
# one table: copies first, then shuffled intervals (linked to their copy by copy_id)
cp = pd.concat([cp0[["chrom", "start", "end", "copy_id"]].assign(rep=-1), sh10[["chrom", "start", "end", "copy_id",
                                                                             "rep"]]], ignore_index=True)
meta = pd.read_csv(DL / "roadmap/EID_metadata.tab", sep="\t")
adult = meta[(meta.TYPE == "PrimaryTissue") & ~meta.AGE.astype(str).str.contains("GW") &
             (meta.ANATOMY != "PLACENTA")].EID.tolist()
print("adult tissue epigenomes", len(adult), adult, flush=True)

act_adult = np.zeros(len(cp), int)
act_any = np.zeros(len(cp), int)
act_colon = np.zeros(len(cp), int)
state_E075 = np.array([""] * len(cp), dtype=object)
for eid in meta.EID:
    f = DL / f"roadmap/{eid}_15_coreMarks_hg38lift_mnemonics.bed.gz"
    if not f.exists():
        raise FileNotFoundError(f)
    seg = pd.read_csv(f, sep="\t", header=None, names=["chrom", "start", "end", "state"])
    hit = np.zeros(len(cp), bool)
    a = seg[seg.state.isin(ACTIVE)]
    for c, g in cp.groupby("chrom"):
        s = a[a.chrom == c].sort_values("start")
        ss, ee = s.start.to_numpy(), s.end.to_numpy()
        i = np.searchsorted(ee, g.start.to_numpy(), side="right")   # first active segment ending after copy start
        ok = (i < len(ss)) & (ss[np.minimum(i, len(ss) - 1)] < g.end.to_numpy())
        hit[g.index] = ok
        if eid == "E075":
            sall = seg[seg.chrom == c].sort_values("start")
            mid = ((g.start + g.end) // 2).to_numpy()
            j = np.searchsorted(sall.start.to_numpy(), mid, side="right") - 1
            state_E075[g.index] = sall.state.to_numpy()[np.maximum(j, 0)]
    act_any += hit
    if eid in adult:
        act_adult += hit
    if eid in COLON:
        act_colon += hit
cp["n_active_adult_tissue"] = act_adult
cp["n_active_any_epigenome"] = act_any
cp["n_active_colon"] = act_colon
cp["state_E075_mid"] = state_E075


def bw_mean(bw, chrom, s, e):
    v = bw.stats(chrom, int(max(0, s)), int(e), type="mean", exact=True)[0]
    return np.nan if v is None else v


prom = pd.read_csv(BASE / "regions/promoters_gene.tsv.gz", sep="\t")
mk = prom[prom.gene.isin(MARKERS)]
ctrl = []
for acc, label in H3K27AC.items():
    f = DL / f"encode/{acc}.bigWig"
    bw = pyBigWig.open(str(f))
    cp[f"h3k27ac_{acc}"] = [bw_mean(bw, r.chrom, r.start - PAD, r.end + PAD) for r in cp.itertuples()]
    sh = cp.loc[cp.rep >= 0, f"h3k27ac_{acc}"].to_numpy()
    pm = [bw_mean(bw, r.chrom, r.tss - PAD, r.tss + PAD) for r in mk.itertuples()]
    ctrl.append(dict(accession=acc, sample=label, shuffle_median=float(np.nanmedian(sh)),
                     shuffle_mean=float(np.nanmean(sh)), marker_promoter_median=float(np.nanmedian(pm)),
                     n_markers=len(pm)))
    bw.close()
    print(acc, label, "done", flush=True)
ann = [c for c in cp.columns if c not in ("chrom", "start", "end", "copy_id", "rep")]
cp0.drop(columns=["n_frag"]).merge(cp[cp.rep < 0][["copy_id"] + ann], on="copy_id").to_csv(
    RES / "copy_marks.tsv", sep="\t", index=False, float_format="%.5g")
cp[cp.rep >= 0].to_csv(BASE / "marks_shuffles.tsv.gz", sep="\t", index=False, float_format="%.5g")
pd.DataFrame(ctrl).to_csv(RES / "marks_controls.tsv", sep="\t", index=False, float_format="%.5g")
print("done", flush=True)
