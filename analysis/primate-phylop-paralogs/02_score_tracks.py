"""Step 02. Per-exon mean of each phyloP track over codon positions 1 and 2 (pos12 mean), the all-base mean, and the
fraction of pos12 bases with a value. usage: 02_score_tracks.py <track> [<track> ...] (names from common.TRACKS).
Writes DATA/primate-phylop-paralogs/scores_<track>.tsv.gz."""
import sys
import numpy as np, pandas as pd, pyBigWig
from common import OWN, TRACKS

ex = pd.read_csv(OWN / "exons.tsv.gz", sep="\t")
p12 = np.load(OWN / "pos12.npz")
for name in sys.argv[1:]:
    bw = pyBigWig.open(str(TRACKS[name]))
    chroms = bw.chroms()
    cmap = {c: c if c in chroms else f"hg38.{c}" for c in ex.chrom.unique() if c in chroms or f"hg38.{c}" in chroms}
    out = np.full((len(ex), 3), np.nan)
    for i, r in enumerate(ex.itertuples(index=False)):
        c = cmap.get(r.chrom)
        if c is None:
            continue
        v = np.array(bw.values(c, r.start - 1, r.end), dtype=float)
        v12 = v[p12[r.exon_id] - (r.start - 1)]
        ok = ~np.isnan(v12)
        out[i, 0] = v12[ok].mean() if ok.any() else np.nan
        out[i, 1] = np.nanmean(v) if (~np.isnan(v)).any() else np.nan
        out[i, 2] = ok.mean()
    if len(cmap) < ex.chrom.nunique():
        print(f"WARNING {name}: only {len(cmap)} of {ex.chrom.nunique()} chromosomes found in the bigWig", flush=True)
    df = pd.DataFrame({"exon_id": ex.exon_id, f"{name}_p12": out[:, 0], f"{name}_all": out[:, 1], f"{name}_cov12": out[:, 2]})
    df.to_csv(OWN / f"scores_{name}.tsv.gz", sep="\t", index=False)
    n = int(np.isfinite(out[:, 0]).sum())
    if n == 0:
        raise RuntimeError(f"{name}: no exon received a score")
    print(f"02_score_tracks {name}: scored {n} of {len(ex)}", flush=True)
