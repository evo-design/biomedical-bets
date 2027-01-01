"""Step 04c. Why SRP187586 is left out of the trisomy 21 set: its runs repeat SRP186520's junction counts.

SRP187586 (fibroblasts with control or targeting siRNA) comes from the same laboratory as SRP186520 (fibroblasts used
here as a trisomy 21 cohort). For every SRP186520 run, this step looks for an SRP187586 run whose recount3 junction
counts are identical at every junction (same coordinates, same strand, same read count). If every SRP186520 run has
such a twin, the two studies share sequencing data, and using both would count the same donors twice. The step fails
if any SRP186520 run has no identical twin.

Output: results/duplicate_study_check.tsv
"""
import numpy as np
import pandas as pd

from common import RES, read_rr, read_ids, read_md, proj_dir

A, B = "SRP186520", "SRP187586"


def run_counts(p):
    """Dict rail_id -> Series of junction reads indexed by 'chrom:start-end:strand' (nonzero entries only)."""
    rr = read_rr(p)
    key = (rr.chrom + ":" + rr.s.astype(str) + "-" + rr.e.astype(str) + ":" + rr.strand).to_numpy()
    ids = read_ids(p)
    path = proj_dir(p) / f"sra.junctions.{p}.ALL.MM.gz"
    with open(path, "rb") as fh:
        m = pd.read_csv(fh, sep="\t", comment="%", header=None, names=["r", "c", "v"], compression="gzip",
                        dtype=np.int64)
    head, m = m.iloc[0], m.iloc[1:]
    if len(m) != head.v:
        raise RuntimeError(f"{p}: MM entries {len(m)} != header {head.v}")
    out = {}
    for c, g in m.groupby("c", sort=True):
        s = pd.Series(g.v.to_numpy(), index=key[g.r.to_numpy() - 1]).sort_index()
        out[int(ids[c - 1])] = s
    return out


def main():
    ca, cb = run_counts(A), run_counts(B)
    ma = read_md(A).set_index("rail_id")
    mb = read_md(B).set_index("rail_id")
    sig_b = {}
    for rid, s in cb.items():
        sig_b.setdefault((int(s.sum()), len(s)), []).append(rid)
    rows = []
    for rid, s in sorted(ca.items()):
        twin = None
        for cand in sig_b.get((int(s.sum()), len(s)), []):
            t = cb[cand]
            if s.index.equals(t.index) and np.array_equal(s.to_numpy(), t.to_numpy()):
                twin = cand
                break
        rows.append(dict(run_a=ma.loc[rid, "external_id"], title_a=ma.loc[rid, "sample_title"], junctions=len(s),
                         reads=int(s.sum()),
                         run_b=None if twin is None else mb.loc[twin, "external_id"],
                         title_b=None if twin is None else mb.loc[twin, "sample_title"],
                         identical=twin is not None))
    R = pd.DataFrame(rows).sort_values("run_a").reset_index(drop=True)
    R.to_csv(RES / "duplicate_study_check.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250)
    print(R.to_string(), flush=True)
    print(f"{A}: {len(ca)} runs; {B}: {len(cb)} runs; identical twins found for {int(R.identical.sum())}", flush=True)
    if not R.identical.all():
        raise RuntimeError(f"{(~R.identical).sum()} {A} runs have no identical {B} run; revisit the exclusion")


if __name__ == "__main__":
    main()
