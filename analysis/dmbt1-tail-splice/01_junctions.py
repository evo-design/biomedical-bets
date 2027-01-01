"""Count, per sequencing run, the reads on the DMBT1 incoming junction and on the terminal-exon-to-tail junction.

Reads the Snaptron junction tables cached by fetch_data.sh (one region query per compilation) and writes
results/per_sample/<compilation>.tsv (rail_id, incoming, tail, tail_acceptor_any), results/key_junctions.tsv
(every junction that enters the tail-exon acceptor window from inside the gene) and results/donor_usage.tsv
(every junction that leaves the terminal-exon donor, with its acceptor).
"""
import collections

import pandas as pd

from common import COMPS, COORD, D, RES

out = RES / "per_sample"
out.mkdir(parents=True, exist_ok=True)


def parse_samples(s):
    res = collections.Counter()
    for tok in s.strip(",").split(","):
        if tok:
            sid, c = tok.split(":")
            res[int(sid)] += int(c)
    return res


key, donor_rows = [], []
for comp in COMPS:
    L = COORD[comp]
    df = pd.read_csv(D / "snaptron" / f"{comp}.tsv", sep="\t", dtype=str)
    if df.empty:
        raise RuntimeError(f"empty Snaptron table for {comp}")
    df["start"] = df.start.astype(int)
    df["end"] = df.end.astype(int)
    df = df[df.chromosome == L["chrom"]]
    agg = collections.defaultdict(collections.Counter)
    for r in df.itertuples(index=False):
        classes = []
        if (r.start, r.end) == L["incoming"]:
            classes.append("incoming")
        if (r.start, r.end) == L["tail"]:
            classes.append("tail")
        in_acc = L["acc_win"][0] <= r.end <= L["acc_win"][1]
        if in_acc and r.start >= L["gene_start"]:
            classes.append("tail_acceptor_any")
            key.append(dict(compilation=comp, start=r.start, end=r.end, strand=r.strand,
                            motif=f"{r.left_motif}-{r.right_motif}", samples=int(r.samples_count),
                            reads=int(r.coverage_sum)))
        if r.start == L["donor"] and r.strand == "+":
            donor_rows.append(dict(compilation=comp, start=r.start, end=r.end, samples=int(r.samples_count),
                                   reads=int(r.coverage_sum)))
        if not classes:
            continue
        for sid, n in parse_samples(r.samples).items():
            for c in classes:
                agg[sid][c] += n
    cols = ["incoming", "tail", "tail_acceptor_any"]
    ps = pd.DataFrame([{"rail_id": sid, **{c: cnt.get(c, 0) for c in cols}} for sid, cnt in agg.items()])
    if ps.empty:
        raise RuntimeError(f"no DMBT1 junction reads found in {comp}")
    ps.sort_values("rail_id").to_csv(out / f"{comp}.tsv", sep="\t", index=False)
    print(comp, "runs with any key read", len(ps), {c: int(ps[c].sum()) for c in cols})

pd.DataFrame(key).sort_values(["compilation", "start", "end"]).to_csv(RES / "key_junctions.tsv", sep="\t", index=False)
pd.DataFrame(donor_rows).sort_values(["compilation", "reads", "end"], ascending=[True, False, True]).to_csv(
    RES / "donor_usage.tsv", sep="\t", index=False)
