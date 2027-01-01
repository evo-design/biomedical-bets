"""Hhla2 reads in two independent guinea-pig RNA-seq cohorts, counted from the alignments written by align.sbatch.

For every library in runs.tsv, counts primary alignments (no unmapped, secondary, or supplementary flag) with mapping
quality >= 10 whose aligned blocks overlap an annotated exon of Hhla2, Tmigd2, Alb, Snap25, or Actb (exons from
DATA/align/targets.tsv), and divides by the number of reads streamed for the library (read 1 only for the paired
GSE43013 runs) to give reads per million.

Comparisons
  GSE43013 (3 whole brains, 3 livers): median brain versus liver and the nine brain-liver pairs; Alb (liver gene) and
    Snap25 (neuronal gene) serve as controls (Alb must never be higher in brain, Snap25 always).
  PRJNA580502 (4 cerebellum, 4 whole brain, 8 non-neural libraries): median cerebellum versus median non-neural and
    whether the lowest cerebellum library exceeds every non-neural one.

Writes results/gp_counts.tsv and results/gp_counts.json.
"""
import collections
import json
import re
import statistics as st

import pandas as pd

from common import DATA, HERE, MAPQ, RES

RES.mkdir(exist_ok=True)
AL = DATA / "align"
if not (AL / "DONE").exists():
    raise SystemExit(f"{AL}/DONE missing: run fetch_data.sh first")
ex = collections.defaultdict(list)
for r in pd.read_csv(AL / "targets.tsv", sep="\t").itertuples():
    if r.type == "exon":
        ex[r.gene].append((r.contig, r.start, r.end))
genes = sorted(ex)
on_contig = collections.defaultdict(list)   # contig -> [(gene, [(start, end), ...])]
for g in genes:
    for c in sorted({c for c, _, _ in ex[g]}):
        on_contig[c].append((g, [(s, e) for cc, s, e in ex[g] if cc == c]))


def blocks(pos, cigar):
    out, ref = [], pos
    for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        n = int(n)
        if op in "M=XD":
            out.append((ref, ref + n - 1))
            ref += n
        elif op == "N":
            ref += n
    return out


def overlaps(bl, ivs):
    return any(a <= e and b >= s for s, e in ivs for a, b in bl)


runs = pd.read_csv(HERE / "runs.tsv", sep="\t")
rows = []
for r in runs.itertuples():
    d = AL / r.cohort.lower()
    total = int(float((d / f"{r.label}.nreads").read_text().strip()))
    cnt, spliced, nrec = collections.Counter(), collections.Counter(), 0
    with open(d / f"{r.label}.sam") as f:
        for line in f:
            if line.startswith("@"):
                continue
            p = line.split("\t", 6)
            nrec += 1
            if int(p[1]) & (4 | 256 | 2048) or int(p[4]) < MAPQ or p[2] not in on_contig:
                continue
            bl = blocks(int(p[3]), p[5])
            for g, ivs in on_contig[p[2]]:
                if overlaps(bl, ivs):
                    cnt[g] += 1
                    spliced[g] += "N" in p[5]
    if nrec == 0:
        print(f"warning: no alignment records for {r.cohort} {r.label}")
    rec = dict(cohort=r.cohort, label=r.label, tissue=r.tissue, run=r.run, reads=total)
    for g in genes:
        rec[f"{g}_reads"] = cnt[g]
        rec[f"{g}_spliced"] = spliced[g]
        rec[f"{g}_rpm"] = cnt[g] / total * 1e6
    rows.append(rec)
R = pd.DataFrame(rows)
R.to_csv(RES / "gp_counts.tsv", sep="\t", index=False, float_format="%.4f")


def vals(df, tissue, g):
    return list(df[df.tissue == tissue][f"{g}_rpm"])


def pairs(a, b):
    return sum(1 for x in a for y in b if x > y)


out = {}
g1 = R[R.cohort == "GSE43013"]
for g in genes:
    b, l = vals(g1, "brain", g), vals(g1, "liver", g)
    out[f"gse43013_{g}"] = dict(brain=b, liver=l, brain_median=st.median(b), liver_median=st.median(l),
                                brain_higher_pairs=pairs(b, l), n_pairs=len(b) * len(l))
h = out["gse43013_Hhla2"]
h["ratio"] = h["brain_median"] / h["liver_median"]
out["gse43013_controls_pass"] = bool(out["gse43013_Alb"]["brain_higher_pairs"] == 0
                                 and out["gse43013_Snap25"]["brain_higher_pairs"] == 9)
g2 = R[R.cohort == "PRJNA580502"]
cer, brain = vals(g2, "cerebellum", "Hhla2"), vals(g2, "brain", "Hhla2")
nn = g2[~g2.tissue.isin(["cerebellum", "brain"])]
out["prjna580502"] = dict(cerebellum=cer, cerebellum_median=st.median(cer), brain=brain, brain_median=st.median(brain),
                          nonneural={f"{t.label}": float(t.Hhla2_rpm) for t in nn.itertuples()},
                          nonneural_median=st.median(nn.Hhla2_rpm), nonneural_max=float(nn.Hhla2_rpm.max()),
                          nonneural_max_label=nn.loc[nn.Hhla2_rpm.idxmax(), "label"],
                          liver=float(nn[nn.tissue == "liver"].Hhla2_rpm.iloc[0]),
                          min_cerebellum_above_all=bool(min(cer) > nn.Hhla2_rpm.max()))
out["prjna580502"]["cerebellum_over_nonneural"] = out["prjna580502"]["cerebellum_median"] / out["prjna580502"]["nonneural_median"]
json.dump(out, open(RES / "gp_counts.json", "w"), indent=1)
print(R[["cohort", "label", "reads"] + [f"{g}_reads" for g in genes] + ["Hhla2_rpm"]].to_string())
print(json.dumps({k: v for k, v in out.items() if "Hhla2" in k or k.startswith("prj") or "controls" in k}, indent=1))
