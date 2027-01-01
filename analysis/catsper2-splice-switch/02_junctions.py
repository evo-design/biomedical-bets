"""Step 2: use of the two CATSPER2 exon 11 acceptors in GTEx v8 RNA-seq (Snaptron gtexv2 junctions).

Reads of the junctions ending at the MANE acceptor (intron start 43632935, minus strand) and at the in-frame acceptor
6 nt downstream (intron start 43632929) are summed per sequencing run and per GTEx tissue sample (runs of the same
SAMPID are summed). Samples with at least MIN_READS reads at the two acceptors are classified by the alternative share
a / (m + a): MANE only (< 0.1), mixed, or alternative only (> 0.9). The c.1179-2A>T A allele removes the MANE AG, so
alternative-only samples are inferred A/A homozygotes; genotypes were not called.
Reads at a third acceptor 8 nt downstream of the MANE acceptor (intron start 43632927), which shifts the frame, are
counted per sample and summarized for the testis donor classes. Testis is also summarized per donor. Outputs (results/): junction_samples.tsv (per GTEx sample),
junction_testis_donors.tsv, junction_summary.tsv
"""
import collections
import sys

import numpy as np
import pandas as pd

from common import ALT_INTRON_START, ALT_ONLY, DL, FS_INTRON_START, MANE_INTRON_START, MANE_ONLY, MIN_READS, write_tsv

j = pd.read_csv(DL / "snaptron" / "catsper2_junctions.tsv", sep="\t", dtype=str)
if j.empty:
    raise SystemExit("no Snaptron junction rows")
M, A, FS = collections.Counter(), collections.Counter(), collections.Counter()   # FS: frameshifting acceptor, 8 nt
for _, x in j.iterrows():
    if x["strand"] != "-":
        continue
    st = int(x["start"])
    tgt = M if st == MANE_INTRON_START else (A if st == ALT_INTRON_START else (FS if st == FS_INTRON_START else None))
    if tgt is None:
        continue
    for t in x["samples"].strip(",").split(","):
        s, c = t.split(":")
        tgt[int(s)] += int(c)
runs = sorted(set(M) | set(A))   # runs with reads at the two in-frame acceptors
meta = pd.read_csv(DL / "snaptron" / "gtexv2_samples.tsv", sep="\t", usecols=["rail_id", "SAMPID", "SUBJID", "SMTSD"],
                   dtype={"rail_id": int}, low_memory=False).set_index("rail_id")
miss = [r for r in runs if r not in meta.index]
if miss:
    print(f"WARNING: {len(miss)} runs without metadata")
r = pd.DataFrame({"rail_id": runs, "mane": [M[x] for x in runs], "alt": [A[x] for x in runs]})
r = r.join(meta, on="rail_id")
# runs without a donor ID (the K-562 cell line, which GTEx sequenced as a control) count in the run totals but not in
# the sample and donor summaries
nod = r.SUBJID.isna() | r.SAMPID.isna() | r.SMTSD.isna()
if nod.any():
    print(f"note: {int(nod.sum())} runs without a donor ID ({', '.join(sorted(r[nod].SMTSD.fillna('unknown').unique()))}; "
          f"{int(r[nod].mane.sum())} reference and {int(r[nod].alt.sum())} backup reads) left out of the sample summaries", file=sys.stderr)
rd = r[~nod]
s = rd.groupby(["SAMPID", "SUBJID", "SMTSD"], as_index=False)[["mane", "alt"]].sum()
s["runs"] = rd.groupby("SAMPID").size().reindex(s.SAMPID).values
s["total"] = s.mane + s.alt
# reads at the frameshifting acceptor per sample, from every run with such reads
fsr = pd.DataFrame({"rail_id": list(FS), "fs": list(FS.values())}).join(meta, on="rail_id").dropna(subset=["SAMPID"])
s["fs"] = s.SAMPID.map(fsr.groupby("SAMPID").fs.sum()).fillna(0).astype(int)
s["alt_share"] = s.alt / s.total


def cls(f):
    return "MANE only" if f < MANE_ONLY else ("alternative only" if f > ALT_ONLY else "mixed")


s["class"] = [cls(f) if t >= MIN_READS else "too few reads" for f, t in zip(s.alt_share, s.total)]
write_tsv(s.sort_values(["SMTSD", "SAMPID"]), "junction_samples.tsv")

rows = [{"scope": "runs, any reads", "n": len(r), "mane": int(r.mane.sum()), "alt": int(r.alt.sum())},
        {"scope": "samples, any reads", "n": len(s), "mane": int(s.mane.sum()), "alt": int(s.alt.sum())}]
# testis per donor (a donor's testis runs and samples summed), the unit that carries one genotype
t = s[s.SMTSD == "Testis"].groupby("SUBJID", as_index=False)[["mane", "alt", "fs"]].sum()
t["total"] = t.mane + t.alt
t["alt_share"] = t.alt / t.total
t["class"] = [cls(f) if n >= MIN_READS else "too few reads" for f, n in zip(t.alt_share, t.total)]
write_tsv(t.sort_values("SUBJID"), "junction_testis_donors.tsv")
for scope, sub in (("samples >= min reads", s[s.total >= MIN_READS]),
                   ("testis samples >= min reads", s[(s.total >= MIN_READS) & (s.SMTSD == "Testis")]),
                   ("testis donors >= min reads", t[t.total >= MIN_READS].assign(SUBJID=lambda d: d.SUBJID))):
    rows.append({"scope": scope, "n": len(sub), "mane": int(sub.mane.sum()), "alt": int(sub.alt.sum()),
                 "donors": sub.SUBJID.nunique()})
    for k in ("MANE only", "mixed", "alternative only"):
        c = sub[sub["class"] == k]
        rows.append({"scope": scope, "class": k, "n": len(c), "median_total": float(np.median(c.total)) if len(c) else None,
                     "share": len(c) / len(sub)})
# frameshifting acceptor 8 nt downstream: its share of the reads at all three acceptors, testis donors by class
tc = t[t.total >= MIN_READS]
for k in ("MANE only", "mixed", "alternative only"):
    c = tc[tc["class"] == k]
    three = c.mane + c.alt + c.fs
    rows.append({"scope": "testis donors, three acceptors", "class": k, "n": len(c), "mane": int(c.mane.sum()),
                 "alt": int(c.alt.sum()), "fs": int(c.fs.sum()), "fs_share": c.fs.sum() / three.sum(),
                 "fs_share_max": float((c.fs / three).max()), "alt_share_of_three_min": float((c.alt / three).min()),
                 "n_alt_share_of_three_le_90": int((c.alt / three <= ALT_ONLY).sum())})
# per-donor consistency of the class across tissues (cis genotype check)
cl = s[s.total >= MIN_READS]
don = cl.groupby("SUBJID")["class"].agg(lambda x: x.nunique())
multi = cl.groupby("SUBJID").size()
rows.append({"scope": "donors with >= 2 classified samples", "n": int((multi >= 2).sum()),
             "consistent": int(((don == 1) & (multi >= 2)).sum())})
# inferred testis genotypes against Hardy-Weinberg proportions
c = t[t.total >= MIN_READS]
n_aa, n_het, n_ref = [(c["class"] == k).sum() for k in ("alternative only", "mixed", "MANE only")]
q = (2 * n_aa + n_het) / (2 * len(c))
rows.append({"scope": "testis donors, Hardy-Weinberg", "n": len(c), "q_alt": q, "aa_obs": n_aa,
             "aa_exp": len(c) * q * q, "het_obs": n_het, "het_exp": 2 * len(c) * q * (1 - q), "ref_obs": n_ref,
             "ref_exp": len(c) * (1 - q) ** 2})
summ = pd.DataFrame(rows)
summ["alt_over_mane"] = summ.alt / summ.mane
write_tsv(summ, "junction_summary.tsv")
print(summ.to_string(index=False))
