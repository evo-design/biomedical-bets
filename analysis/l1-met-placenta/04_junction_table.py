#!/usr/bin/env python3
"""Per-sample counts for L1-MET, the MET reference junctions and the controls, from the cached Snaptron responses.

L1-MET junctions (+ strand):
  J1     chr7:116724165-116724771 (primary; donor in the L1PA2 5' region)
  J1b    chr7:116724250-116724771 (GENCODE ENST00000495962 donor)
  L1any  every junction ending at 116724771 whose donor lies inside the L1PA2 (chr7:116718497-116724489)
  J2     the junction with the most TCGA reads that ends at the MET exon 3 acceptor (116731667) and starts between
         116724772 and 116731667 (L1-MET exon 2 to MET exon 3)
Reference junctions: H23 (MET exon 2 -> 3, host) and H12 (MET exon 1 -> 2, canonical first exon).
Noise set: every other unannotated + strand junction with both ends inside MET intron 2.
Controls: the positive controls and EGFRvIII (common.py).
Outputs: DATA/<slug>/met_samples.tsv.gz, DATA/<slug>/control_samples.tsv.gz, DATA/<slug>/intron2_noise_samples.tsv.gz,
results/met_junctions_used.tsv."""
import gzip
import pandas as pd
from common import (SNAP, BIG, RES, COMPS, J1, J1B, H23, H12, L1PA2, L1MET_ACCEPTOR_END, MET_EX3_ACC_END,
                    MET_INTRON2, POS_CONTROLS, EGFRVIII, parse_snaptron)

RES.mkdir(parents=True, exist_ok=True)


def load(path):
    with gzip.open(path, "rt") as f:
        return parse_snaptron(f.read())


met = {c: load(SNAP / "junctions" / f"MET_locus_{c}.tsv.gz") for c in COMPS}
for c, d in met.items():
    if len(d) == 0:
        raise SystemExit(f"empty MET locus response for {c}")


def pick(d, s, e):
    x = d[(d.start == s) & (d.end == e) & (d.strand == "+")]
    if len(x) > 1:
        raise SystemExit(f"duplicate junction {s}-{e}")
    return x.iloc[0] if len(x) else None


# J2: defined on TCGA (most reads), then looked up in every compilation
t = met["tcgav2"]
j2c = t[(t.end == MET_EX3_ACC_END) & (t.start > L1MET_ACCEPTOR_END) & (t.start < MET_EX3_ACC_END)].copy()
j2c["reads"] = j2c.samples.map(lambda m: sum(m.values()))
j2c = j2c.sort_values("reads", ascending=False)
if len(j2c) == 0:
    raise SystemExit("no candidate J2 junction in TCGA")
J2 = ("chr7", int(j2c.iloc[0].start), int(j2c.iloc[0].end), "+")
print("J2 =", J2, "TCGA reads", int(j2c.iloc[0].reads), "| runner-up reads",
      int(j2c.iloc[1].reads) if len(j2c) > 1 else 0, flush=True)

rows, used, noise = [], [], []
for comp in COMPS:
    d = met[comp]
    named = {"J1": pick(d, J1[1], J1[2]), "J1b": pick(d, J1B[1], J1B[2]), "J2": pick(d, J2[1], J2[2]),
             "H23": pick(d, H23[1], H23[2]), "H12": pick(d, H12[1], H12[2])}
    for k in ["H23", "H12"]:
        if named[k] is None or not int(named[k].annotated):
            raise SystemExit(f"{k} missing or unannotated in {comp}")
    l1 = d[(d.end == L1MET_ACCEPTOR_END) & (d.start - 1 >= L1PA2[1]) & (d.start - 1 <= L1PA2[2])]
    l1any = {}
    for sm in l1.samples:
        for k, v in sm.items():
            l1any[k] = l1any.get(k, 0) + v
    for k, r in named.items():
        used.append({"comp": comp, "name": k, "start": None if r is None else int(r.start),
                     "end": None if r is None else int(r.end), "annotated": None if r is None else int(r.annotated),
                     "n_samples": 0 if r is None else len(r.samples),
                     "reads": 0 if r is None else int(sum(r.samples.values()))})
    for _, r in l1.iterrows():
        used.append({"comp": comp, "name": "L1any_member", "start": int(r.start), "end": int(r.end),
                     "annotated": int(r.annotated), "n_samples": len(r.samples), "reads": int(sum(r.samples.values()))})
    ids = set(l1any)
    for r in named.values():
        if r is not None:
            ids |= set(r.samples)
    for i in sorted(ids):
        rec = {"comp": comp, "rail_id": i, "L1any": l1any.get(i, 0)}
        for k, r in named.items():
            rec[k] = 0 if r is None else r.samples.get(i, 0)
        rows.append(rec)
    # noise set: unannotated junctions with both ends inside MET intron 2, other than L1-MET junctions
    nz = d[(d.annotated == 0) & (d.start > MET_INTRON2[0]) & (d.end < MET_INTRON2[1])]
    nz = nz[~((nz.end == L1MET_ACCEPTOR_END) & (nz.start - 1 >= L1PA2[1]) & (nz.start - 1 <= L1PA2[2]))]
    nz = nz[~((nz.start == J2[1]) & (nz.end == J2[2]))]
    for _, r in nz.iterrows():
        for i, v in r.samples.items():
            noise.append((comp, int(r.start), int(r.end), i, v))
    print(comp, {k: (0 if r is None else len(r.samples)) for k, r in named.items()}, "L1any samples", len(l1any),
          "| intron-2 noise junctions", len(nz), flush=True)

pd.DataFrame(rows).sort_values(["comp", "rail_id"]).to_csv(BIG / "met_samples.tsv.gz", sep="\t", index=False)
pd.DataFrame(used).to_csv(RES / "met_junctions_used.tsv", sep="\t", index=False)
pd.DataFrame(noise, columns=["comp", "start", "end", "rail_id", "reads"]).sort_values(
    ["comp", "start", "end", "rail_id"]).to_csv(BIG / "intron2_noise_samples.tsv.gz", sep="\t", index=False)

# controls
crow = []
ctl = [(n, c, s, e, st) for n, c, s, e, st, *_ in POS_CONTROLS] + [("EGFRvIII",) + EGFRVIII]
for comp in COMPS:
    d = load(SNAP / "junctions" / f"controls_{comp}.tsv.gz")
    for name, c, s, e, st in ctl:
        x = d[(d.chrom == c) & (d.start == s) & (d.end == e)]
        if len(x) == 0:
            print(f"WARNING: control {name} not observed in {comp}; counted as zero", flush=True)
            continue
        for i, v in x.iloc[0].samples.items():
            crow.append((comp, name, i, v))
pd.DataFrame(crow, columns=["comp", "control", "rail_id", "reads"]).sort_values(
    ["comp", "control", "rail_id"]).to_csv(BIG / "control_samples.tsv.gz", sep="\t", index=False)
print("done", flush=True)
