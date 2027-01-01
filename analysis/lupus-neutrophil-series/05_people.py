"""Read identity between and within series, and the number of independent people per group.

Read identity, from the hashes of the first 100,000 R1 reads of every run (02_reads_geno.py):
  - each GSE261866 run against the GSE326777 run whose sample_id equals its library ID: fraction of position-matched
    identical sequences and fraction of shared read names; and its best match by shared read names among all
    GSE326777 runs;
  - every pair of runs within each series: fraction of shared read names (Illumina names include flowcell, lane, tile
    and coordinates, so distinct runs share none).
Same library: >= 99% shared read names. People: clusters joined by same reads, by the within-series duplicate, or by
genotype concordance >= 0.90 over >= 200 shared sites (04_concordance.py).
Writes results/reads_261866_vs_326777.tsv, results/reads_within.tsv, results/library_table.tsv,
results/people_counts.tsv, results/reads_summary.json.
"""
import itertools
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import RES, WORK

man = pd.read_csv(RES / "run_manifest.tsv", sep="\t", dtype={"library": str, "sample_id": str})
man["label"] = man.series + "|" + man.library
H = {}
for r in man.run:
    z = np.load(WORK / "heads" / f"{r}.npz")
    H[r] = {k: z[k] for k in ("tail", "seq", "seqqual")}
    assert len(H[r]["tail"]) == 100_000, r


def shared_names(a, b):
    return len(np.intersect1d(H[a]["tail"], H[b]["tail"])) / min(len(H[a]["tail"]), len(H[b]["tail"]))


m1, m3 = man[man.series == "GSE261866"], man[man.series == "GSE326777"]
sid2run3 = dict(zip(m3.sample_id, m3.run))
run2lib = dict(zip(man.run, man.library))
rows = []
for _, r in m1.iterrows():
    o = dict(gse261866_title=r.title, library_id=r.library, run=r.run)
    q = sid2run3.get(r.library)
    o["gse326777_same_sample_id"] = run2lib[q] if q else ""
    if q:
        o["positional_identical_seq"] = float((H[r.run]["seq"] == H[q]["seq"]).mean())
        o["shared_names_same_id"] = shared_names(r.run, q)
    best = max(m3.run, key=lambda x: shared_names(r.run, x))
    o["best_gse326777_by_names"] = run2lib[best]
    o["best_shared_names"] = shared_names(r.run, best)
    rows.append(o)
X = pd.DataFrame(rows).sort_values("library_id")
X.to_csv(RES / "reads_261866_vs_326777.tsv", sep="\t", index=False, float_format="%.5f")
W = []
for s in ("GSE261866", "GSE326777", "GSE293224"):
    runs = sorted(man[man.series == s].run)
    for a, b in itertools.combinations(runs, 2):
        W.append(dict(series=s, a=run2lib[a], b=run2lib[b], shared_names=shared_names(a, b)))
W = pd.DataFrame(W)
W.to_csv(RES / "reads_within.tsv", sep="\t", index=False, float_format="%.5f")

out = {}
X["same_library"] = X.best_shared_names >= 0.99
out["gse261866_columns_with_same_reads_in_gse326777"] = int(X.same_library.sum())
out["gse261866_columns"] = int(len(X))
out["by_sample_id_full_identity"] = int(((X.positional_identical_seq >= 0.99) & (X.shared_names_same_id >= 0.99)).sum())
out["by_sample_id_min_positional"] = float(X.positional_identical_seq.min())
out["columns_without_same_reads"] = X[~X.same_library][["gse261866_title", "best_shared_names"]].values.tolist()
out["sle_pmn13_best"] = X[X.gse261866_title == "sle_pmn13"][["best_gse326777_by_names", "best_shared_names"]].values.tolist()
for s, g in W.groupby("series"):
    out[f"within_{s}"] = {"pairs": int(len(g)), "pairs_sharing_ge_001": g[g.shared_names >= 0.01][["a", "b", "shared_names"]].values.tolist(),
                          "max_other": float(g[g.shared_names < 0.01].shared_names.max())}

# ------------------------------------------------------------------ people
CM = pd.read_csv(RES / "concordance.tsv", sep="\t", index_col=0)
NM = pd.read_csv(RES / "concordance_nshared.tsv", sep="\t", index_col=0)
par = {l: l for l in man.label}


def find(x):
    while par[x] != x:
        par[x] = par[par[x]]
        x = par[x]
    return x


links = []
for _, r in X[X.same_library].iterrows():
    links.append(("same_reads", f"GSE261866|{r.library_id}", f"GSE326777|{r.best_gse326777_by_names}"))
for _, r in W[W.shared_names >= 0.99].iterrows():
    links.append(("same_reads", f"{r.series}|{r.a}", f"{r.series}|{r.b}"))
for a, b in itertools.combinations(CM.index, 2):
    if NM.loc[a, b] >= 200 and CM.loc[a, b] >= 0.90:
        links.append(("genotype", a, b))
for t, a, b in links:
    par[find(a)] = find(b)
man["person"] = man.label.map(find)


def group(r, titled=False):
    if r.series == "GSE293224":
        src = r.title if titled else r.group_char
        return ("SLE" if "SLE" in src else "HC") + ("_adult" if ("adult" in src.lower()) else "_paed")
    if r.series == "GSE261866":
        return "SLE" if "lupus" in r.group_char else "HC"
    return r.group_char


man["group_corrected"] = man.apply(group, axis=1)
man["group_as_titled"] = man.apply(lambda r: group(r, titled=True), axis=1)
pc = []
for s in ("GSE293224", "GSE261866", "GSE326777"):
    t = man[man.series == s]
    for lab in ("corrected", "as_titled"):
        for g, tt in t.groupby(f"group_{lab}"):
            pc.append(dict(scope=s, labels=lab, group=g, libraries=len(tt), people=tt.person.nunique()))
u = man[man.series.isin(["GSE261866", "GSE326777"])]
for g, tt in u.groupby("group_corrected"):
    pc.append(dict(scope="GSE261866+GSE326777", labels="corrected", group=g, libraries=len(tt), people=tt.person.nunique()))
PC = pd.DataFrame(pc)
PC.to_csv(RES / "people_counts.tsv", sep="\t", index=False)
lt = man[["series", "gsm", "run", "title", "library", "group_as_titled", "group_corrected"]].copy()
lt["same_person_as"] = [";".join(sorted(x for x in man[man.person == p].label if x != l)) for p, l in zip(man.person, man.label)]
lt["genotyped"] = man.label.isin(CM.index)
lt.sort_values(["series", "library"]).to_csv(RES / "library_table.tsv", sep="\t", index=False)
out["links"] = [list(x) for x in links if x[0] == "genotype" or x[1].split("|")[0] == x[2].split("|")[0]]
json.dump(out, open(RES / "reads_summary.json", "w"), indent=1, sort_keys=True)
print(json.dumps(out, indent=1, sort_keys=True))
print(PC.to_string())
