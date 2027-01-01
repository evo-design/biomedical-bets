#!/usr/bin/env python3
"""Placental prevalence with one count per placenta, a cluster bootstrap over studies, and strata.

Several well-covered runs can come from one placenta (two runs of one library, or one donor sequenced at two centres).
The file placenta_same_donor.tsv (written by a large language model from the SRA sample and donor fields) lists them, with the metadata evidence. Every other run is its own placenta.
To catch a missed pair, the script stops if two well-covered tissue runs of one study share a non-empty sample title
or a donor attribute (DONOR_ID, donor, individual, isolate) and are not listed.
A placenta is well covered if at least one of its runs is (exon 2 to 3 reads >= R90) and positive if any of its
well-covered runs has >= 2 J1 reads (in these data every run of a listed placenta agrees).
Cluster bootstrap: studies resampled with replacement (10,000 draws, fixed seed); prevalence = positive placentas /
well-covered placentas in the draw; 2.5th and 97.5th percentiles.
Outputs: results/placenta_donors.tsv, results/numbers_donors.json."""
import json
import re
import numpy as np
import pandas as pd
from common import BIG, HERE, RES, SEED, MIN_READS, wilson

pw = json.load(open(RES / "numbers_power.json"))
R90 = pw["R90_host_reads"]
pr = pd.read_csv(RES / "placenta_runs.tsv", sep="\t")
ms = pd.read_csv(BIG / "met_samples.tsv.gz", sep="\t")
d = pr.merge(ms[ms.comp == "srav3h"][["rail_id", "J1", "H23"]], on="rail_id", how="left")
d[["J1", "H23"]] = d[["J1", "H23"]].fillna(0).astype(int)
w = d[(d.group == "tissue") & (d.H23 >= R90)].copy()
w["pos"] = w.J1 >= MIN_READS

same = pd.read_csv(HERE / "placenta_same_donor.tsv", sep="\t")
w["placenta"] = w.external_id.map(dict(zip(same.external_id, same.placenta_id))).fillna(w.external_id)
missing = set(same.external_id) - set(w.external_id)
if missing:
    raise SystemExit(f"placenta_same_donor.tsv lists runs that are not well-covered tissue runs: {sorted(missing)}")

# guard: unlisted runs of one study that share a sample title or a donor attribute
meta = pd.read_csv(BIG / "meta_sra.tsv.gz", sep="\t", dtype=str, usecols=["external_id", "sample_attributes"])
w = w.merge(meta, on="external_id", how="left")
pat = re.compile(r"(?:^|\|)(?:DONOR_ID|donor|individual|isolate);;([^|]+)")


def donor_attr(s):
    m = pat.search(s) if isinstance(s, str) else None
    v = m.group(1).strip() if m else ""
    return "" if v.lower() in ("", "na", "not applicable", "term placenta") else v


w["donor_attr"] = w.sample_attributes.map(donor_attr)
for key in ["sample_title", "donor_attr"]:
    k = w[key].fillna("").astype(str)
    dup = w[(k != "") & w.assign(_k=k).duplicated(["study", "_k"], keep=False)]
    for (st, v), x in dup.assign(_k=k[dup.index]).groupby(["study", "_k"]):
        if x.placenta.nunique() > 1:
            raise SystemExit(f"runs {list(x.external_id)} of {st} share {key} {v!r} but are not listed as one placenta")

p = w.groupby("placenta").agg(study=("study", "first"), compartment=("compartment", "first"),
                              trimester=("trimester", "first"), runs=("external_id", "size"),
                              runs_pos=("pos", "sum"), pos=("pos", "any")).reset_index()
p["runs_pos"] = p.runs_pos.astype(int)
p.sort_values(["study", "placenta"]).to_csv(RES / "placenta_donors.tsv", sep="\t", index=False)

N = {"placentas_with_two_runs": int((p.runs > 1).sum()),
     "discordant_placentas": int(((p.runs_pos > 0) & (p.runs_pos < p.runs)).sum())}


def summ(x, lab):
    lo, hi = wilson(int(x.pos.sum()), len(x))
    N[lab] = {"n": int(len(x)), "pos": int(x.pos.sum()), "prev_pct": round(100 * x.pos.mean(), 1),
              "lo_pct": round(100 * lo, 1), "hi_pct": round(100 * hi, 1), "studies": int(x.study.nunique())}


summ(p, "donor_all")
summ(p[p.compartment != "decidua"], "donor_villi_whole")
summ(p[p.compartment == "decidua"], "donor_decidua")
summ(p[(p.compartment != "decidua") & (p.trimester == "first")], "donor_first_villi_whole")
summ(p[(p.compartment != "decidua") & (p.trimester == "term")], "donor_term_villi_whole")
# run-level first-trimester stratum without decidua (Fig. 1B)
fv = w[(w.compartment != "decidua") & (w.trimester == "first")]
lo, hi = wilson(int(fv.pos.sum()), len(fv))
N["runs_first_villi_whole"] = {"n": int(len(fv)), "pos": int(fv.pos.sum()), "prev_pct": round(100 * fv.pos.mean(), 1),
                               "lo_pct": round(100 * lo, 1), "hi_pct": round(100 * hi, 1)}

# cluster bootstrap over studies (placenta level, and run level for comparison)
rng = np.random.default_rng(SEED)
studies = sorted(p.study.unique())
ps = p.groupby("study").agg(n=("pos", "size"), k=("pos", "sum"))
rs = w.groupby("study").agg(n=("pos", "size"), k=("pos", "sum"))
draws = rng.integers(0, len(studies), size=(10000, len(studies)))
for lab, t in [("boot_donor", ps), ("boot_runs", rs)]:
    n = t.loc[studies, "n"].values[draws].sum(1)
    k = t.loc[studies, "k"].values[draws].sum(1)
    q = np.percentile(k / n, [2.5, 97.5])
    N[lab] = {"lo_pct": round(100 * q[0], 1), "hi_pct": round(100 * q[1], 1), "draws": 10000}

# library type by placenta (villi or whole placenta; library types read from SRA fields by a language model)
lib = pd.read_csv(HERE / "placenta_library_review.tsv", sep="\t")
p["library_type"] = p.study.map(dict(zip(lib.study, lib.library_type))).fillna("not stated")
w["library_type"] = w.study.map(dict(zip(lib.study, lib.library_type))).fillna("not stated")
for lt in ["poly(A)", "rRNA-depleted"]:
    xp = p[(p.library_type == lt) & (p.compartment != "decidua")]
    xr = w[(w.library_type == lt) & (w.compartment != "decidua")]
    key = "polyA" if lt == "poly(A)" else "rRNA_depleted"
    N[f"lib_{key}_villi_whole"] = {"runs": int(len(xr)), "runs_pos": int(xr.pos.sum()),
                                   "placentas": int(len(xp)), "placentas_pos": int(xp.pos.sum())}
xd = w[w.compartment == "decidua"]
N["decidua_runs_polyA"] = int((xd.library_type == "poly(A)").sum())
N["decidua_runs"] = int(len(xd))
json.dump(N, open(RES / "numbers_donors.json", "w"), indent=1)
print(json.dumps(N, indent=1))
