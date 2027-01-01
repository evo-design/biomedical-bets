#!/usr/bin/env python3
"""Usage of census events in living human tissue and cells (Snaptron srav3h), to separate real ALE usage from
post-mortem and RNA-degradation artefacts in GTEx.

Cohorts (srav3h rail_ids, selected from sample metadata saved under BIG/snaptron/living/):
  heart_surgical   left-ventricle tissue obtained at surgery, transplantation or biopsy: ERP009437 (DCM, n=384),
                   SRP151309 (failing and non-failing LV), SRP162743 (LV biopsies), SRP186138 (HCM and control LV)
  ipsc_cm          stem-cell-derived cardiomyocytes, untreated or vehicle: SRP148659 (DMSO), SRP100634, SRP182965
                   (standard medium), SRP154009 (normoxia), SRP144316 (WT)
  brain_surgical   temporal neocortex and hippocampus resected for epilepsy: SRP216012, SRP187565, SRP108851
  neurons          stem-cell-derived neurons: ERP109789, SRP131174 (differentiated only), SRP022028
For each census event passing F4 pooled usage = entry / (entry + canonical) per cohort.
Output: results/living_cohorts.json, results/living_psi.tsv
"""
import glob, gzip, json, sys
import numpy as np, pandas as pd
from common import *

LIV = SNAP / "living"
meta = {}
for f in glob.glob(str(LIV / "study_title_*.tsv")):
    for ln in open(f).read().split("\n")[1:]:
        p = ln.split("\t")
        if len(p) > 30:
            meta[int(p[2])] = (p[4], p[25])


def pick(study, must=None, mustnot=None):
    out = []
    for rid, (st, attr) in meta.items():
        if st != study:
            continue
        a = attr.lower()
        if must and not any(m in a for m in must):
            continue
        if mustnot and any(m in a for m in mustnot):
            continue
        out.append(rid)
    return sorted(out)


cohorts = {
    "heart_surgical": {"ERP009437": pick("ERP009437"), "SRP151309": pick("SRP151309"), "SRP162743": pick("SRP162743"),
                       "SRP186138": pick("SRP186138")},
    "ipsc_cm": {"SRP148659": pick("SRP148659", must=["drug;;dmso"]), "SRP100634": pick("SRP100634"),
                "SRP182965": pick("SRP182965", must=["standard medium"]), "SRP154009": pick("SRP154009", must=["normoxia"]),
                "SRP144316": pick("SRP144316", must=["genotype/variation;;wt"])},
    "brain_surgical": {"SRP216012": pick("SRP216012"), "SRP187565": pick("SRP187565"), "SRP108851": pick("SRP108851")},
    "neurons": {"ERP109789": pick("ERP109789"), "SRP131174": pick("SRP131174", mustnot=["differentiation time;;0 days"]),
                "SRP022028": pick("SRP022028")},
}
json.dump(cohorts, open(RES / "living_cohorts.json", "w"), indent=1)
for k, v in cohorts.items():
    print(k, {s: len(r) for s, r in v.items()}, flush=True)
    for s, r in v.items():
        if not r:
            raise SystemExit(f"empty cohort {k}/{s}")

cand = pd.read_csv(RES / "junction_candidates_filtered.tsv", sep="\t")
ev = cand[cand.F4].copy()
genes = sorted(ev.gene.unique())
models = load_models()
(SNAP / "srav3h_living").mkdir(exist_ok=True)
mode = sys.argv[1] if len(sys.argv) > 1 else "all"
if mode == "fetch":   # 07_living_tissue.py fetch <shard> <nshards>
    i, n = int(sys.argv[2]), int(sys.argv[3])
    fetch_genes = genes[i::n]
elif mode == "analyze":
    fetch_genes = []
else:
    fetch_genes = genes
for gname in fetch_genes:
    g = models[gname]
    reg = f"{g['chrom']}:{g['start']}-{g['end']}"
    for coh, studies in cohorts.items():
        out = SNAP / "srav3h_living" / f"{gname}.{coh}.tsv.gz"
        if out.exists():
            continue
        rails = sorted({r for v in studies.values() for r in v})
        txt = fetch(f"https://snaptron.cs.jhu.edu/srav3h/snaptron?regions={reg}&rfilter=strand:{g['strand']}&sids={','.join(map(str, rails))}")
        with gzip.open(out, "wt") as f:
            f.write(txt)
    print("fetched", gname, flush=True)
if mode == "fetch":
    sys.exit(0)

rows = []
for gname in genes:
    for coh, studies in cohorts.items():
        jm = {(j["start"], j["end"]): j["samples"] for j in parse_snaptron(gzip.open(SNAP / "srav3h_living" / f"{gname}.{coh}.tsv.gz", "rt").read())}
        rails = {r for v in studies.values() for r in v}
        for r in ev[ev.gene == gname].itertuples():
            inc, can = jm.get((r.junc_start, r.junc_end), {}), jm.get((r.can_s, r.can_e), {})
            a = sum(inc.get(x, 0) for x in rails); b = sum(can.get(x, 0) for x in rails)
            n = sum(1 for x in rails if inc.get(x, 0) + can.get(x, 0) >= 5)
            per = [inc.get(x, 0) / (inc.get(x, 0) + can.get(x, 0)) for x in rails if inc.get(x, 0) + can.get(x, 0) >= 10]
            rows.append({"event": r.event, "gene": gname, "cohort": coh, "entry": a, "canonical": b, "n_expr": n,
                         "psi": a / (a + b) if a + b >= 50 else np.nan,
                         "median_sample_psi": float(np.median(per)) if len(per) >= 5 else np.nan, "n_samples10": len(per)})
pd.DataFrame(rows).to_csv(RES / "living_psi.tsv", sep="\t", index=False)
print("done")
