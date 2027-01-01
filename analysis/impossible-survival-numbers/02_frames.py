#!/usr/bin/env python3
"""Step 2: the two frames and the development split.

Frame rules (common.py): a record belongs to a frame if it has posted results and at least one posted outcome
measure whose title names a survival-type endpoint (overall or other survival, or a progression-, event-, disease-,
relapse-, recurrence-, failure-, metastasis- or leukemia-free measure; common.SURV_TITLE). The primary frame holds
such records with a condition in the MeSH Neoplasms tree (D009369 or a descendant, from the record's condition
terms and their MeSH ancestors); the secondary frame holds all other such records.

Development split: a seeded random 15% of the primary frame, plus every frame record listed in
development_records.txt (records inspected while the rules were developed). All other records form the validation
split. The secondary frame has no random development draw: rules are developed on the primary frame only.

Outputs: DATA/<slug>/frames/{primary,secondary}.jsonl.gz (full records), results/frames.tsv (one row per frame
record), results/frame_sizes.json.
"""
import gzip
import json
import random

from common import A, RES, FRAMES, snapshot_dir, iter_snapshot, nct_of, is_neoplasm, survival_measure_indices, \
    extract_cells, screenable

SEED = 20261228
DEV_FRACTION = 0.15


def main():
    snap = snapshot_dir()
    man = json.load(open(snap / "manifest.json"))
    FRAMES.mkdir(parents=True, exist_ok=True)
    RES.mkdir(exist_ok=True)
    prior = set((A / "development_records.txt").read_text().split())
    rows, n_all = [], 0
    outs = {k: gzip.open(FRAMES / f"{k}.jsonl.gz.part", "wt") for k in ("primary", "secondary")}
    for st in iter_snapshot(snap):
        n_all += 1
        if not st.get("hasResults"):
            raise SystemExit(f"{nct_of(st)} has no results flag in a results-only download")
        idx = survival_measure_indices(st)
        if not idx:
            continue
        frame = "primary" if is_neoplasm(st) else "secondary"
        outs[frame].write(json.dumps(st) + "\n")
        r, t, h = extract_cells(st)
        rows.append(dict(nct=nct_of(st), frame=frame, n_survival_measures=len(idx),
                         screenable=int(screenable(r, t, h)), n_rate_cells=sum(c["v"] is not None for c in r),
                         n_time_cells=sum(c["v"] is not None for c in t),
                         n_hr=sum(c["h"] is not None for c in h)))
    for k, f in outs.items():
        f.close()
        (FRAMES / f"{k}.jsonl.gz.part").rename(FRAMES / f"{k}.jsonl.gz")
    if n_all != man["studies"]:
        raise SystemExit(f"read {n_all} studies, manifest says {man['studies']}")
    primary = sorted(r["nct"] for r in rows if r["frame"] == "primary")
    k = round(DEV_FRACTION * len(primary))
    dev_random = set(random.Random(SEED).sample(primary, k))
    for r in rows:
        src = []
        if r["nct"] in dev_random:
            src.append("random")
        if r["nct"] in prior:
            src.append("listed")
        r["split"] = "development" if src else "validation"
        r["development_source"] = "+".join(src)
    rows.sort(key=lambda r: (r["frame"], r["nct"]))
    cols = ["nct", "frame", "split", "development_source", "n_survival_measures", "screenable", "n_rate_cells",
            "n_time_cells", "n_hr"]
    with open(RES / "frames.tsv", "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in cols) + "\n")
    sizes = dict(data_timestamp=man["data_timestamp"], api_version=man["api_version"], records_with_results=n_all,
                 seed=SEED, development_fraction=DEV_FRACTION, development_random_draw=k,
                 listed_development_records=len(prior),
                 listed_records_in_frames=sum(r["nct"] in prior for r in rows))
    for fr in ("primary", "secondary"):
        sub = [r for r in rows if r["frame"] == fr]
        sizes[fr] = dict(records=len(sub), screenable=sum(r["screenable"] for r in sub))
        for sp in ("development", "validation"):
            ss = [r for r in sub if r["split"] == sp]
            sizes[fr][sp] = dict(records=len(ss), screenable=sum(r["screenable"] for r in ss))
        sizes[fr]["development_by_source"] = {s: sum(r["development_source"] == s for r in sub)
                                              for s in ("random", "listed", "random+listed")}
    (RES / "frame_sizes.json").write_text(json.dumps(sizes, indent=1))
    print(json.dumps(sizes, indent=1))


if __name__ == "__main__":
    main()
