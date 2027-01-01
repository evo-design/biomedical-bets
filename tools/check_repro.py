#!/usr/bin/env python3
"""Check that a bet's code reproduces its numbers and figures.

    python3 tools/check_repro.py <slug>              # re-run the whole pipeline (run_all.sh all)
    python3 tools/check_repro.py <slug> --figures    # re-run only the figure stage (run_all.sh figures)

Run from the repository root. The bet's analysis/<slug>/run_all.sh must accept "all" and "figures". The checker

  1. copies the current outputs (numbers.json, results/, figures/, site/assets/figures/<slug>/) to a snapshot under
     $BB_DATA/repro/<slug>/<time>/ (default data/repro/...),
  2. deletes them from the working tree (results/ only for a full run),
  3. runs analysis/<slug>/run_all.sh, and
  4. compares the new outputs with the snapshot: numbers.json must match (floats to 1e-9 relative), every figure PNG
     must match pixel for pixel, the site copies must equal the analysis copies, and result tables are compared
     byte for byte (differences there are listed as warnings).

It exits with status 1 on any failure. The snapshot is kept so that nothing is lost.
"""
import argparse
import datetime
import filecmp
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import matplotlib.image as mpimg

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "shared"))
from paths import DATA  # noqa: E402


def same_json(a, b, path=""):
    """Return a list of differences between two JSON values."""
    if isinstance(a, dict) and isinstance(b, dict):
        out = []
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                out.append(f"{path}/{k}: only in {'old' if k in a else 'new'}")
            else:
                out += same_json(a[k], b[k], f"{path}/{k}")
        return out
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return [f"{path}: list length {len(a)} -> {len(b)}"]
        return [d for i, (x, y) in enumerate(zip(a, b)) for d in same_json(x, y, f"{path}[{i}]")]
    if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        if (isinstance(a, float) and math.isnan(a)) and (isinstance(b, float) and math.isnan(b)):
            return []
        if math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-12):
            return []
    if a == b:
        return []
    return [f"{path}: {a!r} -> {b!r}"]


def same_png(a, b):
    x, y = mpimg.imread(a), mpimg.imread(b)
    if x.shape != y.shape:
        return f"size {x.shape} -> {y.shape}"
    d = np.abs(x.astype(float) - y.astype(float))
    if d.max() > 0:
        return f"{(d.max(axis=-1) > 0).mean():.2%} of pixels differ (max {d.max():.3f})"
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("slug")
    ap.add_argument("--figures", action="store_true", help="re-run only the figure stage")
    args = ap.parse_args()
    stage = "figures" if args.figures else "all"

    an = REPO / "analysis" / args.slug
    site = REPO / "site" / "assets" / "figures" / args.slug
    run = an / "run_all.sh"
    if not run.exists():
        sys.exit(f"missing {run}")
    old_figs = sorted((an / "figures").glob("*.png"))
    if not old_figs and not (an / "numbers.json").exists():
        sys.exit(f"no figures and no numbers.json in {an}; nothing to compare")
    if not old_figs:
        print("note: no figures; comparing numbers.json and results/ only")

    snap = DATA / "repro" / args.slug / datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    snap.mkdir(parents=True)
    for name in ("numbers.json", "results", "figures"):
        src = an / name
        if src.is_dir():
            shutil.copytree(src, snap / name)
        elif src.exists():
            shutil.copy2(src, snap / name)
    if site.exists():
        shutil.copytree(site, snap / "site")
    print(f"snapshot: {snap}")

    # Remove the outputs so that the run has to recreate them.
    (an / "numbers.json").unlink(missing_ok=True)
    shutil.rmtree(an / "figures", ignore_errors=True)
    for p in site.glob("*.png"):
        p.unlink()
    if stage == "all":
        shutil.rmtree(an / "results", ignore_errors=True)

    print(f"running: bash {run.relative_to(REPO)} {stage}")
    r = subprocess.run(["bash", str(run), stage], cwd=REPO)
    if r.returncode != 0:
        print(f"FAIL: run_all.sh {stage} exited with {r.returncode}; previous outputs are in {snap}")
        sys.exit(1)

    fails, warns = [], []
    if (snap / "numbers.json").exists():
        if not (an / "numbers.json").exists():
            fails.append("numbers.json was not recreated")
        else:
            diffs = same_json(json.load(open(snap / "numbers.json")), json.load(open(an / "numbers.json")))
            fails += [f"numbers.json {d}" for d in diffs[:30]]
            if len(diffs) > 30:
                fails.append(f"numbers.json: {len(diffs) - 30} more differences")

    for old in sorted((snap / "figures").glob("*.png")):
        new = an / "figures" / old.name
        if not new.exists():
            fails.append(f"figures/{old.name} was not recreated")
            continue
        d = same_png(old, new)
        if d:
            fails.append(f"figures/{old.name}: {d}")
    for old in sorted((snap / "site").glob("*.png")) if (snap / "site").exists() else []:
        new = site / old.name
        if not new.exists():
            fails.append(f"site copy {old.name} was not recreated")
        elif (an / "figures" / old.name).exists() and not filecmp.cmp(new, an / "figures" / old.name, shallow=False):
            fails.append(f"site copy {old.name} differs from analysis/{args.slug}/figures/{old.name}")

    if stage == "all" and (snap / "results").exists():
        for old in sorted(p for p in (snap / "results").rglob("*") if p.is_file()):
            rel = old.relative_to(snap / "results")
            new = an / "results" / rel
            if not new.exists():
                warns.append(f"results/{rel} was not recreated")
            elif not filecmp.cmp(old, new, shallow=False):
                warns.append(f"results/{rel} differs")

    for w in warns:
        print(f"warning: {w}")
    for f in fails:
        print(f"FAIL: {f}")
    if fails:
        print(f"previous outputs are in {snap}")
        sys.exit(1)
    n = len(list((snap / 'figures').glob('*.png'))) if (snap / 'figures').exists() else 0
    print(f"OK: {args.slug} ({stage}) reproduces numbers.json and {n} figure(s) exactly")


if __name__ == "__main__":
    main()
