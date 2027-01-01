"""Shared helpers for the Genebass (UK Biobank exome) gene-burden analyses of this bet.

Imported by the numbered scripts. Gene-specific settings live in config.py. Nothing here touches the network except
fetch(), which is used only by 00_fetch_genebass.py.

Conventions
  - Traits are Genebass analysis ids for inverse-normal transformed (irnt) continuous UK Biobank fields, so effects are
    in standard deviations (SD) of the transformed trait.
  - Per-variant standard errors are recovered from the reported coefficient and two-sided P value
    (SE = |beta| / z, z = Phi^-1(1 - P/2)); variants with P = 1 or beta = 0 carry no usable SE and are dropped from
    pooled estimates (they are counted and reported).
  - Pooled per-allele effects are fixed-effect inverse-variance weighted (IVW) means over the variants that Genebass
    placed in the gene's pLoF burden test for that trait (the analysis endpoint's marker list).
"""
import gzip
import json
import math
import re
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
from scipy import stats

AN = Path(__file__).resolve().parent
sys.path.insert(0, str(AN.parents[1] / "shared"))
from paths import DATA  # noqa: E402
import config as C  # noqa: E402

DL = DATA / C.SLUG / "dl" / "genebass"
RES = AN / "results"
API = "https://main.genebass.org/api"
UA = {"User-Agent": "biomedical-bets-analysis/1.0", "Accept-Encoding": "gzip"}
MASKS = ["pLoF", "missense|LC", "synonymous"]
EXOME_WIDE_P = 6.7e-7  # Genebass gene-burden significance threshold used in its paper


def aid(code):
    """Genebass analysis id of an irnt continuous UK Biobank field, both sexes."""
    return f"continuous-{code}-both_sexes--irnt"


def row_aid(r):
    return f"{r['trait_type']}-{r['phenocode']}-{r['pheno_sex']}-{r['coding']}-{r['modifier']}"


def mask_file(mask):
    return mask.replace("|", "")


def fetch(path, dest, tries=5):
    """Download API/path to DL/dest unless the file exists and is non-empty. HTTP or JSON errors are retried with a
    logged warning and re-raised after the last attempt."""
    dest = DL / dest
    if dest.exists() and dest.stat().st_size > 0:
        print(f"have {dest.name}")
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    url = f"{API}/{path}"
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=600) as r:
                body = r.read()
            if body[:2] == b"\x1f\x8b":
                body = gzip.decompress(body)
            parsed = json.loads(body)
            break
        except Exception as e:
            if k == tries - 1:
                raise
            print(f"WARNING retry {k + 1} for {url}: {type(e).__name__}: {e}", file=sys.stderr, flush=True)
            time.sleep(5 * 2 ** k)
    if not parsed:
        raise RuntimeError(f"empty response from {url}")
    dest.write_bytes(body)
    print(f"got  {dest.name} ({len(body)} bytes) from {url}", flush=True)
    time.sleep(1)


def load(name):
    return json.loads((DL / name).read_text())


def phewas(mask):
    d = load(f"phewas_{mask_file(mask)}.json")
    if not d["phewas"]:
        raise RuntimeError(f"empty PheWAS for {mask}")
    return d


def burden_row(mask, code):
    """Gene-burden row of one mask for one irnt continuous field."""
    rows = [r for r in phewas(mask)["phewas"] if row_aid(r) == aid(code)]
    if len(rows) != 1:
        raise RuntimeError(f"{mask} {code}: {len(rows)} PheWAS rows")
    return rows[0]


def signed_z(beta, p):
    p = max(float(p), 1e-300)
    return math.copysign(stats.norm.isf(p / 2), beta)


def variant_qc():
    return {v["variant_id"]: v for v in load("variant_qc.json")}


def burden_markers(code, mask="pLoF"):
    """Variant ids that Genebass placed in the gene's burden test of `mask` for this trait."""
    rows = [x for x in load(f"analysis_{aid(code)}.json") if x["annotation"] == mask]
    if len(rows) != 1:
        raise RuntimeError(f"analysis {code}: {len(rows)} rows for {mask}")
    return rows[0]


def variant_table(code, mask="pLoF"):
    """Per-variant rows (AC, beta, P, SE, annotation) for the variants of one burden mask and one trait."""
    an = burden_markers(code, mask)
    va = {x["variant_id"]: x for x in load(f"varassoc_{aid(code)}.json")}
    qc = variant_qc()
    out, missing = [], []
    for m in an["marker_ids"]:
        v = va.get(m)
        if v is None:
            missing.append(m)
            continue
        q = qc[m]
        beta, p = v["BETA"], v["Pvalue"]
        usable = beta is not None and p is not None and 0 < p < 1 and beta != 0
        se = float(abs(beta) / stats.norm.isf(p / 2)) if usable else float("nan")
        out.append(dict(variant_id=m, pos=int(m.split("-")[1]), ac=float(v["AC"]), af=float(v["AF"]),
                        beta=beta, p=p, se=se, usable=usable, consequence=q["consequence"],
                        hgvsp=q.get("hgvsp") or "", hgvsc=q.get("hgvsc") or "", lof=q.get("lof") or "",
                        lof_flags=q.get("lof_flags") or ""))
    if missing:
        print(f"WARNING {code} {mask}: {len(missing)} burden markers have no per-variant row: {missing}",
              file=sys.stderr)
    if not out:
        raise RuntimeError(f"{code} {mask}: no per-variant rows")
    return out, an, missing


def collapse_split_records(rows, max_bp=10):
    """Fold records that are one event split into several: within `max_bp` of the first record, with identical allele
    count, coefficient and P value (the same carriers). Returns (kept, merged); each merged row gets `merged_into`."""
    kept, merged = [], []
    for r in sorted(rows, key=lambda r: (r["pos"], r["variant_id"])):
        r["merged_into"] = ""
        host = next((k for k in kept if r["usable"] and k["usable"] and abs(r["pos"] - k["pos"]) <= max_bp
                     and r["ac"] == k["ac"] and r["beta"] == k["beta"] and r["p"] == k["p"]), None)
        if host is None:
            kept.append(r)
        else:
            r["merged_into"] = host["variant_id"]
            merged.append(r)
    return kept, merged


def ivw(rows):
    """Fixed-effect IVW mean of per-variant betas; returns beta, se, z, two-sided p, n variants, total AC."""
    rs = [r for r in rows if r["usable"]]
    if not rs:
        raise RuntimeError("no usable variants for IVW")
    w = np.array([1 / r["se"] ** 2 for r in rs])
    b = np.array([r["beta"] for r in rs])
    est = float((w * b).sum() / w.sum())
    se = float(1 / math.sqrt(w.sum()))
    z = est / se
    return dict(beta=est, se=se, z=z, p=float(2 * stats.norm.sf(abs(z))), n=len(rs),
                ac=float(sum(r["ac"] for r in rs)), q=float((w * (b - est) ** 2).sum()))


def allelic_series(rows, sign):
    """Leave-out checks of the IVW estimate. `sign` is the direction of the gene-burden coefficient."""
    rs = [r for r in rows if r["usable"]]
    allv = ivw(rs)
    strongest = min(rs, key=lambda r: (r["p"], -r["ac"]))
    largest = max(rs, key=lambda r: (r["ac"], -r["p"]))
    drop_strong = ivw([r for r in rs if r is not strongest])
    drop_large = ivw([r for r in rs if r is not largest])
    two = sorted(rs, key=lambda r: (r["p"], -r["ac"]))[:2]
    drop_two = ivw([r for r in rs if r not in two])
    loo = [ivw([r for r in rs if r is not x]) for x in rs]
    worst = min(loo, key=lambda d: sign * d["z"])  # the leave-one-out fit closest to null
    ac3 = [r for r in rs if r["ac"] >= 3]
    nom_same = [r for r in rs if r["p"] < 0.05 and np.sign(r["beta"]) == sign]
    nom_opp = [r for r in rs if r["p"] < 0.05 and np.sign(r["beta"]) != sign]
    return dict(
        all=allv, loo=loo, drop_strongest=drop_strong, drop_largest=drop_large, drop_two=drop_two, worst_loo=worst,
        ac3=ivw(ac3) if ac3 else None,
        strongest=strongest, largest=largest,
        n_variants=len(rows), n_usable=len(rs), total_ac=float(sum(r["ac"] for r in rows)),
        largest_share=largest["ac"] / float(sum(r["ac"] for r in rs)),
        n_ac3=len(ac3), n_ac3_same=sum(1 for r in ac3 if np.sign(r["beta"]) == sign),
        n_nominal_same=len(nom_same), n_nominal_opp=len(nom_opp),
        p_one_sided_drop_strongest=float(stats.norm.sf(sign * drop_strong["z"])),
        p_one_sided_worst_loo=float(stats.norm.sf(sign * worst["z"])),
    )


def write_tsv(path, rows, cols):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows:
            f.write("\t".join(fmt(r[c]) for c in cols) + "\n")


def fmt(x):
    if isinstance(x, (float, np.floating)):
        return repr(float(x)) if math.isfinite(x) else "nan"
    if isinstance(x, (bool, np.bool_)):
        return str(bool(x))
    return str(x)


def protein_position(r):
    """Amino-acid position of a variant from its HGVS (protein change, or coding position for splice variants)."""
    m = re.search(r"p\.[A-Z][a-z]{2}(\d+)", r["hgvsp"])
    if m:
        return int(m.group(1))
    m = re.search(r"c\.(\d+)", r["hgvsc"])
    if m:
        return (int(m.group(1)) + 2) // 3
    raise RuntimeError(f"no position for {r['variant_id']}")


def cds_length(gene):
    """Coding length (nucleotides) of the canonical transcript, from the CDS records Genebass serves with the gene."""
    return sum(e["stop"] - e["start"] + 1 for e in gene["exons"] if e["feature_type"] == "CDS")


def dump(name, d):
    RES.mkdir(parents=True, exist_ok=True)
    (RES / name).write_text(json.dumps(d, indent=1, sort_keys=True) + "\n")
