#!/usr/bin/env python3
"""Stream the raw Tahoe-100M single-cell parquet shards and reduce each one to per-well, per-cell-line pseudobulk counts.

Tahoe-100M (CC0) is 3,388 parquet shards on HuggingFace (tahoebio/Tahoe-100M), each holding about 28,000 cells with
their raw UMI counts as (gene token, count) lists. Keeping all shards would take about 320 GB, so this step downloads
each shard at a pinned revision, checks its size and SHA-256 against the repository listing, reduces it, and deletes
it. The reduction for shard i is written to DATA/cfb-ras-inhibitors/tahoe_reduced/shard_<i>.tsv.gz and is the cached
form of the download: a shard whose reduction exists is skipped, and deleting that folder makes the step re-stream.

Reduction, per (sample, cell line) within a shard:
  n_cells      number of cells
  umi          total UMIs over real gene tokens (token >= 3; token 1 is a per-cell marker with value -2)
  <GENE>       summed UMIs of each gene in PANEL
  CFB_pos      number of cells with at least one CFB UMI
Step 02 sums these over shards; samples map to plates and drugs through the Tahoe sample metadata.

Usage: 01_tahoe_stream.py [--workers N] [--limit K]
"""
import argparse
import concurrent.futures as cf
import gzip
import hashlib
import json
import os
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.compute as pc
import pyarrow.parquet as pq
import requests

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

SLUG = "cfb-ras-inhibitors"
REV = "349e2a55f5538a3e73b32a06c6bdd8e9e87011e8"  # tahoebio/Tahoe-100M revision used here (2026-10-14)
BASE = f"https://huggingface.co/datasets/tahoebio/Tahoe-100M/resolve/{REV}/"
TREE = f"https://huggingface.co/api/datasets/tahoebio/Tahoe-100M/tree/{REV}/data"
NSHARD = 3388
DL = DATA / SLUG / "dl" / "tahoe"
RED = DATA / SLUG / "tahoe_reduced"

# Complement, MAPK output, interferon and inflammation, proliferation and arrest, housekeeping.
PANEL = ("CFB C3 C2 CFH CFI CFD C1R C1S C4A C4B C5 C7 SERPING1 CD55 CD59 CD46 CFP CFHR1 "
         "DUSP6 DUSP4 ETV4 ETV5 SPRY2 SPRY4 FOSL1 PHLDA1 EGR1 IER3 CCND1 MYC SPRED1 EPHA2 "
         "STAT1 STAT2 IRF1 IRF9 GBP1 IFIT1 IFIT3 ISG15 MX1 OAS1 IFI27 IFI6 HLA-A HLA-B B2M SOCS3 STAT3 NFKBIA "
         "TNFAIP3 RELB NFKB2 CEBPB CEBPD CXCL8 IL6 CCL2 CXCL1 LCN2 SAA1 IL1B IL32 ICAM1 TGFB2 SERPINE1 IGFBP3 "
         "CDKN1A CDKN1B CDKN2A MKI67 TOP2A CCNB1 MCM2 E2F1 CCNE2 PCNA GDF15 MDM2 TRIM22 "
         "ACTB GAPDH RPLP0").split()


def shard_manifest():
    """Name, size and LFS SHA-256 of every data shard at REV (cached as JSON)."""
    path = DL / "shard_manifest.json"
    if path.exists():
        return json.loads(path.read_text())
    out, url = {}, TREE
    while url:
        r = requests.get(url, timeout=120)
        r.raise_for_status()
        for x in r.json():
            if x["type"] == "file" and x["path"].endswith(".parquet"):
                out[x["path"]] = {"size": x["size"], "sha256": x["lfs"]["oid"]}
        url = r.links.get("next", {}).get("url")
    if len(out) != NSHARD:
        raise RuntimeError(f"expected {NSHARD} shards in the listing, found {len(out)}")
    DL.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(dict(sorted(out.items())), indent=0))
    return out


def download(rel, size, sha, dest, tries=8):
    last = None
    for t in range(tries):
        try:
            h = hashlib.sha256()
            n = 0
            with requests.get(BASE + rel, stream=True, timeout=(30, 300)) as r:
                if r.status_code == 429 or r.status_code >= 500:
                    wait = float(r.headers.get("Retry-After", 0) or 0)
                    raise IOError(f"HTTP {r.status_code}; retry after {wait}")
                r.raise_for_status()
                with open(dest, "wb") as f:
                    for chunk in r.iter_content(1 << 22):
                        f.write(chunk)
                        h.update(chunk)
                        n += len(chunk)
            if n != size or h.hexdigest() != sha:
                raise IOError(f"size/hash mismatch for {rel}: {n} bytes, {h.hexdigest()}")
            return
        except Exception as e:  # network or rate limit: back off and retry, then fail loudly
            last = e
            print(f"  retry {t + 1}/{tries} {rel}: {e}", flush=True)
            time.sleep(min(300, 10 * 2 ** t))
    raise RuntimeError(f"download failed for {rel}: {last}")


def reduce_shard(path, tok_pos, npanel, cfb_j):
    pf = pq.ParquetFile(path)
    tb = pf.read(columns=["genes", "expressions", "sample", "cell_line_id"])
    g = tb.column("genes").combine_chunks()
    e = tb.column("expressions").combine_chunks()
    gf = pc.list_flatten(g).to_numpy()
    ef = pc.list_flatten(e).to_numpy().astype(np.float64)
    par = pc.list_parent_indices(g).to_numpy()
    ncell = tb.num_rows
    real = gf >= 3
    if (ef[real] < 0).any():
        raise RuntimeError(f"negative counts on gene tokens in {path}")
    nzero = int((ef[real] == 0).sum())
    if nzero:  # a few zero-valued entries occur (e.g. on the last token id); they add nothing to any sum
        print(f"  note: {nzero} zero-valued gene entries in {Path(path).name}", flush=True)
    umi = np.bincount(par[real], weights=ef[real], minlength=ncell)
    pos = np.full(len(gf), -1, dtype=np.int64)
    inb = gf < len(tok_pos)
    pos[inb] = tok_pos[gf[inb]]
    m = pos >= 0
    cnt = np.bincount(par[m] * npanel + pos[m], weights=ef[m], minlength=ncell * npanel).reshape(ncell, npanel)
    df = pd.DataFrame(cnt, columns=PANEL)
    df.insert(0, "umi", umi)
    df.insert(0, "n_cells", 1)
    df["CFB_pos"] = (cnt[:, cfb_j] > 0).astype(int)
    df.insert(0, "cell_line_id", tb.column("cell_line_id").to_numpy(zero_copy_only=False).astype(str))
    df.insert(0, "sample", tb.column("sample").to_numpy(zero_copy_only=False).astype(str))
    out = df.groupby(["sample", "cell_line_id"], sort=True).sum().reset_index()
    return out, ncell


def work(args):
    i, rel, size, sha, tok_pos, npanel, cfb_j, tmpdir = args
    target = RED / f"shard_{i:05d}.tsv.gz"
    if target.exists():
        return i, 0, "cached"
    t0 = time.time()
    local = Path(tmpdir) / f"s{i:05d}.parquet"
    download(rel, size, sha, local)
    try:
        out, ncell = reduce_shard(local, tok_pos, npanel, cfb_j)
    finally:
        local.unlink(missing_ok=True)
    if out.empty:
        raise RuntimeError(f"shard {i} gave no rows")
    part = target.with_suffix(".part")
    with gzip.open(part, "wt", compresslevel=6) as f:
        out.to_csv(f, sep="\t", index=False, float_format="%.0f")
    os.replace(part, target)
    return i, ncell, f"{time.time() - t0:.0f}s"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", "4")))
    ap.add_argument("--limit", type=int, default=NSHARD)
    a = ap.parse_args()
    RED.mkdir(parents=True, exist_ok=True)
    man = shard_manifest()
    gm = pd.read_parquet(DL / "gene_metadata.parquet")
    sym2tok = dict(zip(gm["gene_symbol"], gm["token_id"].astype(int)))
    missing = [x for x in PANEL if x not in sym2tok]
    if missing:
        raise RuntimeError(f"panel genes missing from gene_metadata: {missing}")
    tok_pos = np.full(int(gm["token_id"].max()) + 1, -1, dtype=np.int64)
    for j, x in enumerate(PANEL):
        tok_pos[sym2tok[x]] = j
    cfb_j = PANEL.index("CFB")
    rels = sorted(man)[: a.limit]
    tmpdir = tempfile.mkdtemp(prefix="bb_cfb_", dir=os.environ.get("TMPDIR", "/tmp"))
    jobs = [(int(r.split("-")[1]), r, man[r]["size"], man[r]["sha256"], tok_pos, len(PANEL), cfb_j, tmpdir)
            for r in rels]
    t0, done, cells = time.time(), 0, 0
    with cf.ProcessPoolExecutor(max_workers=a.workers) as pool:
        for i, n, msg in pool.map(work, jobs, chunksize=1):
            done += 1
            cells += n
            if done % 50 == 0 or done == len(jobs):
                print(f"{done}/{len(jobs)} shards; {cells} new cells; t={time.time() - t0:.0f}s (last {i}: {msg})",
                      flush=True)
    os.rmdir(tmpdir)
    have = len(list(RED.glob("shard_*.tsv.gz")))
    if have < len(jobs):
        raise RuntimeError(f"only {have} of {len(jobs)} shard reductions present")
    print(f"done: {have} shard reductions in {RED}", flush=True)


if __name__ == "__main__":
    main()
