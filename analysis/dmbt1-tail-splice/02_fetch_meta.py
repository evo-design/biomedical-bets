"""Fetch Snaptron sample metadata for runs with at least 10 incoming reads or any read into the tail acceptor.

Cached: a compilation whose metadata file exists is skipped, so a second run makes no requests.
Writes DATA/dmbt1-tail-splice/snaptron_meta/<compilation>_meta.tsv.gz.
"""
import io
import time
import urllib.request

import pandas as pd

from common import COMPS, D, RES

OUT = D / "snaptron_meta"
OUT.mkdir(parents=True, exist_ok=True)
BASE = "https://snaptron.cs.jhu.edu"
BATCH = 250

for comp in COMPS:
    outp = OUT / f"{comp}_meta.tsv.gz"
    if outp.exists():
        print(comp, "metadata cached")
        continue
    p = pd.read_csv(RES / "per_sample" / f"{comp}.tsv", sep="\t")
    ids = sorted(p.loc[(p.incoming >= 10) | (p.tail > 0) | (p.tail_acceptor_any > 0), "rail_id"].astype(int))
    frames = []
    for i in range(0, len(ids), BATCH):
        url = f"{BASE}/{comp}/samples?ids=" + ",".join(map(str, ids[i:i + BATCH]))
        for attempt in range(5):
            try:
                with urllib.request.urlopen(url, timeout=300) as r:
                    txt = r.read().decode("utf-8", errors="replace")
                break
            except OSError as e:
                print(f"WARNING {comp} batch {i}: {e}; retry {attempt}", flush=True)
                time.sleep(10 * (attempt + 1))
        else:
            raise RuntimeError(f"failed metadata batch {comp} {i}")
        frames.append(pd.read_csv(io.StringIO(txt), sep="\t", dtype=str, quoting=3, index_col=False))
        time.sleep(0.5)
    meta = pd.concat(frames, ignore_index=True)
    meta.to_csv(outp, sep="\t", index=False)
    print(comp, "requested", len(ids), "got", len(meta))
