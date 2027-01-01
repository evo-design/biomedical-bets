#!/usr/bin/env python3
"""Linkage disequilibrium between the European lead rs112174050 and its two proxies (called by fetch_data.sh).

Queries the Ensembl REST pairwise LD endpoint (1000 Genomes phase 3, European super-population and the Finnish sample)
and keeps each JSON answer under DATA/parathyroid-1p32/ensembl/ (existing non-empty files are kept). Writes
results/ld_proxies.tsv (variant pair, population, r2, D') for 08_numbers.py. A missing or empty answer stops the run.
"""
import json
import subprocess
import sys
import time
from pathlib import Path

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from paths import DATA  # noqa: E402

D = DATA / "parathyroid-1p32" / "ensembl"
LEAD = "rs112174050"
PROXIES = ["rs113487566", "rs41287288"]
POPS = ["EUR", "FIN"]
E = "https://rest.ensembl.org"


def get(url, dest):
    if dest.exists() and dest.stat().st_size > 0:
        return json.loads(dest.read_text())
    dest.parent.mkdir(parents=True, exist_ok=True)
    for i in range(5):
        r = subprocess.run(["curl", "-sSf", "--max-time", "120", "-A", "biomedical-bets-analysis/1.0", url],
                           capture_output=True, text=True)
        if r.returncode == 0:
            d = json.loads(r.stdout)
            if isinstance(d, dict) and d.get("error"):
                raise RuntimeError(f"{url}: {d['error']}")
            dest.write_text(r.stdout)
            time.sleep(0.5)
            return d
        print(f"WARN curl rc {r.returncode} for {url} (attempt {i + 1})", file=sys.stderr, flush=True)
        time.sleep(10 * (i + 1))
    raise RuntimeError(f"download failed: {url}")


rows = []
for pr in PROXIES:
    for pop in POPS:
        d = get(f"{E}/ld/human/pairwise/{LEAD}/{pr}?population_name=1000GENOMES:phase_3:{pop};content-type=application/json",
                D / f"ld_{LEAD}_{pr}_{pop}.json")
        if len(d) != 1:
            raise RuntimeError(f"Ensembl LD returned {len(d)} rows for {LEAD}-{pr} in {pop}")
        rows.append((LEAD, pr, pop, float(d[0]["r2"]), float(d[0]["d_prime"])))
(A / "results").mkdir(exist_ok=True)
with open(A / "results" / "ld_proxies.tsv", "w") as f:
    f.write("lead\tproxy\tpopulation\tr2\td_prime\n")
    for r in rows:
        f.write("\t".join(map(str, r)) + "\n")
print("\n".join(map(str, rows)))
