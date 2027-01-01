#!/usr/bin/env python3
"""Fetch junction read counts from the Snaptron web API (recount3 alignments) and cache them gzipped.

- srav3h sample metadata: the rows of the heart and cell-type studies listed in common.py are extracted from the full
  Snaptron srav3h samples.tsv into srav3h_selected_samples.tsv (rewritten on every run).
- ERBB2: every + strand junction inside the MANE gene span, for gtexv2 (GTEx v8), tcgav2 (TCGA) and srav3h (the selected
  studies only, one cached file per study and chunk of 250 runs).
- Control events (EGFRvIII, MET exon 14 skipping, ERBB4 CYT-2, Bcl-xS): each target and reference junction by exact
  coordinates, for gtexv2 and tcgav2.
Requests are sequential (one at a time) with retries.
"""
import gzip
from common import *

ex, J = erbb2_junctions()
reg = f"chr17:{ex.loc[1, 'start']}-{ex.loc[27, 'end']}"
with open(SNAP / "srav3h_samples.tsv") as f:
    hdr = f.readline()
    i_s, i_r = hdr.rstrip("\n").split("\t").index("study"), 0
    keep = [ln for ln in f if ln.split("\t", i_s + 1)[i_s] in SRA_STUDIES]
keep.sort(key=lambda ln: int(ln.split("\t", 1)[0]))
with open(SNAP / "srav3h_selected_samples.tsv", "w") as f:
    f.write(hdr + "".join(keep))
print("srav3h metadata rows kept:", len(keep), flush=True)
rails = sra_rails()
print(reg, len(rails), "srav3h runs in", len({v[0] for v in rails.values()}), "studies", flush=True)


def save(url, out, min_lines=2):
    if out.exists():
        print("have", out.name, flush=True)
        return
    txt = fetch(url)
    if txt.count("\n") < min_lines:
        raise SystemExit(f"no junctions returned: {url[:200]}")
    with gzip.open(out, "wt") as f:
        f.write(txt)
    print(out.name, txt.count("\n") - 1, "junctions", flush=True)


base = "https://snaptron.cs.jhu.edu"
save(f"{base}/gtexv2/snaptron?regions={reg}&rfilter=strand:%2B", SNAP / "erbb2_gtexv2.tsv.gz")
save(f"{base}/tcgav2/snaptron?regions={reg}&rfilter=strand:%2B", SNAP / "erbb2_tcgav2.tsv.gz")
for study in sorted(SRA_STUDIES):
    ids = sorted(r for r, v in rails.items() if v[0] == study)
    for k in range(0, len(ids), 250):      # the sids list is split into chunks to keep URLs short
        save(f"{base}/srav3h/snaptron?regions={reg}&rfilter=strand:%2B&sids=" + ",".join(map(str, ids[k:k + 250])),
             SNAP / f"erbb2_srav3h_{study}_{k // 250:02d}.tsv.gz", min_lines=1)

for name, c in CONTROLS.items():
    tag = name.replace(" ", "_").replace("-", "")
    strand = "%2B" if c["strand"] == "+" else "-"
    for comp in ("gtexv2", "tcgav2"):
        for k, (s, e) in enumerate([c["target"]] + c["ref"]):
            out = SNAP / f"ctrl_{tag}_{comp}_{k}.tsv.gz"
            save(f"{base}/{comp}/snaptron?regions={c['chrom']}:{s}-{e}&exact=1&rfilter=strand:{strand}", out,
                 min_lines=1)
