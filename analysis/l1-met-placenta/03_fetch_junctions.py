#!/usr/bin/env python3
"""Fetch splice-junction counts from the Snaptron web API for the MET locus and the control junctions.

For each compilation (tcgav2, gtexv2, srav3h):
  1. every + strand junction contained in the MET locus (GENCODE v44 MANE span), which holds L1-MET (J1, J1b, J2),
     the canonical MET junctions (host H23, first-exon junction H12) and all other MET junctions;
  2. the positive-control junctions (TE-derived first exon to next exon; common.POS_CONTROLS) and EGFRvIII, by exact
     coordinates.
Responses are cached gzipped under DATA/<slug>/snaptron/junctions/ and not fetched again."""
from common import SNAP, BASE, COMPS, MET_LOCUS, POS_CONTROLS, EGFRVIII, cached

out = SNAP / "junctions"
out.mkdir(parents=True, exist_ok=True)
chrom, a, b = MET_LOCUS
for comp in COMPS:
    txt = cached(out / f"MET_locus_{comp}.tsv.gz",
                 f"{BASE}/{comp}/snaptron?regions={chrom}:{a}-{b}&contains=1&rfilter=strand:%2B")
    print(comp, "MET locus:", txt.count("\n") - 1, "junctions", flush=True)
    regs = [f"{c}:{s}-{e}" for _, c, s, e, *_ in POS_CONTROLS] + [f"{EGFRVIII[0]}:{EGFRVIII[1]}-{EGFRVIII[2]}"]
    txt = cached(out / f"controls_{comp}.tsv.gz", f"{BASE}/{comp}/snaptron?regions={','.join(regs)}&exact=1")
    print(comp, "controls:", txt.count("\n") - 1, "junctions returned of", len(regs), flush=True)
print("done", flush=True)
