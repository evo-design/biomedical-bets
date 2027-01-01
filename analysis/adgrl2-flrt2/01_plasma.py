"""Olink FLRT2 at rs3748770 (UK Biobank and a Greek isolate cohort), the locus table, and FLRT2 at other loci.

Writes results/olink_variants.tsv (UKB-PPP FLRT2 at rs3748770 and at the TENM2, LRP1, and ADGRL3 variants; NELL1 and
CNTN2 at LRP1 R1993W; Png et al. FLRT2 at rs3748770; UK Biobank serum GGT at rs3748770 and at rs1363490 and rs7726117, which
aligns the TENM2 alleles) and results/locus.tsv (UKB-PPP FLRT2 across chr1:81.5-82.1 Mb)."""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import REGIONS, V, at, load, write_tsv

rows = []
for r in REGIONS[REGIONS.cohort.isin(["UKB-PPP", "Png", "UKB"])].itertuples():
    d = load(r.acc, r.chrom)
    for rs, (ch, pos, al) in V.items():
        if ch != r.chrom or not (r.start <= pos <= r.end):
            continue
        e = at(d, pos, al)
        if e is None:
            raise SystemExit(f"{rs} absent from {r.acc}")
        rows.append(dict(cohort=r.cohort, protein=r.protein, acc=r.acc, variant=rs, allele=al, **e))
ov = pd.DataFrame(rows).drop_duplicates(["cohort", "protein", "variant"]).sort_values(
    ["cohort", "protein", "variant"]).reset_index(drop=True)
write_tsv(ov, "olink_variants.tsv")
print(ov[["cohort", "protein", "variant", "allele", "beta", "se", "z", "p", "eaf"]].to_string(index=False))

f = load("GCST90469248", "1")
f = f[(f.base_pair_location >= 81500000) & (f.base_pair_location <= 82100000)]
loc = f[["base_pair_location", "rsid", "effect_allele", "other_allele", "effect_allele_frequency", "beta", "z",
         "p_value"]].reset_index(drop=True)
write_tsv(loc, "locus.tsv")
top = loc.loc[loc.z.abs().idxmax()]
print(f"locus: {len(loc)} variants; top {top.rsid} at {top.base_pair_location} z {top.z:.1f}; "
      f"p < 5e-8 at {(loc.p_value < 5e-8).sum()}")
