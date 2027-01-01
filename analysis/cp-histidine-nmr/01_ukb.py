"""UK Biobank NMR histidine (whole file): distance-clumped leads and the regions to read in the other studies.

Rows with P < 5e-8 and minor allele frequency of at least 1% are clumped by distance: the strongest variant becomes a
lead and every variant within 500 kb of it is dropped, and so on down the list.

Writes results/ukb_leads.tsv, results/ukb_named.tsv (rows at the variants of common.VARIANTS), and
results/regions.txt (chromosome, start, end of every lead and named variant, for remote tabix).
"""
import numpy as np
import pandas as pd

from common import CLUMP, GWAS, GWS_MLOGP, MAF_MIN, RES, STUDIES, VARIANTS

COLS = {"chromosome": "chr", "base_pair_location": "pos", "effect_allele": "ea", "other_allele": "oa", "beta": "beta",
        "standard_error": "se", "effect_allele_frequency": "eaf", "neg_log_10_p_value": "mlogp", "rsid": "rsid"}

named = pd.DataFrame([(rs, *v) for rs, v in VARIANTS.items()], columns=["rsid_named", "chr", "pos", "oa_named", "ea_named"])
gws, at_named, n_rows = [], [], 0
for c in pd.read_csv(GWAS / STUDIES["ukb"]["file"], sep="\t", usecols=list(COLS), chunksize=2_000_000,
                     dtype={"chromosome": str, "effect_allele": str, "other_allele": str}):
    c = c.rename(columns=COLS)
    n_rows += len(c)
    maf = np.minimum(c.eaf, 1 - c.eaf)
    gws.append(c[(c.mlogp > GWS_MLOGP) & (maf >= MAF_MIN)])
    at_named.append(c.merge(named, on=["chr", "pos"]))
gws = pd.concat(gws).sort_values(["mlogp", "chr", "pos"], ascending=[False, True, True])
print(f"UK Biobank: {n_rows:,} rows, {len(gws):,} with P < 5e-8 and MAF >= {MAF_MIN}", flush=True)
if gws.empty:
    raise SystemExit("no genome-wide significant UK Biobank rows: check the input file")

leads = []
for r in gws.itertuples(index=False):
    if not any(r.chr == L.chr and abs(r.pos - L.pos) <= CLUMP for L in leads):
        leads.append(r)
leads = pd.DataFrame(leads)
leads["lead"] = leads.chr + "_" + leads.pos.astype(str) + "_" + leads.oa + "_" + leads.ea
leads.to_csv(RES / "ukb_leads.tsv", sep="\t", index=False)
print(f"UK Biobank leads: {len(leads)}", flush=True)

at_named = pd.concat(at_named)
at_named = at_named[at_named.apply(lambda r: {r.ea, r.oa} == {r.ea_named, r.oa_named}, axis=1)]
if set(at_named.rsid_named) != set(VARIANTS):
    print("WARNING: named variants missing from UK Biobank:", sorted(set(VARIANTS) - set(at_named.rsid_named)))
at_named.to_csv(RES / "ukb_named.tsv", sep="\t", index=False)

reg = pd.concat([leads[["chr", "pos"]], named[["chr", "pos"]]]).drop_duplicates()
reg["key"] = reg.chr.map(lambda x: int(x) if x.isdigit() else 100)
reg = reg.sort_values(["key", "pos"])
with open(RES / "regions.txt", "w") as fh:
    for r in reg.itertuples(index=False):
        fh.write(f"{r.chr}\t{r.pos}\t{r.pos}\n")
print("regions:", len(reg))
