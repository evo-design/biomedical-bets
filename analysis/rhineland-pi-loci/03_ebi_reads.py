"""Step 3: read GWAS Catalog harmonised summary statistics at the variants of interest (single tabix windows over HTTP,
cached under DATA/rhineland-pi-loci/ebi/), align every row to the variant's alternative allele, and write one long table.

Reads
  lown_complete   Landstra Model 1: the two PI species with the fewest measured participants that have a harmonised
                  index (PI 18:0/18:3, n 3,966; PI 18:0/22:4, n 4,294; checked below in order of n, which skips
                  PI 18:2/18:2, n 2,382, for lack of an index) and two species measured in everyone
                  (CE FA12:0 and Cer FA16:0, n 7,280), at RONLY23, CTRL, and PICTRL
  species         Landstra Model 1 PI 16:0/18:2, 18:0/18:1, and 18:0/18:2 (16:0/18:1 has no harmonised index) at
                  RONLY23 and PICTRL
  replication     the same four PI species (16:0/18:1, 16:0/18:2, 18:0/18:1, 18:0/18:2) plus PI 18:0/20:4 in CLSA
                  (Chen 2023) and GCKD (Schlosser 2023) at RONLY23 and PICTRL
  lown_nonpi      the three non-PI Landstra Model 1 species with the fewest participants that have a harmonised index,
                  at RONLY23 and CTRL
"""
import pandas as pd

from common import RES, WORK, studies, read_rows, alt_stats, get_tbi, harm_url, NotFound, NREQ

st = studies()
loc = dict(zip(st.accession, st.sumstats_location))
pi = pd.read_csv(RES / "rare_pi_leads.tsv", sep="\t")
ron = pi[pi["sub"] != "both"].leadVariantId.tolist()
ctrl = pd.read_csv(RES / "ctrl.tsv", sep="\t").leadVariantId.tolist()
pictrl = pd.read_csv(RES / "pictrl.tsv", sep="\t").leadVariantId.tolist()

LOWN = ["GCST90830330", "GCST90830334"]
COMPLETE = ["GCST90829960", "GCST90829987"]
LAND_SP = {"16:0/18:1": "GCST90830322", "16:0/18:2": "GCST90830323", "18:0/18:1": "GCST90830328",
           "18:0/18:2": "GCST90830329"}
REP = {"CLSA": {"16:0/18:1": "GCST90200080", "16:0/18:2": "GCST90200332", "18:0/18:1": "GCST90200077",
                "18:0/18:2": "GCST90200067", "18:0/20:4": "GCST90199649"},
       "GCKD": {"16:0/18:1": "GCST90264272", "16:0/18:2": "GCST90264268", "18:0/18:1": "GCST90264294",
                "18:0/18:2": "GCST90264291", "18:0/20:4": "GCST90264285"}}

out, log = [], []
# the two lowest-n PI Landstra Model 1 species with a harmonised index must be LOWN (used by 04_analyze.py and 07_fig2.py)
lp = st[(st.pmid == "42069741") & st.trait.fillna("").str.contains("Model 1", regex=False)
        & st.trait.fillna("").str.startswith("Phosphatidylinositol")].sort_values(["n", "accession"])
sel = []
for r in lp.itertuples():
    if len(sel) == 2:
        break
    try:
        get_tbi(harm_url(r.sumstats_location, r.accession), r.accession)
    except NotFound:
        log.append(dict(read="lown_pi_selection", accession=r.accession, status="no harmonised index"))
        print("lown_pi_selection skips", r.accession, r.trait, r.n, flush=True)
        continue
    sel.append(r.accession)
if sel != LOWN:
    raise RuntimeError(f"lowest-n PI species with a harmonised index are {sel}, not {LOWN}")

jobs = []   # (read, accession, cohort, species, variants)
for a in LOWN + COMPLETE:
    jobs.append(("lown_complete", a, "Landstra", "", ron + ctrl))
    jobs.append(("lown_complete", a, "Landstra", "", pictrl))
for sp, a in LAND_SP.items():
    jobs.append(("species", a, "Landstra", sp, ron + pictrl))
for coh, mp in REP.items():
    for sp, a in mp.items():
        jobs.append(("replication", a, coh, sp, ron + pictrl))

for read, acc, coh, sp, vs in jobs:
    try:
        rows = read_rows(acc, loc[acc], vs)
    except NotFound:
        log.append(dict(read=read, accession=acc, status="no harmonised index"))
        continue
    log.append(dict(read=read, accession=acc, status="ok"))
    for v in vs:
        for a, (b, se, f, pv) in alt_stats(rows, v).items():
            out.append(dict(read=read, accession=a, cohort=coh, species=sp, variant=v, beta=b, se=se, af=f, p=pv))
    print(read, acc, "requests so far", NREQ[0], flush=True)

# three lowest-n non-PI Landstra Model 1 species with a harmonised index
lm = st[(st.pmid == "42069741") & st.trait.fillna("").str.contains("Model 1", regex=False)
        & ~st.trait.fillna("").str.startswith("Phosphatidylinositol")].sort_values(["n", "accession"])
done = 0
for r in lm.itertuples():
    if done == 3:
        break
    try:
        rows = read_rows(r.accession, r.sumstats_location, ron + ctrl)
    except NotFound:
        log.append(dict(read="lown_nonpi", accession=r.accession, status="no harmonised index"))
        continue
    done += 1
    log.append(dict(read="lown_nonpi", accession=r.accession, status="ok"))
    for v in ron + ctrl:
        for a, (b, se, f, pv) in alt_stats(rows, v).items():
            out.append(dict(read="lown_nonpi", accession=a, cohort="Landstra", species=r.trait, variant=v, beta=b,
                            se=se, af=f, p=pv))
    print("lown_nonpi", r.accession, r.trait, r.n, "requests so far", NREQ[0], flush=True)

O = pd.DataFrame(out).drop_duplicates(["read", "accession", "variant"]).sort_values(["read", "accession", "variant"])
O.to_csv(WORK / "ebi_aligned.tsv.gz", sep="\t", index=False)
pd.DataFrame(log).drop_duplicates().to_csv(RES / "ebi_read_log.tsv", sep="\t", index=False)
print("aligned rows", len(O), "network requests", NREQ[0])
