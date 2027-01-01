"""Compute cell-class contrasts, treating the donor as the independent unit."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

HERE = Path(__file__).resolve().parent
OUT = HERE / "results"
rng = np.random.default_rng(919)
draws = 20000


def compare(log_values, ages):
    """Medians on a log2 scale. The bootstrap samples donors within each age group."""
    young = log_values[ages < 1].to_numpy()
    older = log_values[(ages >= 3) & (ages < 18)].to_numpy()
    assert len(young) and len(older) and np.isfinite(np.r_[young, older]).all()

    def bootstrap(x):
        return np.median(rng.choice(x, (draws, len(x))), axis=1)

    delta = np.median(older) - np.median(young)
    lo, hi = np.quantile(bootstrap(older) - bootstrap(young), [0.025, 0.975])
    return dict(infants=len(young), older=len(older), infant_median=2**np.median(young),
                child_median=2**np.median(older), shift=delta, fold=2**delta, low=2**lo, high=2**hi,
                older_higher=int((older[:, None] > young).sum()), pairs=len(older)*len(young),
                p=mannwhitneyu(young, older, alternative="two-sided", method="exact").pvalue)


donors = pd.read_table(OUT / "herring.tsv").pivot(index="person", columns="group")
libraries = pd.read_table(OUT / "libraries.tsv")
ages = donors.age.ex
lx_cells = donors.nuclei.lx
ex_cells = donors.nuclei.ex
rna = np.log2(1 + donors.SCN1A)
ratio = rna.ex - rna.lx
samples = pd.DataFrame(dict(age=ages, ex=rna.ex, lx=rna.lx, log_ratio=ratio, ratio=2**ratio))
samples.to_csv(OUT / "donor_ratios.tsv", sep="\t")

checks = {}
for label in ["ex", "lx", "inh", "all"]:
    checks[label] = compare(rna[label], ages)
checks["paired"] = compare(ratio, ages)
checks["all_inhibitory"] = compare(rna.ex - rna.inh, ages)
for label in ["simple", "loose", "deep"]:
    checks[label] = compare(rna[label+"_ex"] - rna[label+"_lx"], ages)
for label, include in {
    "area9": donors.area.ex == "BA9",
    "at_least_100": (ex_cells >= 100) & (lx_cells >= 100),
    "lot7": ages.index.isin(libraries.loc[libraries.lot == 7, "person"]),
    "without_RL2986": ~ages.index.isin(libraries.loc[libraries.library == "RL2986", "person"]),
}.items():
    checks[label] = compare(ratio[include], ages[include])
for gene in ["SCN2A", "SCN8A"]:
    v = np.log2(1 + donors[gene])
    checks[gene] = compare(v.ex - v.lx, ages)

checks["PVALB_in_lx"] = compare(np.log2(1 + donors.PVALB.lx), ages)
checks["detection"] = compare(np.log2((donors.detected.ex / ex_cells) /
                                      (donors.detected.lx / lx_cells)), ages)
checks["no_offset"] = compare(np.log2(donors.SCN1A.ex / donors.SCN1A.lx), ages)
raw_ratio = (donors.SCN1A.ex * donors.depth.ex / ex_cells) / (donors.SCN1A.lx * donors.depth.lx / lx_cells)
checks["per_nucleus"] = compare(np.log2(raw_ratio), ages)
for cls in ["ex", "lx"]:
    depth = donors.depth[cls] / donors.nuclei[cls]
    checks["capture_"+cls] = compare(np.log2(depth), ages)
    checks["raw_"+cls] = compare(np.log2(donors.SCN1A[cls] * depth / 1e6), ages)
for group in ["cux2_ex", "tle4_ex"]:
    checks[group] = compare(rna[group] - rna.lx, ages)

vel = pd.read_table(OUT / "velmeshev.tsv")
checks["velmeshev"] = compare(np.log2(vel.ratio), vel.years)
nonmatch = vel[~vel.possible_match]
checks["velmeshev_without_matches"] = compare(np.log2(nonmatch.ratio), nonmatch.years)
v9 = vel[vel.Region == "BA9"]
checks["velmeshev_area9"] = compare(np.log2(v9.ratio), v9.years)

jeff = pd.read_table(OUT / "jeffries.tsv")
for group in ["inb", "inb-pv", "inb-sst"]:
    checks["jeffries_"+group] = compare(np.log2(jeff.ext / jeff[group]), jeff.age)

for layer in ["L2-3", "L4", "L5-6", "L5-6-CC"]:
    checks["jeffries_"+layer] = compare(np.log2(jeff[layer] / jeff.inb), jeff.age)

# the other library batch that spans both age groups (one infant and one older donor); computed last so that the
# bootstrap draws of the comparisons above do not change
in_lot5 = ages.index.isin(libraries.loc[libraries.lot == 5, "person"])
checks["lot5"] = compare(ratio[in_lot5], ages[in_lot5])
lot_groups = libraries.drop_duplicates("person").assign(
    young=lambda x: x.age < 1, older=lambda x: (x.age >= 3) & (x.age < 18)).groupby("lot")[["young", "older"]].any()
lot7_older = libraries[(libraries.lot == 7) & (libraries.age >= 3)]
# the batch holding the most older donors, and how many infants it holds
lot_counts = libraries.drop_duplicates("person").assign(
    young=lambda x: x.age < 1, older=lambda x: (x.age >= 3) & (x.age < 18)).groupby("lot")[["young", "older"]].sum()
top_lot = lot_counts.older.idxmax()
older_lx = lx_cells[(ages >= 3) & (ages < 18)]

leaves = []
for i in ages[(ages < 1) | (ages >= 3)].index:
    shift = np.median(ratio[(ages >= 3) & (ages.index != i)]) - np.median(ratio[(ages < 1) & (ages.index != i)])
    leaves.append(2**shift)
mid = 2**ratio[(ages >= 1) & (ages < 3)]
rho, p = spearmanr(ages, ratio)
summary = dict(donors=len(ages), libraries=libraries.library.nunique(),
               older_min=ages[ages >= 3].min(), older_max=ages.max(),
               toddler_count=len(mid), toddler_low=mid.min(), toddler_high=mid.max(),
               n_below_one=int((ratio < 0).sum()), rho=rho, rho_p=p,
               smallest_lx=int(lx_cells.min()), smallest_ex=int(ex_cells.min()),
               leave_one_min=min(leaves), leave_one_max=max(leaves),
               jeffries_ages=jeff.age.to_list(), velmeshev_total=len(vel),
               velmeshev_oldest=int(vel.years.max()), draws=draws,
               lots_spanning_both=int((lot_groups.young & lot_groups.older).sum()),
               lot7_areas=int(libraries[libraries.lot == 7].area.nunique()),
               lot7_older_areas=int(lot7_older.area.nunique()),
               top_older_lot_older=int(lot_counts.older[top_lot]), top_older_lot_infants=int(lot_counts.young[top_lot]),
               older_lx_below_100=int((older_lx < 100).sum()), older_lx_below_100_max=int(older_lx[older_lx < 100].max()))
pd.DataFrame.from_dict(checks, orient="index").to_csv(OUT / "contrasts.tsv", index_label="comparison", sep="\t")
(HERE / "numbers.json").write_text(json.dumps(dict(summary=summary, contrasts=checks), indent=2,
                                            sort_keys=True, allow_nan=False) + "\n")
