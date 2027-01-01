"""CLSA plasma FAD summary statistics (Chen et al. 2023, GCST90200376, harmonised to GRCh38): one pass over the file.
Writes
  results/clsa_instruments.tsv  the rows at every variant in common.VARIANTS, aligned to the allele named there
  results/clsa_locus.tsv        every variant within 250 kb of rs2706762
  results/clsa_manhattan.tsv    all variants with P < 0.001 and a thinned sample of the rest (minor allele frequency >= 1%)
  results/clsa_loci.tsv         distance-clumped loci (1 Mb) with lead P < 1e-6
Light step: one core, about 3 minutes, under 2 GB.
"""
import numpy as np
import pandas as pd

from common import CLSA_FAD, RES, VARIANTS, PCYOX1_WINDOW

COLS = ["chromosome", "base_pair_location", "effect_allele", "other_allele", "beta", "standard_error",
        "effect_allele_frequency", "p_value", "rsid"]
want = {(c, p) for c, p, _, _ in VARIANTS.values()}
inst, locus, man = [], [], []
n_total = 0
for i, ch in enumerate(pd.read_csv(CLSA_FAD, sep="\t", usecols=COLS, dtype={"chromosome": str}, chunksize=1_000_000)):
    n_total += len(ch)
    ch = ch.dropna(subset=["beta", "standard_error", "p_value"])
    key = list(zip(ch.chromosome, ch.base_pair_location))
    inst.append(ch[[k in want for k in key]])
    c, lo, hi = PCYOX1_WINDOW
    locus.append(ch[(ch.chromosome == c) & ch.base_pair_location.between(lo, hi)])
    maf = np.minimum(ch.effect_allele_frequency, 1 - ch.effect_allele_frequency)
    common_ = ch[maf >= 0.01]
    # keep every variant with P < 0.001 and others with probability 0.001 / P (a fixed hash of the position), so that
    # the plotted density is flat in -log10 P below 3 and continuous at the threshold
    u = (common_.base_pair_location.values.astype(np.uint64) * np.uint64(2654435761) % np.uint64(2 ** 32)) / 2 ** 32
    man.append(common_[(common_.p_value < 1e-3) | (u < 1e-3 / common_.p_value.values)])
print("rows read:", n_total, flush=True)
if n_total < 1_000_000:
    raise SystemExit("suspiciously few rows in the CLSA file")

inst = pd.concat(inst)
rows = []
for rs, (c, p, allele, other) in VARIANTS.items():
    r = inst[(inst.chromosome == c) & (inst.base_pair_location == p)]
    r = r[[{a, b} == {allele, other} for a, b in zip(r.effect_allele, r.other_allele)]]
    if len(r) != 1:
        raise SystemExit(f"{rs}: expected one CLSA row at {c}:{p}, found {len(r)}")
    r = r.iloc[0]
    if allele == r.effect_allele:
        s, eaf = 1, r.effect_allele_frequency
    elif allele == r.other_allele:
        s, eaf = -1, 1 - r.effect_allele_frequency
    else:
        raise SystemExit(f"{rs}: allele {allele} not in {r.effect_allele}/{r.other_allele}")
    rows.append(dict(rsid=rs, chromosome=c, position=p, allele=allele, beta=s * r.beta, se=r.standard_error,
                     z=s * r.beta / r.standard_error, p=r.p_value, allele_freq=eaf))
pd.DataFrame(rows).to_csv(RES / "clsa_instruments.tsv", sep="\t", index=False)

locus = pd.concat(locus).sort_values("base_pair_location")
locus.to_csv(RES / "clsa_locus.tsv", sep="\t", index=False)

man = pd.concat(man)
man = man[["chromosome", "base_pair_location", "p_value", "rsid"]]
man = man[man.chromosome.isin([str(k) for k in range(1, 23)])]
man["chrn"] = man.chromosome.astype(int)
man = man.sort_values(["chrn", "base_pair_location"]).drop(columns="chrn")
man.to_csv(RES / "clsa_manhattan.tsv", sep="\t", index=False, float_format="%.4g")

# distance clumping of the strongest signals (1 Mb windows), from the full set of P < 1e-6 variants
top = man[man.p_value < 1e-6].sort_values("p_value")
loci = []
for r in top.itertuples():
    if any(L["chromosome"] == r.chromosome and abs(L["position"] - r.base_pair_location) <= 1_000_000 for L in loci):
        continue
    loci.append(dict(chromosome=r.chromosome, position=r.base_pair_location, rsid=r.rsid, p=r.p_value))
pd.DataFrame(loci).to_csv(RES / "clsa_loci.tsv", sep="\t", index=False)
print(pd.DataFrame(loci).to_string())
