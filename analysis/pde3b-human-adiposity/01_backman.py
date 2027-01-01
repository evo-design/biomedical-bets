"""Step 1: PDE3B gene-burden results in UK Biobank exomes (Backman et al. 2021), all masks, eight traits.

Masks: M1 = predicted loss-of-function (pLoF) variants, M3 = pLoF plus missense variants predicted deleterious by
all five algorithms, each at maximum allele frequencies of singletons, 0.001%, 0.01%, 0.1%, and 1% (the mask suffix is
the frequency limit in percent with the decimal point dropped: .1 = 1%, .01 = 0.1%, .001 = 0.01%, .0001 = 0.001%).
M1.1 and M1.01 hold the same variants for PDE3B, as do M3.1 and M3.01. Traits are rank-inverse-normal transformed, so
effects are in standard deviations.

The pLoF stop p.Arg783Ter (rs150090666; 0.099% in gnomAD non-Finnish European exomes, where the next most common
PDE3B pLoF allele is 0.0028%) is the only PDE3B pLoF allele between 0.01% and 0.1%, so the M1.01 mask (below 0.1%)
minus the M1.001 mask (below 0.01%) approximates its effect; the difference in their aggregate frequencies in UK
Biobank, 0.103%, matches its frequency. With disjoint carrier sets weighted by aggregate allele frequency
(AAF), beta_stop = (AAF_01 beta_01 - AAF_001 beta_001) / (AAF_01 - AAF_001), with standard error
SE_01 sqrt(AAF_01 / (AAF_01 - AAF_001)); heterogeneity is a z test of beta_stop against beta_001.

Outputs (results/): backman_pde3b_masks.tsv, backman_allele_contrast.tsv, backman_adiposity_masks.tsv
"""
import gzip
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402
from common import BACKMAN, DL, write_tsv  # noqa: E402

KEY = "PDE3B(ENSG00000152270).GENE."
rows = []
for trait, (acc, label) in BACKMAN.items():
    fn = DL / f"{acc}_buildGRCh38.tsv.gz"
    with gzip.open(fn, "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        n = 0
        for line in f:
            if KEY in line:
                d = dict(zip(hdr, line.rstrip("\n").split("\t")))
                rows.append(dict(trait=trait, label=label, accession=acc, mask=d["Name"].split(".GENE.")[1],
                                 beta=float(d["beta"]), se=float(d["standard_error"]),
                                 aaf=float(d["effect_allele_frequency"]), p=float(d["p_value"]),
                                 cohort=d["Cohort"], trait_name=d["Trait"]))
                n += 1
    if n == 0:
        raise SystemExit(f"no PDE3B rows in {fn}")
    print(trait, acc, n, "masks", flush=True)
B = pd.DataFrame(rows)
# masks that duplicate another mask exactly (same carriers) are flagged so that counts use distinct masks only
B["duplicate_of"] = ""
for t, g in B.groupby("trait"):
    for hi, lo in (("M1.1", "M1.01"), ("M3.1", "M3.01")):
        a, b = g[g["mask"] == hi], g[g["mask"] == lo]
        if len(a) == 1 and len(b) == 1 and (a[["beta", "se", "aaf"]].values == b[["beta", "se", "aaf"]].values).all():
            B.loc[a.index, "duplicate_of"] = lo
write_tsv(B, "backman_pde3b_masks.tsv")

res = []
for t, g in B.groupby("trait", sort=False):
    g = g.set_index("mask")
    a01, a001 = g.loc["M1.01", "aaf"], g.loc["M1.001", "aaf"]
    b01, b001 = g.loc["M1.01", "beta"], g.loc["M1.001", "beta"]
    s01, s001 = g.loc["M1.01", "se"], g.loc["M1.001", "se"]
    ac = a01 - a001
    bc = (a01 * b01 - a001 * b001) / ac
    sc = s01 * math.sqrt(a01 / ac)
    z = (bc - b001) / math.sqrt(sc ** 2 + s001 ** 2)
    res.append(dict(trait=t, aaf_M1_01=a01, aaf_M1_001=a001, aaf_stop_implied=ac, beta_M1_01=b01, se_M1_01=s01,
                    p_M1_01=g.loc["M1.01", "p"], beta_M1_001=b001, se_M1_001=s001, p_M1_001=g.loc["M1.001", "p"],
                    beta_M1_0001=g.loc["M1.0001", "beta"], p_M1_0001=g.loc["M1.0001", "p"],
                    beta_stop_implied=bc, se_stop_implied=sc, p_stop_implied=2 * stats.norm.sf(abs(bc / sc)),
                    het_z=z, het_p=2 * stats.norm.sf(abs(z))))
C = pd.DataFrame(res)
write_tsv(C, "backman_allele_contrast.tsv")
print(C[["trait", "beta_M1_01", "p_M1_01", "beta_M1_001", "p_M1_001", "beta_stop_implied", "het_p"]].to_string(),
      flush=True)

# adiposity estimates over distinct masks: how many are positive, and is any significantly negative?
A = B[B.trait.isin(["fat_pct", "BMI"]) & (B.duplicate_of == "")].copy()
A["lo95"] = A.beta - 1.959964 * A.se
A["hi95"] = A.beta + 1.959964 * A.se
write_tsv(A[["trait", "mask", "beta", "se", "aaf", "p", "lo95", "hi95"]], "backman_adiposity_masks.tsv")
print("adiposity estimates:", len(A), "positive:", int((A.beta > 0).sum()), "significantly negative:",
      int(((A.hi95 < 0)).sum()), flush=True)
