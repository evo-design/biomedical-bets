"""Gly272Arg (rs6689014-T) and plasma PI 18:0/18:2: the GCKD burden and per-variant rows (Scherer et al. 2025
supplement), the allele in independent datasets, and the CLSA lipid profile at the allele.

Writes results/gckd_burden.tsv, gckd_variants.tsv, gckd_egfr.tsv, bomba_window.tsv, cohort_effects.tsv,
clsa_profile.tsv, surendran_row.tsv, and metsim_target.tsv."""
import json
import re

import numpy as np
import pandas as pd
from scipy.stats import norm

from common import (ALT, CLSA, D, GENERISK, KNIGHT, LEAD, LEAD_POS, METSIM_NAME, REGION, SURENDRAN, TARGET, TYR48,
                    at_allele, contrast, gc_rows, metsim, paqr7_rows, read_region, write_tsv)

# ---------------------------------------------------------------- GCKD (Scherer et al. 2025 supplement)
b = paqr7_rows("ST3").iloc[0]
burden = pd.DataFrame([dict(beta=float(b["Effect size burden test"]), se=float(b["SE burden test"]),
                            p=float(b["P-value burden test"]), n_variants=int(b["N variants used"]),
                            cmac=int(b["cMAC*"]), n=int(b["N"]), mask=b["Filter mask****"],
                            prior_rare_variant_report=b["Association reported in previous rare variant study*****"])])
write_tsv(burden, "gckd_burden.tsv")
print(burden.to_string(index=False))

v = paqr7_rows("ST7b")
var = pd.DataFrame({
    "variant": v["Variant name"], "rsid": v["SNP ID"], "pos": v["Position (b38)"].astype(int),
    "ea": v["Effect allele"], "protein_pos": v["Protein position"].astype(int), "aa": v["Amino Acids"],
    "consequence": v["Consequence"], "beta": v["Effect size"].astype(float), "se": v["SE"].astype(float),
    "p": v["P-value"].astype(float), "mac": v["MAC"].astype(str), "rank": v["Rank in set of drivers*"],
    "delta_p": v["Delta P-value burden test**"].astype(float), "revel": pd.to_numeric(v["REVEL score"], errors="coerce"),
    "cadd": pd.to_numeric(v["CADD PHRED score"], errors="coerce"),
})
if len(var) != burden.n_variants[0]:
    raise RuntimeError(f"ST7b has {len(var)} PAQR7 variants, ST3 says {burden.n_variants[0]}")
write_tsv(var, "gckd_variants.tsv")
print(var.drop(columns=["variant", "consequence"]).to_string(index=False))

e = paqr7_rows("ST5").iloc[0]
egfr = pd.DataFrame([
    dict(stratum="all", n=int(e["Overall** N"]), beta=float(e["Overall** effect size burden test"]),
         se=float(e["Overall** SE burden test"]), p=float(e["Overall** P-value burden test"]),
         n_variants=int(e["Overall** N variants used"])),
    dict(stratum="higher eGFR", n=int(e["higher eGFR: N"]), beta=float(e["higher eGFR: effect size burden test"]),
         se=float(e["higher eGFR: SE burden test"]), p=float(e["higher eGFR: P-value burden test"]),
         n_variants=int(e["higher eGFR: N variants used"])),
    dict(stratum="lower eGFR", n=int(e["lower eGFR: N"]), beta=float(e["lower eGFR: effect size burden test"]),
         se=float(e["lower eGFR: SE burden test"]), p=float(e["lower eGFR: P-value burden test"]),
         n_variants=int(e["lower eGFR: N variants used"])),
])
egfr["comparison_z"] = float(e["Comparison Z statistic****"])
egfr["comparison_p"] = float(e["Comparison P-value****"])
write_tsv(egfr, "gckd_egfr.tsv")
print(egfr.to_string(index=False))

w = paqr7_rows("ST8").iloc[0]
lo, hi = [int(x) for x in str(w["Window region Bomba (b37)****"]).split(":")[1].split("-")]
ens = json.load(open(D / "ensembl" / "rs6689014_grch37.json"))
pos37 = next(m["start"] for m in ens["mappings"] if m["assembly_name"] == "GRCh37" and m["seq_region_name"] == "1")
bomba = pd.DataFrame([dict(window=w["Window name Bomba****"], start37=lo, end37=hi, beta=float(w["Effect size Bomba"]),
                           p=float(w["P-value Bomba"]), n_variants=int(w["N variants used Bomba"]),
                           mask=w["Mask Bomba******"], lead_pos37=pos37, lead_in_window=lo <= pos37 <= hi,
                           ensembl_maf=float(ens["MAF"]))])
write_tsv(bomba, "bomba_window.tsv")
print(bomba.to_string(index=False))

# ---------------------------------------------------------------- the allele in other datasets
rows = []
g = var[var.rsid == LEAD].iloc[0]
if g.ea != ALT:
    raise RuntimeError("GCKD effect allele is not T")
rows.append(dict(dataset="GCKD", role="discovery", beta=g.beta, se=g.se, p=g.p, lo=g.beta - 1.96 * g.se,
                 hi=g.beta + 1.96 * g.se, eaf=float(v.loc[v["SNP ID"] == LEAD, "Effect allele frequency"].iloc[0]),
                 n=int(burden.n[0]), mac=int(g.mac), scale="source"))

s = gc_rows(LEAD)
s = s[(s["STUDY ACCESSION"] == SURENDRAN)]
if len(s) != 1:
    raise RuntimeError(f"expected one {SURENDRAN} row for {LEAD}, got {len(s)}")
write_tsv(s, "surendran_row.tsv")
s = s.iloc[0]
if s["STRONGEST SNP-RISK ALLELE"] != f"{LEAD}-{ALT}":
    raise RuntimeError(f"unexpected risk allele {s['STRONGEST SNP-RISK ALLELE']}")
ci = re.match(r"\[([0-9.]+)-([0-9.]+)\]", s["95% CI (TEXT)"]).groups()
rows.append(dict(dataset="INTERVAL and EPIC-Norfolk", role="replication", beta=float(s["OR or BETA"]), se=float("nan"),
                 p=float(s["P-VALUE"]), lo=float(ci[0]), hi=float(ci[1]), eaf=float(s["RISK ALLELE FREQUENCY"]),
                 n=int(re.match(r"([0-9,]+) ", s["INITIAL SAMPLE SIZE"]).group(1).replace(",", "")),
                 mac=float("nan"), scale="catalog row", trait=s["DISEASE/TRAIT"]))

clsa = []
for acc, lip in CLSA.items():
    reg = read_region(D / "sumstats" / f"{acc}_{REGION}.tsv")
    for rs, al in ((LEAD, ALT), (TYR48, "C")):
        a = at_allele(reg, rs, al)
        clsa.append(dict(acc=acc, lipid=lip, variant=rs, **a))
clsa = pd.DataFrame(clsa)
t = clsa[(clsa.variant == LEAD) & (clsa.lipid == TARGET)].iloc[0]
# the harmonized CLSA file has no sample-size column; take it from the study's GWAS Catalog association rows
cs = gc_rows(t.acc)
cs = cs[cs["STUDY ACCESSION"] == t.acc]
cn = {int(re.match(r"([0-9,]+) ", x).group(1).replace(",", "")) for x in cs["INITIAL SAMPLE SIZE"]}
if len(cn) != 1:
    raise RuntimeError(f"{t.acc}: GWAS Catalog sample sizes {cn}")
rows.append(dict(dataset="CLSA", role="replication", beta=t.beta, se=t.se, p=t.p, lo=t.beta - 1.96 * t.se,
                 hi=t.beta + 1.96 * t.se, eaf=t.eaf, n=cn.pop(), mac=float("nan"), scale="source"))

fin = {}
for acc, lip in GENERISK.items():
    reg = read_region(D / "indep" / f"{acc}.region.tsv")
    fin[lip] = dict(acc=acc, **at_allele(reg, LEAD, ALT))
f = fin[TARGET]
rows.append(dict(dataset="GeneRISK", role="replication", beta=f["beta"], se=f["se"], p=f["p"],
                 lo=f["beta"] - 1.96 * f["se"], hi=f["beta"] + 1.96 * f["se"], eaf=f["eaf"], n=f["n"],
                 mac=round(2 * f["n"] * f["eaf"], 1), scale="source"))

m = metsim()
if (str(m["chrom"]), int(m["pos"]), m["ref"], m["alt"]) != ("1", LEAD_POS, "C", ALT):
    raise RuntimeError("METSIM record is not 1:25863026-C-T")
ph = pd.DataFrame(m["phenos"])
mt = ph[ph.phenostring == METSIM_NAME]
if len(mt) != 1:
    raise RuntimeError(f"METSIM {METSIM_NAME}: {len(mt)} rows")
mt = mt.iloc[0]
write_tsv(pd.DataFrame([dict(n_phenos=len(ph), phenostring=mt.phenostring, beta=float(mt.beta),
                             se=float(mt.sebeta), p=float(mt.pval), n=int(mt.num_samples),
                             af=float(mt.af) if "af" in mt else float("nan"))]), "metsim_target.tsv")
rows.append(dict(dataset="METSIM", role="replication", beta=float(mt.beta), se=float(mt.sebeta), p=float(mt.pval),
                 lo=float(mt.beta) - 1.96 * float(mt.sebeta), hi=float(mt.beta) + 1.96 * float(mt.sebeta),
                 eaf=float(mt.af) if "af" in mt else float("nan"), n=int(mt.num_samples), mac=float("nan"),
                 scale="PheWeb"))

for acc, lip in KNIGHT.items():
    k = at_allele(read_region(D / "sumstats" / f"{acc}_{REGION}.tsv"), LEAD, ALT)
    rows.append(dict(dataset="Knight ADRC", role="replication", beta=k["beta"], se=k["se"], p=k["p"],
                     lo=k["beta"] - 1.96 * k["se"], hi=k["beta"] + 1.96 * k["se"], eaf=k["eaf"], n=k["n"],
                     mac=float("nan"), scale="unstandardized"))
coh = pd.DataFrame(rows)
coh["generisk_pi160_182_beta"] = fin["PI 16:0/18:2"]["beta"]
coh["generisk_pi160_182_p"] = fin["PI 16:0/18:2"]["p"]
write_tsv(coh, "cohort_effects.tsv")
print(coh.drop(columns=["generisk_pi160_182_beta", "generisk_pi160_182_p"]).to_string(index=False))
print("GeneRISK PI 16:0/18:2", fin["PI 16:0/18:2"])

# ---------------------------------------------------------------- CLSA profile and contrasts against the target
prof = []
for rs in (LEAD, TYR48):
    c = clsa[clsa.variant == rs]
    tg = c[c.lipid == TARGET].iloc[0]
    for _, r in c.iterrows():
        d, sd, z, p = contrast(tg.beta, tg.se, r.beta, r.se) if r.lipid != TARGET else (0, 0, 0, 1)
        # the same contrast assuming uncorrelated estimates (SE = root of the summed squares); positively correlated
        # estimates of related species would give a smaller SE still
        zi = d / np.hypot(tg.se, r.se) if r.lipid != TARGET else 0
        prof.append(dict(variant=rs, lipid=r.lipid, acc=r.acc, beta=r.beta, se=r.se, p=r.p, eaf=r.eaf,
                         diff_from_target=d, contrast_z=z, contrast_p=p, contrast_z_indep=zi,
                         contrast_p_indep=2 * norm.sf(abs(zi))))
prof = pd.DataFrame(prof)
write_tsv(prof, "clsa_profile.tsv")
print(prof.to_string(index=False))
