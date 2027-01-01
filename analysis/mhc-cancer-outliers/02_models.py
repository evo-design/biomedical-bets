#!/usr/bin/env python3
"""Step 02: refit the published MHC class I and cancer mortality models with and without the two excluded rodents.

Models (authors' numbering): mod5, logit(CMR) ~ log(MHC + 1), species with CMR > 0; mod6, logit(ICM) ~ log(MHC + 1),
species with ICM > 0; mod11, mod5 plus log body mass and log adult life expectancy. Each is fitted without the naked
mole-rat and the mara (as published) and with them. Checks: each species added alone; lambda fixed at 0 and 1;
maximum likelihood instead of REML; leave each species out; genome-wide duplication fraction as a covariate and as a
filter (dup_frac > 0.15); the naked mole-rat's class I gene count in its 2025 long-read RefSeq annotation.
"""
import gzip
import json
import re
import urllib.parse

import numpy as np
import pandas as pd
from scipy import stats

from common import MARA, NMR, NMR_GFF, OUTL, RES, fit, load_source, load_tree, logit

tips = load_tree()
d = load_source()
dup = pd.read_csv(RES / "dupfrac.tsv", sep="\t")
d = d.merge(dup[["Species", "assembly", "dup_frac", "contig_n50"]], on="Species", how="left")
d["ldup"] = np.log10(d["dup_frac"])
d["lmass"] = np.log(d["Body mass (kg)"])
d["lale"] = np.log(d["Adult life expectancy"])
missing = [s for s in d.Species[d.MHC.notna()] if s not in tips]
if missing:
    raise SystemExit(f"species not in tree: {missing}")

base = d[d.lmhc.notna() & (d.CMR > 0)].copy()
base["y"] = logit(base.CMR)
excl = base[~base.Species.isin(OUTL)]
bi = d[d.lmhc.notna() & (d.ICM > 0)].copy()
bi["y"] = logit(bi.ICM)
OUT, rows = {}, []


def run(label, sub, xcols, method="REML", lam_fixed=None, term="lmhc"):
    sub = sub.reset_index(drop=True)
    r = fit(sub, "y", xcols, tips, method=method, lam_fixed=lam_fixed)
    i = 1 + xcols.index(term)
    rows.append(dict(model=label, method=method, lam_fixed=lam_fixed, n=r["n"], lam=r["lam"], beta=r["beta"][i],
                     se=r["se"][i], p=r["p"][i]))
    print(f"{label:34s} {method:4s} n={r['n']:3d} lam={r['lam']:.3f} beta={r['beta'][i]:.4f} "
          f"se={r['se'][i]:.4f} p={r['p'][i]:.5f}", flush=True)
    return r


for meth in ("REML", "ML"):
    run("cmr_excl", excl, ["lmhc"], meth)
    run("cmr_incl", base, ["lmhc"], meth)
run("cmr_add_nmr", base[base.Species != MARA], ["lmhc"])
run("cmr_add_mara", base[base.Species != NMR], ["lmhc"])
for lf in (0.0, 1.0):
    run(f"cmr_excl_lam{lf:g}", excl, ["lmhc"], lam_fixed=lf)
    run(f"cmr_incl_lam{lf:g}", base, ["lmhc"], lam_fixed=lf)
run("icm_excl", bi[~bi.Species.isin(OUTL)], ["lmhc"])
run("icm_incl", bi, ["lmhc"])
run("cmr_cov_excl", excl, ["lmass", "lale", "lmhc"])
run("cmr_cov_incl", base, ["lmass", "lale", "lmhc"])
run("cmr_dupcov_excl", excl[excl.ldup.notna()], ["lmhc", "ldup"])
run("cmr_dupcov_incl", base[base.ldup.notna()], ["lmhc", "ldup"])
run("cmr_dupfilter_excl", excl[~(excl.dup_frac > 0.15)], ["lmhc"])
run("cmr_dupfilter_incl", base[~(base.dup_frac > 0.15)], ["lmhc"])
M = pd.DataFrame(rows)
M.to_csv(RES / "models.tsv", sep="\t", index=False, float_format="%.6g")

# fitted lines for the figure (REML, intercept and slope)
lines = []
for lab, sub in (("excl", excl), ("incl", base)):
    r = fit(sub.reset_index(drop=True), "y", ["lmhc"], tips)
    lines.append(dict(fit=lab, intercept=r["beta"][0], slope=r["beta"][1]))
pd.DataFrame(lines).to_csv(RES / "fitted_lines.tsv", sep="\t", index=False, float_format="%.6g")

# leave each species out (REML)
for tag, sub in (("incl", base), ("excl", excl)):
    sub = sub.reset_index(drop=True)
    lo = []
    for sp in sub.Species:
        r = fit(sub[sub.Species != sp].reset_index(drop=True), "y", ["lmhc"], tips)
        lo.append(dict(dropped=sp, beta=r["beta"][1], p=r["p"][1], lam=r["lam"]))
    lo = pd.DataFrame(lo).sort_values(["p", "dropped"]).reset_index(drop=True)
    lo.to_csv(RES / f"loo_{tag}.tsv", sep="\t", index=False, float_format="%.6g")
    print(tag, lo.head(4).to_string(), lo.p.max(), flush=True)

# duplication fraction against MHC count (all species with both)
m = d[d.lmhc.notna() & d.dup_frac.notna()]
rho, prho = stats.spearmanr(m.MHC, m.dup_frac)
OUT.update(spearman_mhc_dup_rho=float(rho), spearman_mhc_dup_p=float(prho), spearman_mhc_dup_n=int(len(m)))
if set(m.Species) != set(dup.Species):
    raise SystemExit(f"assemblies without an MHC count: {sorted(set(dup.Species) - set(m.Species))}")
md = m[["Species", "Taxonomic order", "MHC", "lmhc", "CMR", "assembly", "contig_n50", "dup_frac"]].copy()
md["in_cmr_fit"] = md.Species.isin(base.Species).astype(int)
md.sort_values("Species").to_csv(RES / "mhc_dup.tsv", sep="\t", index=False, float_format="%.6g")
OUT["n_dupfilter_removed_excl"] = int((excl.dup_frac > 0.15).sum())
OUT["n_dupfilter_removed_incl"] = int((base.dup_frac > 0.15).sum())
OUT["dupfilter_removed_incl"] = sorted(base.Species[base.dup_frac > 0.15])

# species facts
for sp, k in ((NMR, "nmr"), (MARA, "mara")):
    r = d[d.Species == sp].iloc[0]
    OUT[f"{k}_mhc"] = int(r.MHC)
    OUT[f"{k}_cmr"] = float(r.CMR)
    OUT[f"{k}_icm"] = float(r.ICM)
    OUT[f"{k}_rdi"] = int(r.RDI)
    OUT[f"{k}_dup_frac"] = float(r.dup_frac)
    OUT[f"{k}_contig_n50"] = float(r.contig_n50)
    OUT[f"{k}_assembly"] = r.assembly
b = base.copy()
OUT["n_species_cmr"] = int(len(b))
OUT["min_mhc"] = int(b.MHC.min())
OUT["min_mhc_species"] = sorted(b.Species[b.MHC == b.MHC.min()])
OUT["n_le3_mhc"] = int((b.MHC <= 3).sum())
OUT["le3_mhc_species"] = sorted(b.Species[b.MHC <= 3])
OUT["max_mhc"] = int(b.MHC.max())
OUT["cmr_rank_nmr"] = int(b.CMR.rank(method="min")[b.Species == NMR].iloc[0])
OUT["cmr_rank_mara"] = int(b.CMR.rank(method="min")[b.Species == MARA].iloc[0])
OUT["median_cmr"] = float(b.CMR.median())
OUT["n_dnds"] = int(d["dN/dS all sites"].notna().sum())
OUT["dnds_has_outliers"] = int(d.loc[d.Species.isin(OUTL), "dN/dS all sites"].notna().sum())
OUT["contig_n50_rank_mara"] = int(b.contig_n50.rank(method="min")[b.Species == MARA].iloc[0])
b[["Species", "Taxonomic order", "RDI", "CMR", "ICM", "MHC", "lmhc", "y", "assembly", "dup_frac", "contig_n50"]].to_csv(
    RES / "species.tsv", sep="\t", index=False, float_format="%.6g")

# naked mole-rat class I genes in the 2025 RefSeq annotation
genes = []
with gzip.open(NMR_GFF, "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "gene":
            continue
        attr = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        desc = urllib.parse.unquote(attr.get("description", ""))
        if re.search(r"class I histocompatibility antigen", desc, re.I) and not re.search(r"class II", desc, re.I):
            genes.append(dict(seqid=f[0], start=int(f[3]), end=int(f[4]), name=attr.get("Name", ""),
                              biotype=attr.get("gene_biotype", ""), description=desc))
g = pd.DataFrame(genes).sort_values(["seqid", "start"])
g.to_csv(RES / "nmr_refseq2025_class_I_genes.tsv", sep="\t", index=False)
print(g.to_string(), flush=True)
OUT["nmr_refseq2025_class_I_coding"] = int((g.biotype == "protein_coding").sum())
OUT["nmr_refseq2025_class_I_scaffolds"] = int(g.loc[g.biotype == "protein_coding", "seqid"].nunique())
(RES / "numbers_02.json").write_text(json.dumps(OUT, indent=1, sort_keys=True) + "\n")
print(json.dumps(OUT, indent=1))
