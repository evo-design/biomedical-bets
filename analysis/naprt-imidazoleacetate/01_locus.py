"""Locus analysis at 8q24.3: effects of rs10094377-C across studies, LD in Europeans, eQTL z-profiles, approximate
conditional analyses, the substrate mirror profile, and GTEx eQTLs at the lead.

Inputs (DATA/naprt-imidazoleacetate/dl/): GWAS Catalog harmonized extracts (gwas/*.tsv), the eQTLGen cis-eQTL file,
1000 Genomes 30x genotypes for chr8:143.35-143.85 Mb and the pedigree, the GTEx v8 single-tissue eQTL JSON at
rs10094377, and PUBLIC/raw/gencode_v44_annotation.gtf.gz for the gene track.

1. Lead table: beta, se, z and p at rs10094377, aligned to the C allele, in every extract.
2. LD: signed r between rs10094377-C and every biallelic variant (minor allele frequency >= 1%) in unrelated European
   samples of 1000 Genomes (CEU, TSI, FIN, GBR, IBS; samples whose parents are not in the panel), from phased
   genotypes; proxies are variants with r^2 >= 0.8.
3. eQTL z-profiles: for each gene with eQTLGen rows in the window, the Pearson correlation across shared variants
   (matched by rsid, alleles aligned) between the IAA-R z and the eQTL z; for each neighbor gene, the same on the
   variants it shares with NAPRT.
4. Approximate conditional z: z1|2 = (z1 - r z2) / sqrt(1 - r^2), with r from step 2, between rs10094377-C and PYCR3
   K150N (rs2242090-G), and between rs10094377-C and rs1062391-A (second signal). eQTLGen z values are scaled to the
   larger sample size of the two variants before conditioning, because eQTLGen sample sizes differ by variant.
5. Mirror profile: correlation of imidazoleacetate z with IAA-R z across variants with |z| >= 3 in either trait. The
   level studies are GCKD plasma and urine and brain; the Faquih et al. study (odds that imidazoleacetate is missing)
   is compared separately. The plotted mirror is GCKD plasma imidazoleacetate against CLSA plasma IAA-R.
6. GTEx v8: tissues in which rs10094377 is a significant eQTL for NAPRT (NES of the C allele) and for TIGD5.

Writes results/lead_table.tsv, results/ld_eur.tsv, results/eqtlgen_region.tsv, results/zprofile.tsv,
results/conditional.tsv, results/mirror.tsv, results/region_plot.tsv, results/genes_region.tsv,
results/numbers_locus.json.
"""
import gzip
import json

import numpy as np
import pandas as pd
from scipy import stats

from common import (CHROM, DL, LEAD, PUBLIC, RESULTS, STUDIES, VARIANTS, WINDOW, align_sign, at, cond_z, dump,
                    load_gwas, pearson)

EUR = {"CEU", "TSI", "FIN", "GBR", "IBS"}
MAF_MIN = 0.01
num = {}

# ------------------------------------------------------------------ 1. lead table
G = {stem: load_gwas(stem) for stem in STUDIES}
rows = []
for stem, (acc, met, sample, label) in STUDIES.items():
    pos, ea, oa = VARIANTS[LEAD]
    r = at(G[stem], pos, ea, oa)
    if r is None:
        print(f"WARNING: {LEAD} absent from {stem} ({acc})")
        continue
    n = r["n"]
    rows.append({"stem": stem, "accession": acc, "metabolite": met, "sample": sample, "label": label,
                 "beta_C": r["beta"], "se": r["se"], "z_C": r["z"], "p": r["p"], "eaf_C": r["eaf"],
                 "n": n, "n_variants_window": len(G[stem])})
lead = pd.DataFrame(rows)


def study_n(acc):
    """Initial sample size from the GWAS Catalog study record (first number in 'initial_sample_size')."""
    meta = json.load(open(DL / "gwas_meta" / f"{acc}.json"))
    return float(meta["initial_sample_size"].split(" ")[0].replace(",", ""))


lead["n_study"] = [study_n(a) for a in lead.accession]
lead["n_used"] = lead.n.where(lead.n.notna(), lead.n_study)
# per-allele effect in standard-deviation units of the (transformed) trait: z / sqrt(2 f (1 - f) (n + z^2)); the z^2
# term keeps the variance explained by the variant itself in the trait SD (it matters where z^2 is not small next to n)
lead["std_effect"] = lead.z_C / np.sqrt(2 * lead.eaf_C * (1 - lead.eaf_C) * (lead.n_used + lead.z_C ** 2))
# The Faquih et al. outcome is binary (imidazoleacetate missing or not), so it has no standard-deviation scale.
lead.loc[lead.stem == "faquih_iaa", "std_effect"] = np.nan
lead.to_csv(RESULTS / "lead_table.tsv", sep="\t", index=False, float_format="%.6g")
L = lead.set_index("stem")
for stem in L.index:
    num[f"z_{stem}"] = float(L.loc[stem, "z_C"])
    num[f"p_{stem}"] = float(L.loc[stem, "p"])
num["beta_csf_iaar"] = float(L.loc["csf_iaar", "beta_C"])
num["se_csf_iaar"] = float(L.loc["csf_iaar", "se"])
num["eaf_csf_iaar"] = float(L.loc["csf_iaar", "eaf_C"])
num["n_csf_iaar"] = float(L.loc["csf_iaar", "n"])
for stem in L.index:
    num[f"n_study_{stem}"] = float(L.loc[stem, "n_study"])
    if pd.notna(L.loc[stem, "std_effect"]):
        num[f"std_effect_{stem}"] = float(L.loc[stem, "std_effect"])
pl = [s for s in ("clsa_iaar", "gckdp_iaar", "sing_iaar", "knighteur_iaar", "gckdu_iaar")]
num["std_effect_ratio_csf_over_blood_min"] = float(L.loc["csf_iaar", "std_effect"] / L.loc[pl, "std_effect"].max())
num["std_effect_ratio_csf_over_blood_max"] = float(L.loc["csf_iaar", "std_effect"] / L.loc[pl, "std_effect"].min())
meth = lead[lead.metabolite.str.startswith("1-methyl")]
num["n_methyl_sets"] = int(len(meth))
num["max_abs_z_methyl"] = float(meth.z_C.abs().max())
# per-allele effect in SD units where the study reports standardized effects
for stem in ("csf_iaar", "brain_iaar", "clsa_iaar", "gckdp_iaar", "gckdu_iaar", "knighteur_iaar"):
    num[f"beta_{stem}"] = float(L.loc[stem, "beta_C"])

# lead variant of each IAA-R file inside the window
for stem in ("csf_iaar", "brain_iaar", "clsa_iaar"):
    d = G[stem]
    top = d.loc[d.z.abs().idxmax()]
    num[f"top_rsid_{stem}"] = str(top.rsid)
    num[f"top_absz_{stem}"] = float(abs(top.z))

# ------------------------------------------------------------------ 2. LD in European samples (1000 Genomes 30x)
ped = pd.read_csv(DL / "kg30x" / "20130606_g1k_3202_samples_ped_population.txt", sep=r"\s+", dtype=str)
eur = set(ped.loc[ped.Population.isin(EUR) & (ped.FatherID == "0") & (ped.MotherID == "0"), "SampleID"])
var, dos = [], []
with gzip.open(DL / "kg30x" / "kg_chr8_143.35_143.85.vcf.gz", "rt") as f:
    for line in f:
        if line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            samples = line.rstrip("\n").split("\t")[9:]
            keep = np.array([s in eur for s in samples])
            continue
        p = line.rstrip("\n").split("\t", 9)
        ref, alt = p[3], p[4]
        if "," in alt or alt.startswith("<") or len(ref) != 1 or len(alt) != 1:
            continue
        b = np.frombuffer(p[9].encode(), dtype=np.uint8)
        if len(b) != 4 * len(keep) - 1:
            raise RuntimeError(f"unexpected genotype field at {p[1]}")
        d = ((b[0::4] - 48) + (b[2::4] - 48))[keep].astype(float)
        af = d.mean() / 2
        if min(af, 1 - af) < MAF_MIN:
            continue
        var.append((int(p[1]), ref, alt, af))
        dos.append(d)
var = pd.DataFrame(var, columns=["pos", "ref", "alt", "af_alt_eur"])
dos = np.vstack(dos)
num["n_eur_samples"] = int(keep.sum())
num["n_ld_variants"] = int(len(var))


def kg_index(pos, a1, a2):
    m = var[(var.pos == pos) & (((var.ref == a1) & (var.alt == a2)) | ((var.ref == a2) & (var.alt == a1)))]
    if len(m) != 1:
        raise SystemExit(f"variant {pos} {a1}/{a2} found {len(m)} times in 1000 Genomes")
    i = m.index[0]
    return i, (1 if var.loc[i, "alt"] == a1 else -1)


def corr_rows(i):
    x = dos[i] - dos[i].mean()
    y = dos - dos.mean(axis=1, keepdims=True)
    return (y @ x) / np.sqrt((y ** 2).sum(axis=1) * (x ** 2).sum())


i_lead, s_lead = kg_index(*VARIANTS[LEAD])
r_all = corr_rows(i_lead) * s_lead          # r with the lead C allele, for each variant's ALT allele
var["r_leadC_alt"] = r_all
var["r2_lead"] = r_all ** 2
var.to_csv(RESULTS / "ld_eur.tsv", sep="\t", index=False, float_format="%.6g")


def signed_r(v1, v2):
    i1, s1 = kg_index(*VARIANTS[v1])
    i2, s2 = kg_index(*VARIANTS[v2])
    return float(np.corrcoef(dos[i1], dos[i2])[0, 1] * s1 * s2)


r_k150n = signed_r(LEAD, "rs2242090")
r_sig2 = signed_r(LEAD, "rs1062391")
num["r_lead_k150n"] = r_k150n
num["r2_lead_k150n"] = r_k150n ** 2
num["r_lead_sig2"] = r_sig2
num["r2_lead_sig2"] = r_sig2 ** 2
num["eaf_lead_C_eur_1kg"] = float(var.loc[i_lead, "af_alt_eur"] if s_lead == 1 else 1 - var.loc[i_lead, "af_alt_eur"])
prox = var[var.r2_lead >= 0.8].copy()
num["n_proxies_r2_0.8"] = int(len(prox) - 1)
prox[["pos", "ref", "alt", "r2_lead"]].to_csv(RESULTS / "proxies_r2_0.8.tsv", sep="\t", index=False,
                                              float_format="%.6g")

# ------------------------------------------------------------------ 3. eQTLGen rows in the window (matched by rsid)
win_rsids = set()
for stem in ("csf_iaar", "clsa_iaar", "brain_iaar", "faquih_iaa"):
    win_rsids |= set(G[stem].rsid.dropna())
eq_rows = []
with gzip.open(DL / "eqtlgen" / "2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz",
               "rt") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    ic, isnp = hdr.index("SNPChr"), hdr.index("SNP")
    for line in f:
        p = line.rstrip("\n").split("\t")
        if p[ic] == CHROM and p[isnp] in win_rsids:
            eq_rows.append(p)
eq = pd.DataFrame(eq_rows, columns=hdr)
for c in ("Zscore", "NrSamples", "SNPPos", "GenePos", "Pvalue"):
    eq[c] = pd.to_numeric(eq[c])
eq = eq.sort_values(["GeneSymbol", "SNPPos", "SNP"]).reset_index(drop=True)
eq.to_csv(RESULTS / "eqtlgen_region.tsv", sep="\t", index=False)
genes = sorted(eq.GeneSymbol.unique())
print("eQTLGen genes in window:", genes)


def eq_z(gene, ref, nscale=False):
    """dict rsid -> eQTL z aligned to the effect allele of ref (a GWAS frame indexed by rsid)."""
    e = eq[eq.GeneSymbol == gene]
    nmax = e.NrSamples.max()
    out = {}
    for row in e.itertuples():
        if row.SNP not in ref.index:
            continue
        g = ref.loc[row.SNP]
        s = align_sign(g.ea, g.oa, row.AssessedAllele.upper(), row.OtherAllele.upper())
        if s == 0:
            continue
        z = row.Zscore * (np.sqrt(nmax / row.NrSamples) if nscale else 1.0)
        out[row.SNP] = s * z
    return out


def gwas_by_rsid(stem):
    d = G[stem].dropna(subset=["rsid"])
    d = d[d.rsid.str.startswith("rs")]
    return d.drop_duplicates("rsid", keep=False).set_index("rsid")


zp = []
for stem in ("csf_iaar", "clsa_iaar", "brain_iaar"):
    ref = gwas_by_rsid(stem)
    prof = {g: eq_z(g, ref) for g in genes}
    for g in genes:
        snps = sorted(prof[g])
        if len(snps) < 5:
            continue
        r_g = pearson([ref.loc[s, "z"] for s in snps], [prof[g][s] for s in snps])
        common = sorted(set(prof[g]) & set(prof["NAPRT1"]))
        if g != "NAPRT1" and len(common) >= 5:
            rn = pearson([ref.loc[s, "z"] for s in common], [prof["NAPRT1"][s] for s in common])
            rc = pearson([ref.loc[s, "z"] for s in common], [prof[g][s] for s in common])
        else:
            rn = rc = np.nan
        zp.append({"trait": stem, "gene": g, "n_snps": len(snps), "r": r_g, "n_common_with_NAPRT": len(common),
                   "r_NAPRT_common": rn, "r_gene_common": rc, "margin_NAPRT_minus_gene": rn - rc})
zp = pd.DataFrame(zp)
zp.to_csv(RESULTS / "zprofile.tsv", sep="\t", index=False, float_format="%.6g")
Z = zp.set_index(["trait", "gene"])
for stem in ("csf_iaar", "clsa_iaar", "brain_iaar"):
    num[f"zprof_r_NAPRT_{stem}"] = float(Z.loc[(stem, "NAPRT1"), "r"])
    num[f"zprof_n_NAPRT_{stem}"] = int(Z.loc[(stem, "NAPRT1"), "n_snps"])
    sub = zp[(zp.trait == stem) & (zp.n_snps >= 10)]
    best = sub.loc[sub.r.idxmax()]
    num[f"zprof_best_gene_{stem}"] = str(best.gene)
    for g in ("TIGD5", "PYCRL"):
        if (stem, g) in Z.index:
            num[f"zprof_margin_{g}_{stem}"] = float(Z.loc[(stem, g), "margin_NAPRT_minus_gene"])
            num[f"zprof_ncommon_{g}_{stem}"] = int(Z.loc[(stem, g), "n_common_with_NAPRT"])
            num[f"zprof_r_{g}_{stem}"] = float(Z.loc[(stem, g), "r"])
num["n_eqtlgen_genes_window"] = int(len(genes))
num["n_eqtlgen_genes_ge10snps_csf"] = int(((zp.trait == "csf_iaar") & (zp.n_snps >= 10)).sum())

# eQTLGen at the lead
csf_ref = gwas_by_rsid("csf_iaar")
for g, key in (("NAPRT1", "NAPRT"), ("TIGD5", "TIGD5"), ("PYCRL", "PYCR3")):
    zz = eq_z(g, csf_ref)
    if LEAD in zz:
        num[f"eqtlgen_z_{key}_lead_C"] = float(zz[LEAD])
lead_eq = eq[(eq.SNP == LEAD) & (eq.GeneSymbol == "NAPRT1")]
num["eqtlgen_n_NAPRT_lead"] = int(lead_eq.NrSamples.iloc[0])

# ------------------------------------------------------------------ 4. conditional analyses
cond_rows = []


def z_at(stem, v):
    pos, ea, oa = VARIANTS[v]
    r = at(G[stem], pos, ea, oa)
    return None if r is None else r["z"]


for stem in ("csf_iaar", "brain_iaar", "clsa_iaar", "clsa_p5c", "csf_p5c"):
    z1, z2 = z_at(stem, LEAD), z_at(stem, "rs2242090")
    cond_rows.append({"analysis": "lead_vs_K150N", "trait": stem, "z_lead_C": z1, "z_other": z2, "r": r_k150n,
                      "z_lead_given_other": cond_z(z1, z2, r_k150n), "z_other_given_lead": cond_z(z2, z1, r_k150n)})
for stem in ("csf_iaar", "brain_iaar", "clsa_iaar", "ukb_naprt_protein"):
    z1, z2 = z_at(stem, LEAD), z_at(stem, "rs1062391")
    if z1 is None or z2 is None:
        print(f"WARNING: second-signal variants missing in {stem}")
        continue
    cond_rows.append({"analysis": "lead_vs_sig2", "trait": stem, "z_lead_C": z1, "z_other": z2, "r": r_sig2,
                      "z_lead_given_other": cond_z(z1, z2, r_sig2), "z_other_given_lead": cond_z(z2, z1, r_sig2)})
for g, key in (("NAPRT1", "eqtl_NAPRT"), ("TIGD5", "eqtl_TIGD5"), ("PYCRL", "eqtl_PYCR3")):
    e = eq[(eq.GeneSymbol == g) & eq.SNP.isin([LEAD, "rs1062391"])].set_index("SNP")
    if len(e) < 2:
        cond_rows.append({"analysis": "lead_vs_sig2", "trait": key, "z_lead_C": np.nan, "z_other": np.nan,
                          "r": r_sig2, "z_lead_given_other": np.nan, "z_other_given_lead": np.nan})
        continue
    nmax = e.NrSamples.max()
    zs = {}
    for v in (LEAD, "rs1062391"):
        pos, ea, oa = VARIANTS[v]
        s = align_sign(ea, oa, e.loc[v, "AssessedAllele"].upper(), e.loc[v, "OtherAllele"].upper())
        zs[v] = s * e.loc[v, "Zscore"] * np.sqrt(nmax / e.loc[v, "NrSamples"])
    z1, z2 = zs[LEAD], zs["rs1062391"]
    cond_rows.append({"analysis": "lead_vs_sig2", "trait": key, "z_lead_C": z1, "z_other": z2, "r": r_sig2,
                      "z_lead_given_other": cond_z(z1, z2, r_sig2), "z_other_given_lead": cond_z(z2, z1, r_sig2)})
cond = pd.DataFrame(cond_rows)
cond.to_csv(RESULTS / "conditional.tsv", sep="\t", index=False, float_format="%.6g")
for r in cond.itertuples():
    num[f"cond_{r.analysis}_{r.trait}_lead_given_other"] = float(r.z_lead_given_other)
    num[f"cond_{r.analysis}_{r.trait}_other_given_lead"] = float(r.z_other_given_lead)
    num[f"cond_{r.analysis}_{r.trait}_z_other"] = float(r.z_other)
    num[f"cond_{r.analysis}_{r.trait}_z_lead"] = float(r.z_lead_C)

# ------------------------------------------------------------------ 5. substrate mirror profile


def paired(a, b):
    m = G[a].merge(G[b], on="pos", suffixes=("_a", "_b"))
    s = [align_sign(r.ea_a, r.oa_a, r.ea_b, r.oa_b) for r in m.itertuples()]
    m["sgn"] = s
    m = m[m.sgn != 0].copy()
    m["zb"] = m.z_b * m.sgn
    return m


mir = []
for a, b in (("faquih_iaa", "clsa_iaar"), ("faquih_iaa", "csf_iaar"), ("gckdp_iaa", "clsa_iaar"),
             ("gckdp_iaa", "csf_iaar"), ("brain_iaa", "brain_iaar"), ("gckdu_iaa", "gckdu_iaar")):
    m = paired(a, b)
    sel = m[(m.z_a.abs() >= 3) | (m.zb.abs() >= 3)]
    mir.append({"substrate": a, "product": b, "n_all": len(m), "r_all": pearson(m.z_a, m.zb), "n_sel": len(sel),
                "r_sel": pearson(sel.z_a, sel.zb) if len(sel) >= 5 else np.nan})
    if (a, b) == ("gckdp_iaa", "clsa_iaar"):
        m[["pos", "rsid_a", "z_a", "zb"]].rename(columns={"z_a": "z_iaa_gckdp", "zb": "z_iaar_clsa",
                                                         "rsid_a": "rsid"}).to_csv(
            RESULTS / "mirror_points.tsv", sep="\t", index=False, float_format="%.6g")
mir = pd.DataFrame(mir)
mir.to_csv(RESULTS / "mirror.tsv", sep="\t", index=False, float_format="%.6g")
for r in mir.itertuples():
    num[f"mirror_r_{r.substrate}_{r.product}"] = float(r.r_sel)
    num[f"mirror_n_{r.substrate}_{r.product}"] = int(r.n_sel)

# ------------------------------------------------------------------ region plot table (CSF IAA-R, NAPRT eQTL, LD)
csf = G["csf_iaar"].copy()
ld_map = {(r.pos, r.ref, r.alt): r.r2_lead for r in var.itertuples()}
csf["r2_lead"] = [ld_map.get((r.pos, r.oa, r.ea), ld_map.get((r.pos, r.ea, r.oa), np.nan)) for r in csf.itertuples()]
naprt_z = eq_z("NAPRT1", csf_ref)
csf["z_eqtl_NAPRT"] = [naprt_z.get(r, np.nan) for r in csf.rsid]
csf["mlog10p"] = -np.log10(csf.p.clip(lower=1e-300))
csf[["pos", "rsid", "ea", "oa", "z", "mlog10p", "r2_lead", "z_eqtl_NAPRT"]].sort_values("pos").to_csv(
    RESULTS / "region_plot.tsv", sep="\t", index=False, float_format="%.6g")
# z-profile scatter points (CSF IAA-R vs NAPRT and TIGD5 eQTL, aligned to the CSF effect allele)
tz = eq_z("TIGD5", csf_ref)
pts = pd.DataFrame({"rsid": sorted(set(naprt_z) | set(tz))})
pts["z_iaar_csf"] = [csf_ref.loc[s, "z"] for s in pts.rsid]
pts["z_eqtl_NAPRT"] = [naprt_z.get(s, np.nan) for s in pts.rsid]
pts["z_eqtl_TIGD5"] = [tz.get(s, np.nan) for s in pts.rsid]
pts.to_csv(RESULTS / "zprofile_points.tsv", sep="\t", index=False, float_format="%.6g")

# genes in the window (GENCODE v44 protein-coding genes)
grow = []
with gzip.open(PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz", "rt") as f:
    for line in f:
        if not line.startswith("chr8\t"):
            continue
        p = line.split("\t", 9)
        if p[2] != "gene":
            continue
        s, e = int(p[3]), int(p[4])
        if e < WINDOW[0] or s > WINDOW[1]:
            continue
        info = p[8]
        gt = info.split('gene_type "')[1].split('"')[0]
        if gt != "protein_coding":
            continue
        name = info.split('gene_name "')[1].split('"')[0]
        grow.append((name, s, e, p[6]))
pd.DataFrame(grow, columns=["gene", "start", "end", "strand"]).sort_values("start").to_csv(
    RESULTS / "genes_region.tsv", sep="\t", index=False)

# ------------------------------------------------------------------ 6. GTEx v8 at rs10094377
gt = json.load(open(DL / "gtex" / "singleTissueEqtl_rs10094377_gtex_v8.json"))
gd = pd.DataFrame(gt["data"])
gd.to_csv(RESULTS / "gtex_rs10094377.tsv", sep="\t", index=False)
na = gd[gd.geneSymbol == "NAPRT"]
num["gtex_n_tissues_NAPRT"] = int(na.tissueSiteDetailId.nunique())
num["gtex_n_tissues_NAPRT_pos"] = int((na.nes > 0).sum())
br = na[na.tissueSiteDetailId.str.startswith("Brain")]
num["gtex_n_brain_NAPRT"] = int(len(br))
num["gtex_brain_nes_min"] = float(br.nes.min()) if len(br) else np.nan
num["gtex_brain_nes_max"] = float(br.nes.max()) if len(br) else np.nan
num["gtex_n_pairs_total"] = int(len(gd))
num["gtex_n_tissues_TIGD5"] = int((gd.geneSymbol == "TIGD5").sum())
print(gd.groupby("geneSymbol").size().to_string())

dump(num, "numbers_locus.json")
print(json.dumps(num, indent=1, sort_keys=True, default=float))
