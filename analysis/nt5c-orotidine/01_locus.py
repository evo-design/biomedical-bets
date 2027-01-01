"""Step 01: NT5C P68L (rs11541956-A) in every summary-statistics file, linkage with nearby variants, blood eQTLs at
P68L, the allelic series, and the NT5C3A comparison locus.

1. Lead table: beta, z, P and allele frequency of rs11541956-A for orotidine, orotate, dihydroorotate, 2'-deoxyuridine
   (the nucleoside NT5C makes from its preferred substrate dUMP), the ribonucleosides uridine and 5-methyluridine, and
   NT5C protein (Olink and SomaScan). The
   variance explained in each orotidine study is z^2 / (z^2 + n).
2. Linkage disequilibrium (r, r^2) between P68L and named variants in 1000 Genomes 30x Europeans (unrelated
   CEU, TSI, FIN, GBR and IBS).
3. Regional profiles of CLSA orotidine, CLSA orotate and Olink NT5C protein across the window (figure input).
4. eQTLGen blood cis-eQTLs at P68L and at the strongest NT5C eQTL variant, with orotidine z at the latter.
5. Allelic series: the secondary orotidine variant rs9894744 and its partner rs8068727 (NT5C protein).
6. NT5C3A rs4316067: orotate and orotidine z in every orotate and orotidine file.

Writes results/lead_table.tsv, results/ld_named.tsv, results/region_profiles.tsv, results/eqtlgen_rows.tsv,
results/nt5c3a.tsv, results/genes_region.tsv, results/proxies_r2_0.8.tsv and results/numbers_locus.json.
"""
import gzip
import json

import numpy as np
import pandas as pd
from scipy import stats

from common import (CHROM, DL, LEAD, OROT, PUBLIC, RESULTS, STUDIES, VARIANTS, WINDOW, align_sign, at, cond_z, dump,
                    load_gwas)

EUR = {"CEU", "TSI", "FIN", "GBR", "IBS"}
MAF_MIN = 0.005
num = {}


def study_n(acc):
    """Initial sample size from the GWAS Catalog study record (first number in 'initial_sample_size')."""
    meta = json.load(open(DL / "gwas_meta" / f"{acc}.json"))
    return float(meta["initial_sample_size"].split(" ")[0].replace(",", ""))


def log10p(z):
    """log10 of the two-sided P value for z, exact in the far tail."""
    return float((np.log(2) + stats.norm.logsf(abs(z))) / np.log(10))


# ------------------------------------------------------------------ 1. lead table
G = {stem: load_gwas(stem) for stem in STUDIES}
_, pos, ea, oa = VARIANTS[LEAD]
rows = []
for stem, (acc, mol, sample, label) in STUDIES.items():
    r = at(G[stem], pos, ea, oa)
    if r is None:
        print(f"WARNING: {LEAD} absent from {stem} ({acc}); {len(G[stem])} rows in the window")
        rows.append({"stem": stem, "accession": acc, "molecule": mol, "sample": sample, "label": label,
                     "n_study": study_n(acc), "present": False})
        continue
    rows.append({"stem": stem, "accession": acc, "molecule": mol, "sample": sample, "label": label,
                 "beta_A": r["beta"], "se": r["se"], "z_A": r["z"], "p": r["p"], "log10p": log10p(r["z"]),
                 "eaf_A": r["eaf"], "n": r["n"], "n_study": study_n(acc), "present": True})
lead = pd.DataFrame(rows)
lead["n_used"] = lead.n.where(lead.n.notna(), lead.n_study)
lead["r2_explained"] = lead.z_A ** 2 / (lead.z_A ** 2 + lead.n_used)
lead.to_csv(RESULTS / "lead_table.tsv", sep="\t", index=False, float_format="%.6g")
L = lead.set_index("stem")
for stem in L.index:
    num[f"n_study_{stem}"] = float(L.loc[stem, "n_study"])
    num[f"present_{stem}"] = bool(L.loc[stem, "present"])
    if not L.loc[stem, "present"]:
        continue
    num[f"z_{stem}"] = float(L.loc[stem, "z_A"])
    num[f"beta_{stem}"] = float(L.loc[stem, "beta_A"])
    num[f"se_{stem}"] = float(L.loc[stem, "se"])
    num[f"log10p_{stem}"] = float(L.loc[stem, "log10p"])
    num[f"eaf_{stem}"] = float(L.loc[stem, "eaf_A"])
    num[f"r2_explained_{stem}"] = float(L.loc[stem, "r2_explained"])
otd = L[L.molecule == "orotidine"]
ota = L[(L.molecule == "orotate") & L.present]
dho = L[(L.molecule == "dihydroorotate") & L.present]
nuc = L[L.molecule.isin(["uridine", "2'-deoxyuridine", "5-methyluridine"]) & L.present]
num["n_orotidine_sets"] = int(len(otd))
num["n_orotidine_sets_neg_p_lt_1e-8"] = int(((otd.z_A < 0) & (otd.log10p < -8)).sum())
num["orotidine_min_abs_z"] = float(otd.z_A.abs().min())
num["n_orotate_sets"] = int(len(ota))
num["orotate_max_abs_z"] = float(ota.z_A.abs().max())
num["n_dho_sets"] = int(len(dho))
num["dho_max_abs_z"] = float(dho.z_A.abs().max())
num["n_flat_sets"] = int(len(ota) + len(dho))
num["flat_max_abs_z"] = float(pd.concat([ota.z_A, dho.z_A]).abs().max())
plasma_nuc = nuc[nuc["sample"] == "Plasma"]
num["n_nucleoside_plasma_sets"] = int(len(plasma_nuc))
num["nucleoside_plasma_max_abs_z"] = float(plasma_nuc.z_A.abs().max())
num["eaf_P68L_clsa"] = float(L.loc["clsa_otd", "eaf_A"])

# ------------------------------------------------------------------ 2. LD in 1000 Genomes 30x Europeans
ped = pd.read_csv(DL / "kg30x" / "20130606_g1k_3202_samples_ped_population.txt", sep=r"\s+", dtype=str)
eur = set(ped.loc[ped.Population.isin(EUR) & (ped.FatherID == "0") & (ped.MotherID == "0"), "SampleID"])
var, dos = [], []
with gzip.open(DL / "kg30x" / "kg_chr17_74.85_75.55.vcf.gz", "rt") as f:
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


def kg_index(p, a1, a2):
    m = var[(var.pos == p) & (((var.ref == a1) & (var.alt == a2)) | ((var.ref == a2) & (var.alt == a1)))]
    if len(m) != 1:
        raise SystemExit(f"variant {p} {a1}/{a2} found {len(m)} times in 1000 Genomes")
    i = m.index[0]
    return i, (1 if var.loc[i, "alt"] == a1 else -1)


i_lead, s_lead = kg_index(pos, ea, oa)
num["eaf_P68L_1kg_eur"] = float(var.loc[i_lead, "af_alt_eur"] if s_lead == 1 else 1 - var.loc[i_lead, "af_alt_eur"])
x = dos[i_lead] - dos[i_lead].mean()
y = dos - dos.mean(axis=1, keepdims=True)
var["r_P68L_A_alt"] = s_lead * (y @ x) / np.sqrt((y ** 2).sum(axis=1) * (x ** 2).sum())
var["r2_P68L"] = var.r_P68L_A_alt ** 2


def rsid_row(stem, rsid):
    d = G[stem]
    m = d[d.rsid == rsid]
    if len(m) != 1:
        raise SystemExit(f"{rsid} found {len(m)} times in {stem}")
    return m.iloc[0]


# named variants: positions and alleles from the CLSA orotidine file (rsids of the harmonized file)
named = ["rs78625720", "rs78952063", "rs3736075", "rs9894744", "rs8068727"]
ld_rows = []
for rs in named:
    g = rsid_row("clsa_otd", rs) if rs in set(G["clsa_otd"].rsid) else rsid_row("olink_nt5c", rs)
    i, s = kg_index(int(g.pos), g.ea, g.oa)
    r = float(var.loc[i, "r_P68L_A_alt"] * s)         # r between P68L-A and this variant's effect allele
    ld_rows.append({"rsid": rs, "pos": int(g.pos), "ea": g.ea, "oa": g.oa, "r_with_P68L_A": r, "r2": r * r})
ld = pd.DataFrame(ld_rows)
i8, s8 = kg_index(*[int(rsid_row("clsa_otd", "rs9894744").pos)] + list(rsid_row("clsa_otd", "rs9894744")[["ea", "oa"]]))
g7 = rsid_row("olink_nt5c", "rs8068727")
i7, s7 = kg_index(int(g7.pos), g7.ea, g7.oa)
num["r2_rs9894744_rs8068727"] = float(np.corrcoef(dos[i8], dos[i7])[0, 1] ** 2)
ld.to_csv(RESULTS / "ld_named.tsv", sep="\t", index=False, float_format="%.6g")
for r in ld.itertuples():
    num[f"r2_P68L_{r.rsid}"] = float(r.r2)
num["n_variants_r2_ge_0.8_with_P68L"] = int((var.r2_P68L >= 0.8).sum() - 1)
var[var.r2_P68L >= 0.8][["pos", "ref", "alt", "r2_P68L"]].to_csv(RESULTS / "proxies_r2_0.8.tsv", sep="\t",
                                                               index=False, float_format="%.6g")

# ------------------------------------------------------------------ 3. regional profiles (figure input)
prof = []
for stem in ("clsa_otd", "olink_nt5c", "clsa_ota", "knighteur_otd"):
    d = G[stem][["pos", "ea", "oa", "z", "p", "rsid"]].copy()
    d["stem"] = stem
    d["mlog10p"] = [-log10p(z) for z in d.z]
    prof.append(d)
prof = pd.concat(prof)
ldmap = {(r.pos, r.ref, r.alt): r.r2_P68L for r in var.itertuples()}
prof["r2_P68L"] = [ldmap.get((r.pos, r.oa, r.ea), ldmap.get((r.pos, r.ea, r.oa), np.nan)) for r in prof.itertuples()]
prof.sort_values(["stem", "pos", "ea"]).to_csv(RESULTS / "region_profiles.tsv", sep="\t", index=False,
                                               float_format="%.6g")
for stem in ("clsa_otd", "olink_nt5c", "clsa_ota"):
    d = prof[prof.stem == stem]
    top = d.loc[d.mlog10p.idxmax()]
    num[f"top_rsid_{stem}"] = str(top.rsid)
    num[f"top_mlog10p_{stem}"] = float(top.mlog10p)
num["olink_z_rs78625720"] = float(at(G["olink_nt5c"], *VARIANTS["rs78625720"][1:])["z"])
num["olink_z_rs78952063"] = float(at(G["olink_nt5c"], *VARIANTS["rs78952063"][1:])["z"])
num["clsa_otd_z_rs78952063"] = float(at(G["clsa_otd"], *VARIANTS["rs78952063"][1:])["z"])
num["r2_P68L_rs78952063_check"] = float(ld.set_index("rsid").loc["rs78952063", "r2"])

# ------------------------------------------------------------------ 4. eQTLGen at P68L and at the main NT5C eQTL
want = {"rs11541956", "rs3736075", "rs9894744", "rs8068727"}
eq_rows = []
with gzip.open(DL / "eqtlgen" / "2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz",
               "rt") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    ic, isnp = hdr.index("SNPChr"), hdr.index("SNP")
    for line in f:
        p = line.rstrip("\n").split("\t")
        if p[ic] == CHROM and p[isnp] in want:
            eq_rows.append(p)
eq = pd.DataFrame(eq_rows, columns=hdr)
for c in ("Zscore", "NrSamples", "Pvalue"):
    eq[c] = pd.to_numeric(eq[c])
ref_alleles = {"rs11541956": (ea, oa)}
for rs in ("rs3736075", "rs9894744", "rs8068727"):
    stem = "clsa_otd" if rs in set(G["clsa_otd"].rsid) else "olink_nt5c"
    g = rsid_row(stem, rs)
    ref_alleles[rs] = (g.ea, g.oa)
eq["z_aligned"] = [align_sign(*ref_alleles[r.SNP], r.AssessedAllele.upper(), r.OtherAllele.upper()) * r.Zscore
                   for r in eq.itertuples()]
eq["aligned_allele"] = [ref_alleles[r.SNP][0] for r in eq.itertuples()]
eq = eq.sort_values(["SNP", "GeneSymbol"]).reset_index(drop=True)
eq[["SNP", "aligned_allele", "GeneSymbol", "Zscore", "z_aligned", "NrSamples", "Pvalue"]].to_csv(
    RESULTS / "eqtlgen_rows.tsv", sep="\t", index=False, float_format="%.6g")
E = eq.set_index(["SNP", "GeneSymbol"])
for (snp, gene), r in E.iterrows():
    num[f"eqtl_{snp}_{gene}"] = float(r.z_aligned)
e68 = eq[eq.SNP == LEAD]
num["eqtl_P68L_n_genes"] = int(len(e68))
num["eqtl_P68L_max_abs_gene"] = str(e68.loc[e68.z_aligned.abs().idxmax(), "GeneSymbol"])
g36 = rsid_row("clsa_otd", "rs3736075")
num["clsa_otd_z_rs3736075_eqtlallele"] = float(g36.z)
num["olink_z_rs3736075"] = float(at(G["olink_nt5c"], int(g36.pos), g36.ea, g36.oa)["z"])
num["r2_P68L_rs3736075"] = float(ld.set_index("rsid").loc["rs3736075", "r2"])

# approximate conditional z given P68L, for the main NT5C eQTL variant and the second NT5C protein signal
LDr = ld.set_index("rsid").r_with_P68L_A
for rs in ("rs3736075", "rs78952063"):
    g = ld.set_index("rsid").loc[rs]
    for stem in ("clsa_otd", "olink_nt5c"):
        z1 = at(G[stem], int(g.pos), g.ea, g.oa)["z"]
        z2 = num[f"z_{stem}"]
        num[f"cond_{rs}_{g.ea}_{stem}_given_P68L"] = float(cond_z(z1, z2, LDr[rs]))
        num[f"marg_{rs}_{g.ea}_{stem}"] = float(z1)
num["rs3736075_effect_allele"] = str(ld.set_index("rsid").loc["rs3736075", "ea"])

# ------------------------------------------------------------------ 5. allelic series
a = rsid_row("clsa_otd", "rs9894744")
b = at(G["olink_nt5c"], int(a.pos), a.ea, a.oa)
num["series_rs9894744_allele"] = str(a.ea)
num["series_clsa_otd_z_rs9894744"] = float(a.z)
num["series_olink_z_rs9894744"] = float(b["z"])
c = rsid_row("olink_nt5c", "rs8068727")
num["series_olink_z_rs8068727"] = float(c.z)
num["series_rs8068727_allele"] = str(c.ea)
# sign of LD between the two effect alleles
num["series_r_rs9894744_rs8068727_effect_alleles"] = float(
    np.corrcoef(dos[i8], dos[i7])[0, 1] * s8 * s7)

# ------------------------------------------------------------------ 6. NT5C3A rs4316067
n3 = []
for stem in OROT:
    d = load_gwas(stem, sub="gwas_nt5c3a")
    m = d[d.rsid == "rs4316067"]
    if len(m) != 1:
        print(f"WARNING: rs4316067 found {len(m)} times in {stem}")
        continue
    r = m.iloc[0]
    n3.append({"stem": stem, "molecule": STUDIES[stem][1], "ea": r.ea, "oa": r.oa, "z": r.z, "p": r.p})
n3 = pd.DataFrame(n3)
# align to the allele that lowers orotate in CLSA
ref_ea = n3.set_index("stem").loc["clsa_ota"]
sgn = -1 if ref_ea.z > 0 else 1
lower_allele = ref_ea.ea if sgn == 1 else ref_ea.oa
n3["z_aligned"] = [r.z * (1 if r.ea == lower_allele else -1) for r in n3.itertuples()]
n3["aligned_allele"] = lower_allele
n3.to_csv(RESULTS / "nt5c3a.tsv", sep="\t", index=False, float_format="%.6g")
num["nt5c3a_allele"] = str(lower_allele)
for r in n3.itertuples():
    num[f"nt5c3a_z_{r.stem}"] = float(r.z_aligned)
o3 = n3[n3.molecule == "orotate"]
t3 = n3[n3.molecule == "orotidine"]
num["nt5c3a_n_orotate"] = int(len(o3))
num["nt5c3a_orotate_n_neg_p_lt_1e-8"] = int(((o3.z_aligned < 0) & (o3.p < 1e-8)).sum())
num["nt5c3a_n_orotidine"] = int(len(t3))
num["nt5c3a_orotidine_max_abs_z"] = float(t3.z_aligned.abs().max())

# ------------------------------------------------------------------ genes in the window (GENCODE v44 protein-coding)
gl = []
with gzip.open(PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz", "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.split("\t", 9)
        if p[0] != "chr" + CHROM or p[2] != "gene" or 'gene_type "protein_coding"' not in p[8]:
            continue
        s, e = int(p[3]), int(p[4])
        if e < WINDOW[0] or s > WINDOW[1]:
            continue
        gl.append({"gene": p[8].split('gene_name "')[1].split('"')[0], "start": s, "end": e, "strand": p[6]})
pd.DataFrame(gl).sort_values("start").to_csv(RESULTS / "genes_region.tsv", sep="\t", index=False)

dump(num, "numbers_locus.json")
print(lead[["stem", "molecule", "z_A", "log10p", "eaf_A", "n_used", "r2_explained"]].to_string())
print(ld.to_string())
print(e68[["GeneSymbol", "z_aligned"]].to_string())
print(n3.to_string())
