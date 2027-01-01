#!/usr/bin/env python3
"""Direction agreement between mouse null-allele phenotypes (MGI) and human pLoF burden effects (UK Biobank).

For each mouse gene with a homozygous or hemizygous null genotype annotated to a metabolic phenotype, the mouse
direction is protective (-1: resistant to diet-induced obesity or weight gain, improved glucose tolerance or insulin
sensitivity, resistant to steatosis) or harmful (+1: the opposite terms), and genes with both kinds of annotation are
dropped. The human 1:1 ortholog's gene-burden effect is taken from Backman et al. 2021 (pLoF variants with
alternate-allele frequency up to 1%, mask M1.1; M1.01, up to 0.1%, is a stricter-frequency check) for the most
significant trait of the domain (adiposity: BMI, body fat %, weight; glycemia: glucose, HbA1c; liver: ALT). A pair agrees when the sign
of the human effect equals the mouse direction. The comparator is every mouse gene x trait pair for 16 lipid and
blood-count traits annotated with "increased/decreased <trait>". Agreement is counted among pairs with human P < 0.05
(and P < 0.001).

Writes (results/): challenge_pairs.tsv, measured_pairs.tsv, lipid_blood_pairs.tsv, robustness.tsv,
mask_contrast.tsv, nulls.tsv, controls.tsv, mouse_terms.tsv, counts.tsv.
"""
import collections
import re

import numpy as np
import pandas as pd
from scipy.stats import binomtest, fisher_exact

from common import BACKMAN, DL, DOM, DOM_MEASURED, DOM_STRICT, LB, LIPIDS, MASKS, PRIMARY, RES, SEED, STRICT_AF

RES.mkdir(exist_ok=True)
counts = []


def note(k, v):
    counts.append(dict(item=k, value=v))
    print(k, v)


# ---------- Mammalian Phenotype ontology ----------
terms, cur = {}, None
with open(DL / "mgi" / "MPheno_OBO.ontology") as f:
    for line in f:
        line = line.rstrip("\n")
        if line == "[Term]":
            cur = {"is_a": [], "obsolete": False}
            continue
        if line.startswith("[") and line != "[Term]":
            cur = None
            continue
        if cur is None:
            continue
        if line.startswith("id: "):
            cur["id"] = line[4:]
            terms[cur["id"]] = cur
        elif line.startswith("name: "):
            cur["name"] = line[6:]
        elif line.startswith("is_a: "):
            cur["is_a"].append(line[6:].split(" ")[0])
        elif line.startswith("is_obsolete: true"):
            cur["obsolete"] = True
name2id = {v["name"]: k for k, v in terms.items() if "name" in v and not v["obsolete"]}
children = collections.defaultdict(set)
for k, v in terms.items():
    for p in v["is_a"]:
        children[p].add(k)


def desc(t):
    s, st = {t}, [t]
    while st:
        x = st.pop()
        for c in children[x]:
            if c not in s:
                s.add(c)
                st.append(c)
    return s


note("mp_terms", len(terms))

# ---------- null alleles and genotypes ----------
# The report's header lines start with "#", but some allele symbols also contain "#" (for example Ahdc1<em#Oro>), so
# only leading header lines are skipped; pandas' comment="#" would truncate those rows and drop their attributes.
with open(DL / "mgi" / "MGI_PhenotypicAllele.rpt") as f:
    n_head = 0
    for line in f:
        if not line.startswith("#"):
            break
        n_head += 1
al = pd.read_csv(DL / "mgi" / "MGI_PhenotypicAllele.rpt", sep="\t", skiprows=n_head, header=None, dtype=str,
                 usecols=[0, 1, 3, 4, 6, 7], quoting=3,
                 names=["allele_id", "allele_sym", "allele_type", "attr", "marker_id", "marker_sym"])
if al.allele_id.str.startswith("#").any():
    raise ValueError("comment line inside MGI_PhenotypicAllele.rpt")
null_alleles = set(al[al.attr.fillna("").str.contains("Null/knockout")].allele_id)
note("null_alleles", len(null_alleles))
gp = pd.read_csv(DL / "mgi" / "MGI_GenePheno.rpt.gz", sep="\t", header=None, dtype=str,
                 names=["composition", "allele_syms", "allele_ids", "background", "mp_id", "pmid", "marker_id",
                        "genotype_id"])
note("genepheno_rows", len(gp))


def classify(r):
    ids = str(r.allele_ids).split("|")
    comp = str(r.composition)
    if "," in str(r.marker_id) or "|" in str(r.marker_id):
        return "multi"
    if not all(i in null_alleles for i in ids):
        return "not_all_null"
    parts = [p.strip() for p in comp.split("/")]
    if any(p in ("+", "A<+>") or p.endswith("<+>") for p in parts):
        return "het"
    if len(parts) == 2 and parts[1] in ("Y", "0"):
        return "hemi_null"
    if len(parts) == 2:
        return "hom_null"
    return "other"


gt = gp.drop_duplicates("genotype_id").copy()
gt["cls"] = gt.apply(classify, axis=1)
for k, v in gt.cls.value_counts().items():
    note(f"genotypes_{k}", int(v))
okg = set(gt[gt.cls.isin(["hom_null", "hemi_null"])].genotype_id)
ann = gp[gp.genotype_id.isin(okg)].copy()
ann["impc"] = ann.pmid.isna() | (ann.pmid.fillna("") == "")   # annotations without a PubMed reference
note("null_annotations", len(ann))
note("null_genotypes", ann.genotype_id.nunique())
note("null_markers", ann.marker_id.nunique())

# ---------- 1:1 orthologs (MGI HOM) with Ensembl IDs (HGNC) ----------
hom = pd.read_csv(DL / "mgi" / "HOM_MouseHumanSequence.rpt.gz", sep="\t", dtype=str)
hom.columns = [c.strip() for c in hom.columns]
ms = hom[hom["NCBI Taxon ID"] == "10090"]
hs = hom[hom["NCBI Taxon ID"] == "9606"]
cm, ch = ms.groupby("DB Class Key").size(), hs.groupby("DB Class Key").size()
one = set(cm[cm == 1].index) & set(ch[ch == 1].index)
orth = ms[ms["DB Class Key"].isin(one)][["DB Class Key", "Mouse MGI ID", "Symbol"]].merge(
    hs[hs["DB Class Key"].isin(one)][["DB Class Key", "Symbol", "HGNC ID"]], on="DB Class Key", suffixes=("_m", "_h"))
# The report is pairwise: a human gene with several mouse orthologs appears in several single-pair classes (for
# example SCD with Scd1 to Scd4). Keep only pairs in which each gene has exactly one partner across all classes.
allp = ms[["DB Class Key", "Mouse MGI ID"]].merge(hs[["DB Class Key", "HGNC ID"]], on="DB Class Key")
n_h_per_m = allp.groupby("Mouse MGI ID")["HGNC ID"].nunique()
n_m_per_h = allp.groupby("HGNC ID")["Mouse MGI ID"].nunique()
note("orthologs_single_pair_classes", len(orth))
orth = orth[(orth["Mouse MGI ID"].map(n_h_per_m) == 1) & (orth["HGNC ID"].map(n_m_per_h) == 1)]
hg = pd.read_csv(DL / "mgi" / "hgnc_complete_set.txt.gz", sep="\t", dtype=str,
                 usecols=["hgnc_id", "symbol", "ensembl_gene_id"])
orth = orth.merge(hg, left_on="HGNC ID", right_on="hgnc_id", how="left")
orth = orth.rename(columns={"Mouse MGI ID": "marker_id", "symbol": "human_symbol"})[
    ["marker_id", "Symbol_m", "human_symbol", "ensembl_gene_id"]]
orth = orth[orth.ensembl_gene_id.notna()]
note("orthologs_1to1", len(orth))

# ---------- Backman et al. 2021 gene burden ----------
frames = []
for acc, trait in BACKMAN.items():
    d = pd.read_csv(DL / "backman" / f"{acc}_buildGRCh38.tsv.gz", sep="\t",
                    usecols=["effect_allele", "beta", "standard_error", "p_value", "Name"], dtype={"effect_allele": str})
    if d.empty:
        raise ValueError(f"empty Backman file {acc}")
    d["trait"] = trait
    d["ensembl_gene_id"] = d.Name.str.extract(r"\((ENSG\d+)\)")[0]
    frames.append(d.drop(columns="Name"))
H = pd.concat(frames, ignore_index=True)
note("backman_rows", len(H))
HM = {mk: H[H.effect_allele == mk] for mk in MASKS}
HG = {mk: dict(tuple(HM[mk].groupby("ensembl_gene_id", sort=False))) for mk in (PRIMARY, STRICT_AF)}

# term listing for the domains
rows = []
for dom, (pr, hm, _) in DOM.items():
    for t in sorted(pr | hm):
        rows.append(dict(domain=dom, mp_id=t, name=terms[t]["name"], mouse_dir=-1 if t in pr else 1,
                         n_annotations=int((ann.mp_id == t).sum())))
pd.DataFrame(rows).to_csv(RES / "mouse_terms.tsv", sep="\t", index=False)


def mouse_dirs(dom_def, use_desc=False):
    rows = []
    for dom, (pr, hm, _) in dom_def.items():
        if use_desc:
            pr2, hm2 = set().union(*[desc(t) for t in pr]), set().union(*[desc(t) for t in hm])
        else:
            pr2, hm2 = pr, hm
        a = ann[ann.mp_id.isin(pr2 | hm2)].copy()
        a["dir"] = np.where(a.mp_id.isin(pr2), -1, 1)
        for mk, g in a.groupby("marker_id"):
            npr, nh = g[g.dir == -1].genotype_id.nunique(), g[g.dir == 1].genotype_id.nunique()
            rows.append(dict(domain=dom, marker_id=mk, n_prot=npr, n_harm=nh, impc_any=bool(g.impc.any()),
                             lit_any=bool((~g.impc).any()), n_geno=g.genotype_id.nunique()))
    M = pd.DataFrame(rows)
    M["mouse_dir"] = np.select([(M.n_prot > 0) & (M.n_harm == 0), (M.n_harm > 0) & (M.n_prot == 0)], [-1, 1], 0)
    return M.merge(orth, on="marker_id", how="inner")


def join_best(M, mask, traits_for, exclude=()):
    G = HG[mask]
    out = []
    for r in M[M.mouse_dir != 0].itertuples():
        tr = [t for t in traits_for[r.domain] if t not in exclude]
        h = G.get(r.ensembl_gene_id)
        if h is None:
            continue
        h = h[h.trait.isin(tr)]
        if h.empty:
            continue
        b = h.sort_values("p_value").iloc[0]
        out.append(dict(domain=r.domain, human_symbol=r.human_symbol, mouse_symbol=r.Symbol_m,
                        ensembl_gene_id=r.ensembl_gene_id, mouse_dir=r.mouse_dir, impc_any=r.impc_any,
                        lit_any=r.lit_any, n_geno=r.n_geno, trait=b.trait, beta=b.beta, se=b.standard_error,
                        p=b.p_value))
    J = pd.DataFrame(out)
    J["conc"] = np.sign(J.beta) == J.mouse_dir
    return J


def rate(J, thr):
    S = J[J.p < thr]
    c, n = int(S.conc.sum()), len(S)
    return c, n, (c / n if n else np.nan), (binomtest(c, n, 0.5).pvalue if n else np.nan)


TRA = {d: v[2] for d, v in DOM.items()}
results = []


def rec(label, c, n, r_, p_, extra=""):
    results.append(dict(analysis=label, concordant=c, n=n, rate=r_, binom_p=p_, note=extra))
    print(f"{label}: {c}/{n} = {r_:.3f} binom p {p_:.3g} {extra}")


M0 = mouse_dirs(DOM)
J0 = join_best(M0, PRIMARY, TRA)
J0.to_csv(RES / "challenge_pairs.tsv", sep="\t", index=False)
for thr in (0.05, 1e-3, 1e-4):
    rec(f"challenge_{PRIMARY}_p<{thr}", *rate(J0, thr))
for dom in DOM:
    rec(f"challenge_{dom}_p<0.05", *rate(J0[J0.domain == dom], 0.05))
rec("challenge_no_pmid_only_p<0.05", *rate(J0[J0.impc_any & ~J0.lit_any], 0.05))
rec("challenge_literature_only_p<0.05", *rate(J0[~J0.impc_any & J0.lit_any], 0.05))
rec("challenge_2plus_genotypes_p<0.05", *rate(J0[J0.n_geno >= 2], 0.05))
rec("challenge_no_hba1c_p<0.05", *rate(join_best(M0, PRIMARY, TRA, exclude=("hba1c",)), 0.05))
rec("challenge_descendant_terms_p<0.05", *rate(join_best(mouse_dirs(DOM, use_desc=True), PRIMARY, TRA), 0.05))
rec("challenge_strict_terms_p<0.05", *rate(join_best(mouse_dirs(DOM_STRICT), PRIMARY, TRA), 0.05))


def ids(names):
    missing = [n for n in names if n not in name2id]
    if missing:
        raise KeyError(f"MP term names not found: {missing}")
    return {name2id[n] for n in names}


DOMm = {d: (ids(p), ids(h), tr) for d, (p, h, tr) in DOM_MEASURED.items()}
Jm = join_best(mouse_dirs(DOMm), PRIMARY, TRA)
Jm.to_csv(RES / "measured_pairs.tsv", sep="\t", index=False)
rec("measured_p<0.05", *rate(Jm, 0.05))
rec("measured_p<0.001", *rate(Jm, 1e-3))
for dom in DOM:
    rec(f"measured_{dom}_p<0.05", *rate(Jm[Jm.domain == dom], 0.05))

# ---------- lipid and blood-count comparator ----------
lb_rows = []
for tr, base in LB.items():
    up, dn = name2id.get("increased " + base), name2id.get("decreased " + base)
    note(f"lb_terms_{tr}", f"{up},{dn}")
    a = ann[ann.mp_id.isin({up, dn})].copy()
    a["dir"] = np.where(a.mp_id == up, 1, -1)
    for mk, g in a.groupby("marker_id"):
        npos, nneg = g[g.dir == 1].genotype_id.nunique(), g[g.dir == -1].genotype_id.nunique()
        md = 1 if (npos > 0 and nneg == 0) else (-1 if (nneg > 0 and npos == 0) else 0)
        lb_rows.append(dict(trait=tr, marker_id=mk, mouse_dir=md, impc_any=bool(g.impc.any()),
                            lit_any=bool((~g.impc).any())))
LBm = pd.DataFrame(lb_rows).merge(orth, on="marker_id", how="inner")
LBm = LBm[LBm.mouse_dir != 0]


def lb_join(mask):
    Hm = HM[mask][HM[mask].trait.isin(LB.keys())][["ensembl_gene_id", "trait", "beta", "standard_error",
                                                   "p_value"]].drop_duplicates(["ensembl_gene_id", "trait"])
    J = LBm.merge(Hm, on=["ensembl_gene_id", "trait"], how="inner").rename(columns={"p_value": "p",
                                                                                     "standard_error": "se"})
    J["conc"] = np.sign(J.beta) == J.mouse_dir
    J["cls"] = np.where(J.trait.isin(LIPIDS), "lipids", "blood")
    return J


LBj = lb_join(PRIMARY)
LBj.to_csv(RES / "lipid_blood_pairs.tsv", sep="\t", index=False)
for thr in (0.05, 1e-3, 1e-4):
    rec(f"lb_all_p<{thr}", *rate(LBj, thr))
    rec(f"lb_lipids_p<{thr}", *rate(LBj[LBj.cls == "lipids"], thr))
    rec(f"lb_blood_p<{thr}", *rate(LBj[LBj.cls == "blood"], thr))


def fisher(a_c, a_n, b_c, b_n, label):
    o, p = fisher_exact([[a_c, a_n - a_c], [b_c, b_n - b_c]], alternative="less")
    results.append(dict(analysis="fisher_" + label, concordant=a_c, n=a_n, rate=o, binom_p=p, note=f"vs {b_c}/{b_n}"))
    print(f"Fisher one-sided {label}: {a_c}/{a_n} vs {b_c}/{b_n}: OR {o:.3f} p {p:.4g}")


c1, n1, _, _ = rate(J0, 0.05)
c2, n2, _, _ = rate(LBj, 0.05)
fisher(c1, n1, c2, n2, "challenge_vs_lb_p<0.05")
c1b, n1b, _, _ = rate(J0, 1e-3)
c2b, n2b, _, _ = rate(LBj, 1e-3)
fisher(c1b, n1b, c2b, n2b, "challenge_vs_lb_p<0.001")
c3, n3, _, _ = rate(Jm, 0.05)
fisher(c3, n3, c2, n2, "measured_vs_lb_p<0.05")
fisher(c1, n1, c3, n3, "challenge_vs_measured_p<0.05")
c3b, n3b, _, _ = rate(Jm, 1e-3)
fisher(c3b, n3b, c2b, n2b, "measured_vs_lb_p<0.001")

# Sidak adjustment of each domain's smallest P for its number of traits (1 to 3), so that metabolic pairs face the
# same per-pair false-positive rate as the single-trait lipid and blood pairs
J0s = J0.assign(p=-np.expm1(J0.domain.map(lambda d: len(TRA[d])) * np.log1p(-J0.p)))
rec("challenge_sidak_p<0.05", *rate(J0s, 0.05))
fisher(*rate(J0s, 0.05)[:2], c2, n2, "challenge_sidak_vs_lb_p<0.05")

# stricter-frequency check: the same pairs built from pLoF variants up to 0.1% (STRICT_AF)
J01, LB01 = join_best(M0, STRICT_AF, TRA), lb_join(STRICT_AF)
for thr in (0.05, 1e-3, 1e-4):
    rec(f"challenge_{STRICT_AF}_p<{thr}", *rate(J01, thr))
    rec(f"lb_{STRICT_AF}_p<{thr}", *rate(LB01, thr))
for thr in (0.05, 1e-3):
    fisher(*rate(J01, thr)[:2], *rate(LB01, thr)[:2], f"challenge_vs_lb_{STRICT_AF}_p<{thr}")


def gene_level(J):
    """One pair per gene: its strongest pair (smallest P) among those passing the threshold, so that a gene with several
    correlated traits (for example hemoglobin, hematocrit, and red cell count) counts once."""
    return J.sort_values(["p", "trait"]).drop_duplicates("ensembl_gene_id")


for thr in (0.05, 1e-3):
    gc_, gl_ = gene_level(J0[J0.p < thr]), gene_level(LBj[LBj.p < thr])
    rec(f"challenge_gene_level_p<{thr}", *rate(gc_, thr))
    rec(f"lb_gene_level_p<{thr}", *rate(gl_, thr))
    fisher(*rate(gc_, thr)[:2], *rate(gl_, thr)[:2], f"challenge_vs_lb_gene_level_p<{thr}")
pd.DataFrame(results).to_csv(RES / "robustness.tsv", sep="\t", index=False)

# ---------- every burden mask: challenge pairs versus lipid and blood pairs ----------
# (each mask is evaluated on the gene-domain and gene-trait pairs that have a test in the main mask, PRIMARY)
P = J0[["domain", "human_symbol", "ensembl_gene_id", "mouse_dir"]].drop_duplicates()
L = LBj[["trait", "human_symbol", "ensembl_gene_id", "mouse_dir", "cls"]].drop_duplicates()
rows = []
for mk in sorted(MASKS):
    Hm = HM[mk][["ensembl_gene_id", "trait", "beta", "p_value"]].drop_duplicates(["ensembl_gene_id", "trait"])
    pm = []
    for dom, tr in TRA.items():
        x = P[P.domain == dom].merge(Hm[Hm.trait.isin(tr)], on="ensembl_gene_id")
        pm.append(x.sort_values("p_value").drop_duplicates(["ensembl_gene_id", "domain"]))
    pm = pd.concat(pm)
    pm["conc"] = np.sign(pm.beta) == pm.mouse_dir
    lb = L.merge(Hm, on=["ensembl_gene_id", "trait"])
    lb["conc"] = np.sign(lb.beta) == lb.mouse_dir
    for thr in (0.05, 1e-3):
        a, b = pm[pm.p_value < thr], lb[lb.p_value < thr]
        ca, na, cb, nb = int(a.conc.sum()), len(a), int(b.conc.sum()), len(b)
        o, pf = fisher_exact([[ca, na - ca], [cb, nb - cb]], alternative="less")
        rows.append(dict(mask=mk, p_thr=thr, metab_conc=ca, metab_n=na, metab_rate=ca / na,
                         metab_binom_p=binomtest(ca, na, 0.5).pvalue, lb_conc=cb, lb_n=nb, lb_rate=cb / nb,
                         lb_binom_p=binomtest(cb, nb, 0.5).pvalue, fisher_OR=o, fisher_p_one_sided=pf))
pd.DataFrame(rows).to_csv(RES / "mask_contrast.tsv", sep="\t", index=False)

# ---------- nulls: within-domain permutation of mouse calls, gene bootstrap, noise-corrected agreement ----------
rng = np.random.default_rng(SEED)
N_PERM = 2000   # permutations and bootstrap resamples
S = J0[J0.p < 0.05].copy()
perm = [(S.groupby("domain").mouse_dir.transform(lambda s: rng.permutation(s.values)) == np.sign(S.beta)).mean()
        for _ in range(N_PERM)]
genes = S.human_symbol.unique()
per_gene = S.groupby("human_symbol").conc.agg(["sum", "size"])
gs, gn = per_gene.loc[genes, "sum"].to_numpy(), per_gene.loc[genes, "size"].to_numpy()
bs = []
for _ in range(N_PERM):
    idx = rng.choice(len(genes), len(genes), replace=True)
    bs.append(gs[idx].sum() / gn[idx].sum())


def noise_corr(J, thr):
    n_tests, S_ = len(J), J[J.p < thr]
    exp_null, n = thr * n_tests, len(S_)
    obs, f = S_.conc.mean(), exp_null / n
    return (obs - 0.5 * f) / (1 - f), n_tests


nc_c, nt_c = noise_corr(J0, 0.05)
# The smallest P among a domain's 1 to 3 traits is used, so the per-pair false-positive rate is at least 0.05 and at
# most 1 - 0.95^k (k traits, if they were independent); this gives an upper expected count and correction.
k_dom = J0.domain.map(lambda d: len(TRA[d]))
exp_null_indep = float((1 - 0.95 ** k_dom).sum())
S05 = J0[J0.p < 0.05]
f_indep = exp_null_indep / len(S05)
nc_c_indep = (S05.conc.mean() - 0.5 * f_indep) / (1 - f_indep)
nc_l, nt_l = noise_corr(LBj, 0.05)
nulls = dict(observed=S.conc.mean(), perm_mean=float(np.mean(perm)),
             perm_p=float(np.mean(np.array(perm) >= S.conc.mean())),
             boot_lo=float(np.percentile(bs, 2.5)), boot_hi=float(np.percentile(bs, 97.5)),
             noise_corrected_challenge=nc_c, tests_challenge=nt_c, noise_corrected_lb=nc_l, tests_lb=nt_l,
             expected_null_pairs_challenge=0.05 * nt_c, expected_null_pairs_challenge_indep=exp_null_indep,
             noise_corrected_challenge_indep=nc_c_indep, n_perm=N_PERM)
pd.DataFrame([nulls]).to_csv(RES / "nulls.tsv", sep="\t", index=False)
print(nulls)

# ---------- named controls ----------
ctl = ["MC4R", "POMC", "LEP", "LEPR", "GIPR", "SLC30A8", "GPR75"]
C = pd.concat([J0[J0.human_symbol.isin(ctl)].assign(set="challenge"),
               Jm[Jm.human_symbol.isin(ctl)].assign(set="measured")])
C.to_csv(RES / "controls.tsv", sep="\t", index=False)
print(C.to_string())
pd.DataFrame(counts).to_csv(RES / "counts.tsv", sep="\t", index=False)
