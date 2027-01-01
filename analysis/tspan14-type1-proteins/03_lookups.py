"""Effects at the TSPAN14 variants: direction across the 25 targets, replication, blood eQTLs, disease alleles, LD.

1. UKB-PPP Olink (Loya et al. 2025): each target at rs10748526 (per C allele, the major allele and the commonest
   catalog lead), at the Alzheimer's disease lead rs6586028 (per T, the risk allele), and at the Crohn's disease lead
   rs7097656 (per the risk allele of Liu et al. 2015, reported as G on the minus strand: C on the plus strand).
2. Replication at rs10748526-C: Qatari plasma SomaScan (Thareja et al. 2022), cerebrospinal fluid SomaScan (Western et
   al. 2024), and AGES-Reykjavik serum SomaScan for MET, ITGA5, and CDH3 (Gudjonsson et al. 2022). The z expected at
   the UKB-PPP effect is the UKB-PPP beta divided by the replication standard error (both in SD units).
3. eQTLGen whole-blood cis-eQTLs of genes near the peak at the same variants, oriented to the named alleles.
4. GWAS Catalog rows for Alzheimer's and Crohn's disease at the locus, and Ensembl LD between rs10748526 and them.

Outputs: results/direction.tsv, results/replication.tsv, results/replication_summary.tsv, results/eqtlgen.tsv,
results/disease_alleles.tsv, results/ld.tsv
"""
import gzip
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest, norm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (AD2_RS, AD_RS, AGES, API, CD_RS, EQTLGEN, GWASCAT_STUDIES, LD_PAIRS, LEAD_ALLELE, LEAD_RS,  # noqa: E402
                    LOYA_PMID, REG, TARGETS, THAREJA_PMID, WESTERN_PMID, YANG_ALLELE, YANG_RS, at_allele, load_json, load_region,
                    name_index, read_tsv, study_map, uniprot_classes, write_tsv)

st = pd.read_csv(GWASCAT_STUDIES, sep="\t", dtype=str)
U, _ = uniprot_classes()
names = name_index(U)

# --- disease risk alleles from the GWAS Catalog rows at the locus
cat = read_tsv("catalog_window.tsv")
cat["snp_allele"] = cat["STRONGEST SNP-RISK ALLELE"].astype(str)
dis = cat[cat["DISEASE/TRAIT"].str.contains(r"(?i)alzheimer|crohn|inflammatory bowel")].copy()
write_tsv(dis, "disease_alleles.tsv")
print(dis[["FIRST AUTHOR", "DISEASE/TRAIT", "STRONGEST SNP-RISK ALLELE", "RISK ALLELE FREQUENCY", "P",
           "OR or BETA"]].to_string(index=False))


def risk_allele(rs, author, trait):
    """Catalogued allele and OR at rs from the row of the named first author and trait (OR < 1: the other allele is
    the risk allele)."""
    r = dis[(dis.SNPS == rs) & dis["FIRST AUTHOR"].str.startswith(author) & (dis["DISEASE/TRAIT"] == trait)]
    if len(r) == 0:
        raise RuntimeError(f"no catalog row for {rs} by {author}")
    r = r.sort_values("P").iloc[0]
    al = r["STRONGEST SNP-RISK ALLELE"].split("-")[-1]
    return al, float(r["OR or BETA"]), r


ad_allele, ad_or, _ = risk_allele(AD_RS, "Bellenguez", "Alzheimer's disease")
cd_allele, cd_or, _ = risk_allele(CD_RS, "Liu JZ", "Crohn's disease")
print(f"{AD_RS}: catalog allele {ad_allele} OR {ad_or}; {CD_RS}: catalog allele {cd_allele} OR {cd_or}")


COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def plus_strand(o, rs, allele):
    """The catalogued allele on the strand of the harmonized file. Liu et al. 2015 report rs7097656 on the minus
    strand (G, risk allele frequency 0.8), where the harmonized files carry C/T with C at about 0.83."""
    h = o[o.rsid == rs].iloc[0]
    if allele in (h.ea, h.oa):
        return allele
    c = COMP[allele]
    if c in (h.ea, h.oa) and {h.ea, h.oa} not in ({"A", "T"}, {"C", "G"}):
        return c
    raise RuntimeError(f"{rs}: allele {allele} not resolvable against {h.ea}/{h.oa}")


def other_allele(o, rs, allele):
    h = o[o.rsid == rs].iloc[0]
    allele = plus_strand(o, rs, allele)
    return h.oa if h.ea == allele else h.ea


# --- UKB-PPP direction for all 25 targets
loya = study_map(st, LOYA_PMID)
rows = []
for acc, syms in zip(loya["STUDY ACCESSION"], loya["syms"]):
    for t in set(syms) & set(TARGETS):
        o = load_region(REG / f"{acc}.tsv")
        aa = plus_strand(o, AD_RS, ad_allele) if ad_or > 1 else other_allele(o, AD_RS, ad_allele)
        ca = plus_strand(o, CD_RS, cd_allele) if cd_or > 1 else other_allele(o, CD_RS, cd_allele)
        rec = {"target": t, "accession": acc}
        for lab, rs, al in (("lead", LEAD_RS, LEAD_ALLELE), ("ad", AD_RS, aa), ("cd", CD_RS, ca)):
            h = at_allele(o, rs, al)
            if h is None:
                raise RuntimeError(f"{t}: {rs} missing from {acc}")
            rec.update({f"{lab}_allele": al, f"{lab}_beta": h.beta, f"{lab}_se": h.se, f"{lab}_z": h.z,
                        f"{lab}_p": h.p, f"{lab}_eaf": h.eaf})
        rows.append(rec)
D = pd.DataFrame(rows).sort_values("lead_z", ascending=False)
D["n"] = D.accession.map(st.set_index("STUDY ACCESSION")["INITIAL SAMPLE SIZE"].str.extract(r"^([\d,]+)")[0]
                         .str.replace(",", "")).astype(int)
if sorted(D.target) != sorted(TARGETS):
    raise RuntimeError("direction table does not cover the 25 targets")
write_tsv(D, "direction.tsv")
print(D[["target", "lead_beta", "lead_p", "ad_z", "cd_z"]].to_string(index=False))
loya_beta = dict(zip(D.target, D.lead_beta))

# --- replication at rs10748526-C
rep = []
for pmid, cohort in ((THAREJA_PMID, "qatar"), (WESTERN_PMID, "csf")):
    s = study_map(st, pmid, names)
    for acc, syms, trait in zip(s["STUDY ACCESSION"], s["syms"], s["DISEASE/TRAIT"]):
        for t in set(syms) & set(TARGETS):
            o = load_region(REG / f"{acc}.tsv")
            h = at_allele(o, LEAD_RS, LEAD_ALLELE)
            if h is None:
                print(f"WARNING: {LEAD_RS} absent from {cohort} {acc} ({t})")
                continue
            rep.append({"cohort": cohort, "accession": acc, "target": t, "trait": trait, "beta": h.beta,
                        "se": h.se, "z": h.z, "p": h.p, "eaf": h.eaf})
for acc, t in AGES.items():
    o = load_region(REG / f"{acc}.tsv", hm=True)
    h = at_allele(o, LEAD_RS, LEAD_ALLELE)
    if h is None:
        raise RuntimeError(f"{LEAD_RS} absent from AGES {acc}")
    rep.append({"cohort": "ages", "accession": acc, "target": t, "trait": f"Serum levels of protein {t}",
                "beta": h.beta, "se": h.se, "z": h.z, "p": h.p, "eaf": h.eaf})
R = pd.DataFrame(rep)
size = st.set_index("STUDY ACCESSION")["INITIAL SAMPLE SIZE"].str.extract(r"^([\d,]+)")[0].str.replace(",", "")
R["n"] = R.accession.map(size).astype(int)    # catalog sample size of each replication study
R["loya_beta"] = R.target.map(loya_beta)
R["expected_z"] = R.loya_beta / R.se
R["concordant"] = np.sign(R.z) == np.sign(R.loya_beta)
R["aligned_z"] = R.z * np.sign(R.loya_beta)
R = R.sort_values(["cohort", "target", "accession"])
write_tsv(R, "replication.tsv")
summ = []
for c, g in R.groupby("cohort"):
    k, n = int(g.concordant.sum()), len(g)
    # one value per target: assays of the same protein in the same people are not independent, so their aligned z
    # are averaged and the average is counted once, with unit variance (conservative when the assays agree less)
    gt = g.groupby("target").aligned_z.mean()
    summ.append({"cohort": c, "n_assays": n, "n_targets": g.target.nunique(), "n_concordant": k,
                 "binom_p": binomtest(k, n, 0.5).pvalue, "n_concordant_p05": int((g.concordant & (g.p < 0.05)).sum()),
                 "stouffer_z": g.aligned_z.sum() / np.sqrt(n), "stouffer_p": norm.sf(g.aligned_z.sum() / np.sqrt(n)),
                 "obs_exp": g.aligned_z.sum() / g.expected_z.abs().sum(),
                 "n_targets_concordant": int((gt > 0).sum()),
                 "binom_p_targets": binomtest(int((gt > 0).sum()), len(gt), 0.5).pvalue,
                 "stouffer_z_targets": gt.sum() / np.sqrt(len(gt)), "stouffer_p_targets": norm.sf(gt.sum() / np.sqrt(len(gt)))})
S = pd.DataFrame(summ)
write_tsv(S, "replication_summary.tsv")
print(R[["cohort", "target", "beta", "z", "p", "expected_z"]].to_string(index=False))
print(S.to_string(index=False))

# --- eQTLGen (GRCh37; Zscore per AssessedAllele)
want = {LEAD_RS, AD_RS, AD2_RS, CD_RS, YANG_RS}
ref_alleles = {LEAD_RS: LEAD_ALLELE}
er = []
with gzip.open(EQTLGEN, "rt") as fh:
    head = fh.readline().rstrip("\n").split("\t")
    ix = {k: head.index(k) for k in ("Pvalue", "SNP", "AssessedAllele", "OtherAllele", "Zscore", "GeneSymbol",
                                     "NrSamples")}
    for ln in fh:
        f = ln.rstrip("\n").split("\t")
        if f[ix["SNP"]] in want:
            er.append({k: f[i] for k, i in ix.items()})
E = pd.DataFrame(er)
if E.empty:
    raise RuntimeError("no eQTLGen rows for the TSPAN14 variants")
E["Zscore"] = E.Zscore.astype(float)
E["Pvalue"] = E.Pvalue.astype(float)
# orient: rs10748526 to C; disease variants to their risk alleles (rs7922621 to A, the risk allele of Yang et al.)
orient = {LEAD_RS: LEAD_ALLELE}
dd = D.iloc[0]
orient[AD_RS] = dd.ad_allele
orient[CD_RS] = dd.cd_allele
orient[YANG_RS] = YANG_ALLELE
E["allele"] = E.SNP.map(orient)
flip = E.allele.notna() & (E.AssessedAllele != E.allele)
E.loc[flip, "Zscore"] = -E.loc[flip, "Zscore"]
E.loc[E.allele.notna(), "AssessedAllele"] = E.loc[E.allele.notna(), "allele"]
E = E.drop(columns=["allele", "OtherAllele"]).sort_values(["SNP", "Pvalue"])
write_tsv(E, "eqtlgen.tsv")
print(E.to_string(index=False))

# --- LD (Ensembl, 1000 Genomes phase 3 Europeans)
ld = []
for a, b in LD_PAIRS:
    j = load_json(API / f"ensembl_ld_{a}_{b}.json")
    ld.append({"snp_a": a, "snp_b": b, "r2": float(j[0]["r2"]), "d_prime": float(j[0]["d_prime"]),
               "population": j[0]["population_name"]})
write_tsv(pd.DataFrame(ld), "ld.tsv")
print(pd.DataFrame(ld).to_string(index=False))
