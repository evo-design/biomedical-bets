"""GWAS Catalog association table (release 2026-12-08): curated rows for circulating PCYOX1 protein and for plasma FAD,
and how many single CLSA metabolites have a curated association (P <= 5e-8) within 250 kb of rs2706762 compared with
every other CLSA locus.
Writes results/catalog_pcyox1_fad.tsv, results/catalog_rs2706762_protein.tsv and results/specificity.json.
Light step: one core, about a minute.
"""
import json
import re
import zipfile

import numpy as np
import pandas as pd

from common import GWASCAT, RES, ROWS

with zipfile.ZipFile(GWASCAT) as z:
    name = [n for n in z.namelist() if n.endswith(".tsv")][0]
    a = pd.read_csv(z.open(name), sep="\t", dtype=str, low_memory=False)
print("catalog rows:", len(a), flush=True)
trait = a["DISEASE/TRAIT"].fillna("")
a["p"] = pd.to_numeric(a["P-VALUE"], errors="coerce")
a["beta"] = pd.to_numeric(a["OR or BETA"], errors="coerce")
a["pos"] = pd.to_numeric(a["CHR_POS"], errors="coerce")

# ---------------------------------------------------------------- PCYOX1 protein and FAD rows
is_pcy = trait.str.contains(r"Prenylcysteine oxidase 1|PCYOX1 protein|protein PCYOX1$", regex=True)
is_ages = (a["STUDY ACCESSION"] == "GCST006585") & (a["SNPS"] == "rs2706762")   # AGES: one study for all proteins
is_fad = trait.str.contains(r"Flavin adenine dinucleotide \(FAD\) levels$", regex=True)
cols = ["FIRST AUTHOR", "PUBMEDID", "STUDY ACCESSION", "DISEASE/TRAIT", "INITIAL SAMPLE SIZE", "SNPS", "CHR_ID",
        "CHR_POS", "STRONGEST SNP-RISK ALLELE", "RISK ALLELE FREQUENCY", "P-VALUE", "OR or BETA", "95% CI (TEXT)"]
sel = a[is_pcy | is_ages | is_fad][cols + ["p"]].sort_values(["STUDY ACCESSION", "CHR_ID", "CHR_POS", "p"])
sel.drop(columns="p").to_csv(RES / "catalog_pcyox1_fad.tsv", sep="\t", index=False)


def signed(r, allele="T"):
    """Effect of the named allele of rs2706762 in SD units (catalog rows give |beta| with 'increase' or 'decrease')."""
    risk = r["STRONGEST SNP-RISK ALLELE"].split("-")[-1]
    b = float(r["OR or BETA"])
    if "decrease" in str(r["95% CI (TEXT)"]):
        b = -b
    if risk == allele:
        return b
    if risk in ("A", "C", "G", "T") and risk != allele:
        return -b
    return np.nan   # allele not reported


rows = []
for r in a[(is_pcy | is_ages) & (a["SNPS"] == "rs2706762")].itertuples(index=False):
    r = dict(zip(a.columns, r))
    rows.append(dict(study=r["STUDY ACCESSION"], author=r["FIRST AUTHOR"], pubmed=r["PUBMEDID"],
                     trait=r["DISEASE/TRAIT"], allele=r["STRONGEST SNP-RISK ALLELE"], p=r["p"],
                     beta_T=signed(r), ci=r["95% CI (TEXT)"], n_text=r["INITIAL SAMPLE SIZE"]))
prot = pd.DataFrame(rows).sort_values(["author", "study", "p"])
# the AGES study is listed twice for rs2706762 (two reagents); keep the stronger row
prot = prot.drop_duplicates("study", keep="first")
prot.to_csv(RES / "catalog_rs2706762_protein.tsv", sep="\t", index=False)
print(prot.to_string())

# QSOX1 protein at its missense rs12371 (plasma SomaScan and plasma mass spectrometry; G allele)
q = a[(a.SNPS == "rs12371") & trait.str.contains(r"QSOX1|Sulfhydryl oxidase 1", regex=True)]
q = q[cols].assign(beta_G=[signed(dict(zip(a.columns, r)), "G") for r in a.loc[q.index].itertuples(index=False)])
q["beta_G_source"] = np.where(q.beta_G.notna(), "catalog", "")
# rows whose catalog allele is "?" are signed from the study's harmonised summary statistics where fetched
for i in q.index[q.beta_G.isna()]:
    f = ROWS / f"{q.at[i, 'STUDY ACCESSION']}_plasma_ms_qsox1.tsv"
    if not f.exists():
        print("WARNING: no allele for", q.at[i, "STUDY ACCESSION"], "and no harmonised rows", flush=True)
        continue
    h = pd.read_csv(f, sep="\t")
    h = h[h.base_pair_location == 180194255]
    if len(h) != 1:
        raise RuntimeError(f"{f}: expected one row at rs12371, found {len(h)}")
    h = h.iloc[0]
    if {h.effect_allele, h.other_allele} != {"G", "A"}:
        raise RuntimeError(f"{f}: unexpected alleles {h.effect_allele}/{h.other_allele}")
    q.at[i, "beta_G"] = float(h.beta) if h.effect_allele == "G" else -float(h.beta)
    q.at[i, "beta_G_source"] = "harmonised"
q.sort_values("STUDY ACCESSION").to_csv(RES / "catalog_qsox1_rs12371.tsv", sep="\t", index=False)
print(q[["FIRST AUTHOR", "STUDY ACCESSION", "DISEASE/TRAIT", "STRONGEST SNP-RISK ALLELE", "P-VALUE", "beta_G"]].to_string())

# ---------------------------------------------------------------- specificity among CLSA single metabolites
clsa = a[(a.PUBMEDID == "36635386") & (a.p <= 5e-8) & a.pos.notna()].copy()
clsa = clsa[~trait[clsa.index].str.contains(r" to |ratio", case=False, regex=True)]
clsa = clsa[~clsa["CHR_ID"].fillna("").str.contains(r"[;x]")]
print("CLSA single-metabolite rows at P <= 5e-8:", len(clsa), "traits:", clsa["DISEASE/TRAIT"].nunique(), flush=True)
clsa = clsa.sort_values(["p", "CHR_ID", "pos"]).rename(columns={"DISEASE/TRAIT": "trait"})
loci = []
for r in clsa.itertuples():
    for L in loci:
        if L["chr"] == r.CHR_ID and abs(L["pos"] - r.pos) <= 250_000:
            L["traits"].add(r.trait)
            break
    else:
        loci.append({"chr": r.CHR_ID, "pos": r.pos, "traits": {r.trait}})
tgt = [L for L in loci if L["chr"] == "2" and abs(L["pos"] - 70261338) <= 250_000]
assert len(tgt) == 1, tgt
others = np.array([len(L["traits"]) for L in loci if L is not tgt[0]])
spec = {"n_loci": len(loci), "n_traits_at_pcyox1": len(tgt[0]["traits"]), "traits_at_pcyox1": sorted(tgt[0]["traits"]),
        "frac_other_loci_single_trait": float(np.mean(others == 1)), "median_other": float(np.median(others))}
print(spec)
json.dump(spec, open(RES / "specificity.json", "w"), indent=1, sort_keys=True)
