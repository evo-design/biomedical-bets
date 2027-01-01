"""Step 2: every result table behind the tmem199-ccdc115 page (seconds, one core).

Reads the supplementary sheets (01_tables.py) and the GTEx, GWAS Catalog, Ensembl and 1000 Genomes downloads
(fetch_data.sh). Writes results/*.tsv:
  lead_ms.tsv        mass-spectrometry (MS) associations of rs312462-A
  affinity.tsv       Olink and SomaLogic look-ups (same donors) of the lead's MS targets, with each assay's Spearman
                     correlation with the MS measurement
  affinity_disc.tsv  associations that an affinity platform discovered in the region (Supplementary Table 14), with
                     the MS effect at the same variant
  coverage.tsv       measurement and association status of V-ATPase subunits and assembly factors
  ld.tsv             r, r2 and D' between rs312462-A and other variants of the region in 1000 Genomes
  kg_panel_counts.tsv  1000 Genomes phase 3 samples per population (the panel behind ld.tsv)
  region_gwas.tsv    published associations of the region's ALOX12 and platelet variants and of the lead
  gtex.tsv           GTEx v8 single-tissue eQTLs of rs312462 (effect of the A allele)
  genes.tsv          GRCh38 coordinates of ALOX12 and RNASEK
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ASSEMBLY, DL, LEAD, TARGETS, gwascat, is_vatpase_subunit, num, se_from_beta_log10p, table, write  # noqa: E402

st1, st9, st11, st14 = table("ST1"), table("ST9"), table("ST11"), table("ST14")
num(st9, ["EAF", "EAF - NFE (gnomAD)", "N", "BETA", "LOG10P", "PIP"])
num(st11, ["EAF.affinity", "BETA.mass.spec", "LOG10P.mass.spec", "BETA.affinity", "SE.affinity", "LOG10P.affinity",
           "N.affinity", "Spearman corr."])
num(st14, ["EAF.affinity", "BETA.affinity", "SE.affinity", "LOG10P.affinity", "EAF.mass.spec", "BETA.mass.spec",
           "SE.mass.spec", "LOG10P.mass.spec"])
num(st1, ["missing.per.mac5"])
seer2gene = dict(zip(st1["prot.id"], st1["hgnc_symbol"]))
at = lambda df, site: df[(df.chr == site[0]) & (df.pos == site[1])]
region = lambda df: df[(df.chr == "17") & df.pos.between(6700000, 7300000)]

# ------------------------------------------------------------------ 1. MS associations of the lead
lead = at(st9, LEAD).copy()
assert (lead["cis/trans"] == "trans").all()
assert sorted(lead["Protein coding gene"]) == sorted(TARGETS), sorted(lead["Protein coding gene"])
assert (lead.EA == "A").all()
lead["se"] = se_from_beta_log10p(lead.BETA, lead.LOG10P)
lead["lo"], lead["hi"] = lead.BETA - 1.959964 * lead.se, lead.BETA + 1.959964 * lead.se
lead = lead.rename(columns={"Protein coding gene": "gene", "EAF - NFE (gnomAD)": "EAF_NFE"})
write(lead.sort_values("BETA", ascending=False)[
    ["gene", "Variant ID", "OA", "EA", "EAF", "EAF_NFE", "N", "BETA", "se", "lo", "hi", "LOG10P", "PIP", "Credible set",
     "Variants in CS", "Consequence.lead", "SYMBOL.lead", "Number supporting peptides", "pQTL.categories",
     "Top effector gene(s) pQTL", "Effector gene score", "eQTL summary (gene - maximum PIP - number of tissues)"]],
    "lead_ms.tsv")

# ------------------------------------------------------------------ 2. same-donor affinity look-ups
n_trans = int((st11["cis/trans"] == "trans").sum())
thr = -np.log10(0.05 / n_trans)
aff = at(st11, LEAD).copy()
aff["gene"] = aff["Seer ID"].map(seer2gene)
aff["significant"] = aff["LOG10P.affinity"] > thr
aff["same_direction"] = np.sign(aff["BETA.affinity"]) == np.sign(aff["BETA.mass.spec"])
aff["n_trans_lookups"] = n_trans
covered = set(aff.gene)
write(aff.sort_values(["gene", "platform"])[
    ["gene", "platform", "Affinity ID", "EA", "EAF.affinity", "N.affinity", "BETA.mass.spec", "LOG10P.mass.spec",
     "BETA.affinity", "SE.affinity", "LOG10P.affinity", "Spearman corr.", "same_direction", "significant",
     "n_trans_lookups"]], "affinity.tsv")
print("targets without an affinity look-up:", sorted(set(TARGETS) - covered))

disc = region(st14).copy()
disc["gene"] = disc["Seer ID"].map(seer2gene)
write(disc.sort_values("pos")[
    ["gene", "Platform", "Affinity ID", "cis/trans", "ID", "pos", "OA", "EA", "EAF.affinity", "N.affinity",
     "BETA.affinity", "SE.affinity", "LOG10P.affinity", "EAF.mass.spec", "BETA.mass.spec", "SE.mass.spec",
     "LOG10P.mass.spec"]], "affinity_disc.tsv")

# ------------------------------------------------------------------ 3. V-ATPase subunits and assembly factors
cov = st1[st1.hgnc_symbol.map(is_vatpase_subunit) | st1.hgnc_symbol.isin(ASSEMBLY)][
    ["hgnc_symbol", "prot.id", "protein_group_id", "missing.per.mac5", "Olink ID", "SomaLogic ID"]].copy()
cov["gwas_tested"] = cov["missing.per.mac5"] <= 30   # the source study analysed protein groups with <=30% missing
cov["role"] = np.where(cov.hgnc_symbol.isin(ASSEMBLY), "assembly factor", "subunit")
cov["target_at_lead"] = cov.hgnc_symbol.isin(lead.gene)
# any significant MS association elsewhere in the region (cis or trans) for these proteins
reg9 = region(st9)
cov["any_region_pqtl"] = cov["prot.id"].isin(reg9["Seer ID"])
write(cov.sort_values(["role", "hgnc_symbol", "missing.per.mac5"]), "coverage.tsv")

# ------------------------------------------------------------------ 4. LD with rs312462-A
panel = pd.read_csv(DL / "1kg" / "integrated_call_samples_v3.20130502.ALL.panel", sep="\t")
pop = dict(zip(panel["sample"], panel["pop"]))
spop = dict(zip(panel["sample"], panel["super_pop"]))
if panel["sample"].duplicated().any():
    raise ValueError("duplicated samples in the 1000 Genomes panel")
write(panel.groupby(["super_pop", "pop"]).size().rename("n_samples").reset_index(), "kg_panel_counts.tsv")


def haps(rs):
    d = json.load(open(DL / "1kg" / f"gt_{rs}.json"))
    pos = [m["start"] for m in d["mappings"] if m["assembly_name"] == "GRCh38"]
    out = {}
    for g in d["genotypes"]:
        if not g["sample"].startswith("1000GENOMES:phase_3:"):
            continue
        a = g["genotype"].split("|")
        if len(a) != 2:
            raise ValueError(f"{rs}: unphased genotype {g['genotype']}")
        out[g["sample"].split(":")[-1]] = a
    if len(out) != 2504:
        raise ValueError(f"{rs}: {len(out)} phase 3 samples")
    return out, pos[0]


PARTNERS = [("rs11571337", "T", "SomaLogic-discovered CCDC115 lead (same donors)"),
            ("rs2271316", "G", "SomaLogic ALOX12 cis lead (same donors); 12-HETE"),
            ("rs434844", "C", "ALOX12 protein; mean platelet volume")]
GROUPS = {"PJL+BEB": lambda s: pop[s] in ("PJL", "BEB"), "SAS": lambda s: spop[s] == "SAS",
          "EUR": lambda s: spop[s] == "EUR"}
H0, pos0 = haps("rs312462")
assert pos0 == LEAD[1]
ld = []
for rs, allele, role in PARTNERS:
    H, pos = haps(rs)
    for gname, keep in GROUPS.items():
        x, y = [], []
        for s in sorted(H0):
            if keep(s):
                for i in (0, 1):
                    x.append(H0[s][i] == "A")
                    y.append(H[s][i] == allele)
        x, y = np.array(x, float), np.array(y, float)
        p1, p2 = x.mean(), y.mean()
        dd = (x * y).mean() - p1 * p2
        r = dd / np.sqrt(p1 * (1 - p1) * p2 * (1 - p2))
        dmax = min(p1 * (1 - p2), (1 - p1) * p2) if dd > 0 else min(p1 * p2, (1 - p1) * (1 - p2))
        ld.append({"snp": rs, "allele": allele, "role": role, "pos": pos, "population": gname,
                   "n_samples": len(x) // 2, "freq_lead_A": p1, "freq_allele": p2, "r": r, "r2": r * r,
                   "dprime": dd / dmax})
write(pd.DataFrame(ld), "ld.tsv")

# ------------------------------------------------------------------ 5. published rows in the region
rows = []
for rs in ["rs312462", "rs2271316", "rs434844", "rs11571337"]:
    for a in gwascat(rs):
        rows.append({"rsid": rs, "trait": a["reported_trait"][0], "effect_allele": a["snp_effect_allele"][0],
                     "beta": a["beta"], "p_mantissa": a["pvalue_mantissa"], "p_exponent": a["pvalue_exponent"],
                     "pubmed": a["pubmed_id"], "accession": a["accession_id"], "first_author": a.get("first_author")})
write(pd.DataFrame(rows), "region_gwas.tsv")

# ------------------------------------------------------------------ 6. GTEx eQTLs of the lead
g = json.load(open(DL / "gtex" / "eqtl_chr17_7010333_G_A_b38.json"))
if g["paging_info"]["totalNumberOfItems"] != len(g["data"]):
    raise ValueError("GTEx download incomplete")
gt = pd.DataFrame([{"gene": r["geneSymbol"], "gencode": r["gencodeId"], "tissue": r["tissueSiteDetailId"],
                    "nes": r["nes"], "p": r["pValue"]} for r in g["data"]])
if gt.empty:
    raise ValueError("no GTEx eQTL rows for rs312462")
write(gt.sort_values(["gene", "tissue"]), "gtex.tsv")

# ------------------------------------------------------------------ 7. gene coordinates
genes = []
for s in ["ALOX12", "RNASEK"]:
    d = json.load(open(DL / "ensembl" / f"{s}.json"))
    assert d["seq_region_name"] == "17" and d["assembly_name"] == "GRCh38"
    genes.append({"gene": s, "start": d["start"], "end": d["end"], "strand": d["strand"], "id": d["id"]})
write(pd.DataFrame(genes), "genes.tsv")
