"""Step 2: every result table behind the herc1-papss page (seconds, one core).

Reads the supplementary sheets (01_tables.py) and the UniProt, Open Targets, GWAS Catalog and 1000 Genomes downloads
(fetch_data.sh). Writes results/*.tsv:
  lead_ms.tsv       mass-spectrometry (MS) associations of rs376195217-C (HERC1 p.Asp76Glu)
  affinity.tsv      Olink and SomaLogic look-ups (same donors) of the lead's MS targets
  coverage.tsv      measurement of PAPSS1 and PAPSS2 (missingness, protein groups, affinity assays)
  tryptic.tsv       shared tryptic peptides of PAPSS1 and PAPSS2 under two digestion rules
  freq.tsv          frequency of the C allele in the cohort, 1000 Genomes populations and gnomAD
  onekg_samples.tsv number of samples in the 1000 Genomes phase 3 panel
  height.tsv        fine-mapped GWAS associations of the allele (Open Targets), i.e. height in British South Asians
  annotation.tsv    consequence of the allele (HERC1 residue 76 checked against UniProt) and the source study's
                    effector-gene annotation
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, LEAD, TARGETS, UNIPROT, gwascat, num, se_from_beta_log10p, table, write  # noqa: E402

st1, st9, st11 = table("ST1"), table("ST9"), table("ST11")
num(st9, ["EAF", "EAF - NFE (gnomAD)", "N", "BETA", "LOG10P", "PIP", "LD proxy"])
num(st11, ["EAF.affinity", "BETA.mass.spec", "LOG10P.mass.spec", "BETA.affinity", "SE.affinity", "LOG10P.affinity",
           "N.affinity", "Spearman corr."])
num(st1, ["missing.per.mac5"])
seer2gene = dict(zip(st1["prot.id"], st1["hgnc_symbol"]))
at = lambda df, site: df[(df.chr == site[0]) & (df.pos == site[1])]

# ------------------------------------------------------------------ 1. MS associations of the lead
lead = at(st9, LEAD).copy()
assert (lead["cis/trans"] == "trans").all()
assert sorted(lead["Protein coding gene"]) == TARGETS, sorted(lead["Protein coding gene"])
assert (lead.EA == "C").all()
lead["se"] = se_from_beta_log10p(lead.BETA, lead.LOG10P)
lead["lo"], lead["hi"] = lead.BETA - 1.959964 * lead.se, lead.BETA + 1.959964 * lead.se
lead = lead.rename(columns={"Protein coding gene": "gene", "EAF - NFE (gnomAD)": "EAF_NFE"})
cols = ["gene", "Seer ID", "Protein group", "Variant ID", "OA", "EA", "EAF", "EAF_NFE", "N", "BETA", "se", "lo", "hi",
        "LOG10P", "PIP", "Credible set", "Variants in CS", "pQTL ID", "Consequence.lead", "SYMBOL.lead",
        "Number supporting peptides", "ID LD-proxy", "LD proxy", "Consequence.proxy", "SYMBOL.proxy",
        "Top effector gene(s) pQTL", "Effector gene score"]
write(lead.sort_values("gene")[cols], "lead_ms.tsv")

# ------------------------------------------------------------------ 2. same-donor affinity look-ups
n_trans = int((st11["cis/trans"] == "trans").sum())
aff = at(st11, LEAD).copy()
aff["gene"] = aff["Seer ID"].map(seer2gene)
aff["significant"] = aff["LOG10P.affinity"] > -np.log10(0.05 / n_trans)
aff["n_trans_lookups"] = n_trans
write(aff[["gene", "platform", "Affinity ID", "EA", "EAF.affinity", "N.affinity", "BETA.mass.spec", "LOG10P.mass.spec",
           "BETA.affinity", "SE.affinity", "LOG10P.affinity", "Spearman corr.", "significant", "n_trans_lookups"]],
      "affinity.tsv")

cov = st1[st1.hgnc_symbol.isin(TARGETS)][["hgnc_symbol", "prot.id", "protein_group_id", "missing.per.mac5", "Olink ID",
                                          "SomaLogic ID", "spear.soma"]]
assert cov["prot.id"].nunique() == 2   # two separate protein groups
write(cov, "coverage.tsv")


# ------------------------------------------------------------------ 3. shared tryptic peptides
def fasta(acc):
    lines = open(DL / "uniprot" / f"{acc}.fasta").read().split("\n")
    assert lines[0].startswith(f">sp|{acc}|")
    return "".join(lines[1:])


def digest(s, missed, lo, hi):
    """Trypsin: cut after K or R unless followed by P; peptides of lo-hi residues with up to `missed` missed cleavages."""
    parts = [p for p in re.split(r"(?<=[KR])(?!P)", s) if p]
    out = set()
    for i in range(len(parts)):
        for j in range(i, min(i + missed + 1, len(parts))):
            pep = "".join(parts[i:j + 1])
            if lo <= len(pep) <= hi:
                out.add(pep)
    return out


s1, s2 = fasta(UNIPROT["PAPSS1"]), fasta(UNIPROT["PAPSS2"])
rows = []
for rule, missed, lo, hi in [("fully cleaved, 7-25 residues", 0, 7, 25), ("fully cleaved, 7-30 residues", 0, 7, 30),
                             ("up to 1 missed cleavage, 7-30 residues", 1, 7, 30)]:
    a, b = digest(s1, missed, lo, hi), digest(s2, missed, lo, hi)
    sh = a & b
    rows.append({"rule": rule, "len_PAPSS1": len(s1), "len_PAPSS2": len(s2), "n_PAPSS1": len(a), "n_PAPSS2": len(b),
                 "n_shared": len(sh), "pct_PAPSS1": 100 * len(sh) / len(a), "pct_PAPSS2": 100 * len(sh) / len(b),
                 "shared": ";".join(sorted(sh))})
write(pd.DataFrame(rows), "tryptic.tsv")

# ------------------------------------------------------------------ 4. allele frequencies
panel = pd.read_csv(DL / "1kg" / "integrated_call_samples_v3.20130502.ALL.panel", sep="\t")
pop = dict(zip(panel["sample"], panel["pop"]))
spop = dict(zip(panel["sample"], panel["super_pop"]))
g = json.load(open(DL / "1kg" / "gt_rs376195217.json"))
assert [m["start"] for m in g["mappings"] if m["assembly_name"] == "GRCh38"] == [LEAD[1]]
gts = {x["sample"].split(":")[-1]: x["genotype"].split("|") for x in g["genotypes"]
       if x["sample"].startswith("1000GENOMES:phase_3:")}
if len(gts) != 2504:
    raise ValueError(f"{len(gts)} phase 3 samples")
write(pd.DataFrame([{"panel_samples": int(panel["sample"].nunique()), "genotyped_samples": len(gts)}]),
      "onekg_samples.tsv")
fr = [{"source": "Genes & Health (source study)", "population": "British Bangladeshi and Pakistani",
       "freq": float(lead.EAF.iloc[0]), "n": int(lead.N.iloc[0])}]
for name, keep in [("BEB", lambda s: pop[s] == "BEB"), ("PJL", lambda s: pop[s] == "PJL"),
                   ("SAS", lambda s: spop[s] == "SAS"), ("EUR", lambda s: spop[s] == "EUR")]:
    al = [a for s, gg in gts.items() if keep(s) for a in gg]
    fr.append({"source": "1000 Genomes phase 3", "population": name, "freq": al.count("C") / len(al), "n": len(al) // 2})
ot = json.load(open(DL / "opentargets" / "variant_15_63775396_G_C.json"))["data"]["variant"]
assert ot["rsIds"] == ["rs376195217"]
for x in ot["alleleFrequencies"]:
    if x["populationName"] in ("sas_adj", "nfe_adj"):
        fr.append({"source": "gnomAD (Open Targets)", "population": x["populationName"].replace("_adj", "").upper(),
                   "freq": x["alleleFrequency"], "n": np.nan})
fr.append({"source": "gnomAD (source study)", "population": "NFE", "freq": float(lead.EAF_NFE.iloc[0]), "n": np.nan})
write(pd.DataFrame(fr), "freq.tsv")

# ------------------------------------------------------------------ 5. GWAS associations of the allele
cs = ot["credibleSets"]
if cs["count"] != len(cs["rows"]):
    raise ValueError("Open Targets credible sets incomplete")
h = pd.DataFrame([{"study": r["study"]["id"], "trait": r["study"]["traitFromSource"], "n": r["study"]["nSamples"],
                   "first_author": r["study"]["publicationFirstAuthor"], "pubmed": r["study"]["pubmedId"],
                   "beta": r["beta"], "se": r["standardError"], "p_mantissa": r["pValueMantissa"],
                   "p_exponent": r["pValueExponent"], "eaf": r["effectAlleleFrequencyFromSource"],
                   "pip": r["locus"]["rows"][0]["posteriorProbability"]} for r in cs["rows"]])
write(h, "height.tsv")
print("GWAS Catalog rows for rs376195217:", len(gwascat("rs376195217")))

# ------------------------------------------------------------------ 6. annotation of the allele
herc1 = fasta(UNIPROT["HERC1"])
cons = [c for c in ot["transcriptConsequences"] if c["aminoAcidChange"]]
assert len(cons) == 1 and cons[0]["target"]["approvedSymbol"] == "HERC1" and cons[0]["aminoAcidChange"] == "D76E"
assert herc1[75] == "D"
l0 = lead.iloc[0]
write(pd.DataFrame([{"gene": "HERC1", "change": "p.Asp76Glu", "uniprot_residue_76": herc1[75], "herc1_length": len(herc1),
                     "source_consequence": l0["Consequence.lead"], "source_symbol": l0["SYMBOL.lead"],
                     "effector_gene": l0["Top effector gene(s) pQTL"], "effector_score": l0["Effector gene score"],
                     "proxy": l0["ID LD-proxy"], "proxy_r2": l0["LD proxy"], "proxy_consequence": l0["Consequence.proxy"],
                     "proxy_symbol": l0["SYMBOL.proxy"]}]), "annotation.tsv")
