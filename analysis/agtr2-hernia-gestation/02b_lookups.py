#!/usr/bin/env python3
"""Database lookups quoted on the page: Open Targets Platform and Mouse Genome Informatics (MGI).

Open Targets (dl/opentargets/opentargets_lookup.json, one GraphQL response): the colocalization posterior (h4)
between the Choquet et al. 2022 inguinal hernia credible set at the lead marker (GCST90239723) and the Solé-Navais
et al. 2023 gestational duration credible set (GCST90275117); and, for the credible sets of the two Zhang et al.
2017 studies imported from the GWAS Catalog (GCST004898 preterm birth, GCST004899 gestational age) in the
colocalization window, whether the sign of each row agrees with FinnGen R12 for the same allele (prolonged pregnancy
for gestational age, preterm birth for preterm birth).

MGI (dl/mgi/MGI_GenePheno.rpt with term names from VOC_MammalianPhenotype.rpt): every phenotype term annotated to a
genotype of Agtr2 (MGI:87966), and whether any term names hernia, inguinal, parturition, gestation, labor, or dystocia.

Writes results/opentargets_lookup.tsv, results/opentargets_zhang.tsv, and results/mgi_agtr2_terms.tsv.
"""
import json
import re

import pandas as pd

from common import DL, RES, WIN

AGTR2_MGI = "MGI:87966"
KEYWORDS = re.compile(r"hernia|inguinal|parturition|gestation|\blabou?r\b|dystocia", re.I)
HERNIA_STUDY, GESTATION_STUDY = "GCST90239723", "GCST90275117"
ZHANG = {"GCST004899": "O15_PREG_PROLONGED", "GCST004898": "O15_PRETERM"}

# ---------------------------------------------------------------- Open Targets
d = json.load(open(DL / "opentargets" / "opentargets_lookup.json"))
if d.get("errors"):
    raise SystemExit(f"Open Targets response has errors: {d['errors']}")
d = d["data"]
version = f"{d['meta']['dataVersion']['year']}.{d['meta']['dataVersion']['month']}"
cs = d["credibleSets"]["rows"]
if len(cs) != 1:
    raise SystemExit(f"expected one {HERNIA_STUDY} credible set at the lead marker, found {len(cs)}")
cs = cs[0]
hits = [r for r in cs["colocalisation"]["rows"] if r["otherStudyLocus"]["study"]["id"] == GESTATION_STUDY]
if len(hits) != 1:
    raise SystemExit(f"expected one colocalization with {GESTATION_STUDY}, found {len(hits)}")
h = hits[0]
pd.DataFrame([{"data_version": version, "study_locus": cs["studyLocusId"], "study": HERNIA_STUDY,
               "lead_variant": cs["variant"]["id"], "other_study": GESTATION_STUDY,
               "other_lead_variant": h["otherStudyLocus"]["variant"]["id"], "method": h["colocalisationMethod"],
               "h4": h["h4"]}]).to_csv(RES / "opentargets_lookup.tsv", sep="\t", index=False)

fg = {ph: pd.read_csv(DL / "finngen" / f"{ph}.region.tsv", sep="\t") for ph in set(ZHANG.values())}
rows = []
for r in d["zhang"]["rows"]:
    chrom, pos, ref, alt = r["variant"]["id"].split("_")
    pos = int(pos)
    if chrom != "X" or not WIN[0] <= pos <= WIN[1]:
        continue
    ph = ZHANG[r["study"]["id"]]
    f = fg[ph]
    m = f[(f.pos == pos) & (f.ref == ref) & (f.alt == alt)]
    if len(m) != 1:
        raise SystemExit(f"{r['variant']['id']}: {len(m)} matching rows in FinnGen {ph}")
    fb = float(m.beta.iloc[0])
    rows.append({"study": r["study"]["id"], "trait": r["study"]["traitFromSource"], "variant": r["variant"]["id"],
                 "rsid": ";".join(r["variant"]["rsIds"] or []), "ot_beta": r["beta"], "finngen_endpoint": ph,
                 "finngen_beta": fb, "sign_agrees": (r["beta"] > 0) == (fb > 0)})
if not rows:
    raise SystemExit("no Zhang et al. credible sets in the window")
z = pd.DataFrame(rows)
z.to_csv(RES / "opentargets_zhang.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- MGI
gp = pd.read_csv(DL / "mgi" / "MGI_GenePheno.rpt", sep="\t", header=None, dtype=str,
                 names=["allelic_composition", "allele_symbols", "allele_ids", "background", "mp_id", "pubmed",
                        "marker_ids", "genotype_id"])
gp = gp[gp.marker_ids.fillna("").str.split("|").apply(lambda ids: AGTR2_MGI in ids)]
if gp.empty:
    raise SystemExit(f"no genotypes for {AGTR2_MGI} in MGI_GenePheno.rpt")
voc = pd.read_csv(DL / "mgi" / "VOC_MammalianPhenotype.rpt", sep="\t", header=None, dtype=str, usecols=[0, 1],
                  names=["mp_id", "term"])
terms = gp.groupby("mp_id").agg(n_genotypes=("genotype_id", "nunique"),
                                genotypes=("allelic_composition", lambda s: ";".join(sorted(set(s))))).reset_index()
terms = terms.merge(voc, on="mp_id", how="left")
if terms.term.isna().any():
    raise SystemExit(f"MP terms without a name: {terms[terms.term.isna()].mp_id.tolist()}")
terms["keyword_match"] = terms.term.str.contains(KEYWORDS)
terms["n_agtr2_genotypes"] = gp.genotype_id.nunique()
terms[["mp_id", "term", "n_genotypes", "n_agtr2_genotypes", "keyword_match", "genotypes"]].to_csv(
    RES / "mgi_agtr2_terms.tsv", sep="\t", index=False)

print(f"Open Targets {version}: h4 {h['h4']:.4f}; Zhang rows in window {len(z)}, sign agrees {int(z.sign_agrees.sum())}")
print(f"MGI: {gp.genotype_id.nunique()} Agtr2 genotypes, {len(terms)} terms, {int(terms.keyword_match.sum())} keyword matches")
