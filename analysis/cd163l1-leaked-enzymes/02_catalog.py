"""GWAS Catalog associations on the CD163L1 haplotype in other cohorts, platforms, and fluids.

The haplotype is rs4072797 and its 40 proxies in 1000 Genomes Europeans (r2 >= 0.8, Ensembl). Every catalogued
association of these variants is aligned to the haplotype allele, which is the minor allele of each variant (Ensembl;
for variants without an Ensembl minor allele, the haplotype allele is the effect allele of a row of the same variant
whose reported frequency is below 0.5). Rows whose effect allele is not reported ("?") cannot be aligned and are kept with
direction NA. The catalogue reports absolute effects with "unit increase/decrease"; standard errors are derived from
the reported P values (two-sided normal). The r2 column is European (1000 Genomes EUR). Writes results/catalog_rows.tsv
and results/haplotype_ld.tsv (the queried variants with their European r2, and the pairwise r2 and D' with rs4072797
of rs76502535 in Europeans, of the AASK lead variants in Africans, and of the Korean LDH lead in East Asians)."""
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, RES, STUDY, read_tsv, se_from_beta_p, write_tsv

ld = {x["variation2"]: float(x["r2"]) for x in json.load(open(DL / "ensembl" / "ld_rs4072797_eur.json"))}
ld["rs4072797"] = 1.0
minor = {r["rsid"]: r["minor_allele"] for r in read_tsv(DL / "ensembl" / "alleles.tsv")}

rows = read_tsv(DL / "gwascat" / "assoc_rs4072797_proxies.tsv")
for r in rows:   # haplotype allele of variants without an Ensembl minor allele, from rows with a reported frequency
    rs, allele = r["snp_allele"].rsplit("-", 1)
    if minor.get(rs) in (None, "None") and allele != "?" and r["risk_frequency"] not in ("NR", "None", ""):
        f = float(r["risk_frequency"])
        if f < 0.5:
            minor[rs] = allele

out = []
for r in rows:
    rs, allele = r["snp_allele"].rsplit("-", 1)
    m = re.match(r"([0-9.eE+-]+)\s+(.*)\s+(increase|decrease)$", r["beta"].strip())
    if not m:
        raise SystemExit(f"cannot parse beta {r['beta']!r} for {r['snp_allele']} {r['reported_trait']}")
    size, unit, direction = float(m.group(1)), m.group(2), m.group(3)
    signed = size if direction == "increase" else -size
    if allele == "?":
        align = None
    elif minor.get(rs) not in (None, "None"):
        align = 1 if allele == minor[rs] else -1
    else:
        raise SystemExit(f"cannot align {r['snp_allele']}: no minor allele and no row with a reported frequency")
    p = float(r["p_value"])
    beta = signed * align if align is not None else float("nan")
    cohort, platform, fluid = STUDY.get(r["pubmed_id"], ("other", "other", "other"))
    out.append(dict(rsid=rs, r2_eur=ld.get(rs, float("nan")), effect_allele=allele, trait=r["reported_trait"],
                    beta_hap=beta, abs_beta=size, unit=unit, p=p, se=se_from_beta_p(size, p) if p > 0 else float("nan"),
                    risk_frequency=r["risk_frequency"], pubmed_id=r["pubmed_id"], first_author=r["first_author"],
                    study_accession=r["study_accession"], cohort=cohort, platform=platform, fluid=fluid))
out.sort(key=lambda r: (r["pubmed_id"], r["trait"], r["rsid"]))
write_tsv(RES / "catalog_rows.tsv", out, ["pubmed_id", "first_author", "cohort", "platform", "fluid", "trait", "rsid",
                                          "r2_eur", "effect_allele", "beta_hap", "abs_beta", "unit", "se", "p",
                                          "risk_frequency", "study_accession"])
# linkage disequilibrium used on the page, written to results/ so that numbers.json can be rebuilt without data/
ldrows = [dict(variant=v, population="EUR", source="proxy_query", r2=r2, d_prime=float("nan"))
          for v, r2 in sorted(ld.items())]
for v, pop in (("rs76502535", "eur"), ("rs117950871", "afr"), ("rs4075106", "afr"), ("rs76502535", "afr"),
               ("rs12300843", "afr"), ("rs7973752", "eas")):
    x = json.load(open(DL / "ensembl" / f"pair_rs4072797_{v}_{pop}.json"))
    if len(x) != 1:
        raise SystemExit(f"expected one pairwise LD row for rs4072797 and {v} in {pop}, got {len(x)}")
    ldrows.append(dict(variant=v, population=pop.upper(), source="pairwise", r2=float(x[0]["r2"]),
                       d_prime=float(x[0]["d_prime"])))
write_tsv(RES / "haplotype_ld.tsv", ldrows, ["variant", "population", "source", "r2", "d_prime"])

for r in out:
    print(f"{r['first_author'][:12]:12s} {r['trait'][:55]:55s} {r['rsid']:12s} {r['beta_hap']:+.4f} p {r['p']:.2g}")
