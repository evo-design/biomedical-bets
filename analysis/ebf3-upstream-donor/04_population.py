"""Population records for EBF3 canonical splice sites, and gene-level phenotype results.

Writes
  results/splice_site_alleles.tsv  canonical +/-1,2 SNV allele counts at each of the 32 MANE splice sites (gnomAD v4.1
                                   exomes and genomes, PASS only; All of Us short-read genomes) plus the upstream donor
  results/donor_variants.tsv       the c.781+1/+2 substitutions: gnomAD (all, non-UK Biobank), All of Us by ancestry
  results/genebass_burden.tsv      Genebass EBF3 pLoF burden results for the neurodevelopmental phenotypes, with the
                                   phenome-wide test count
  results/genebass_plof_alleles.tsv  Genebass variant QC: high-confidence pLoF variants and allele counts
  results/genebass_burden_variants.tsv  the same variants, with whether each appears in the association results (and so
                                   in the burden test) and its single-variant result for hereditary ataxia
  results/az_gene_ataxia.tsv       AZ PheWAS gene-level collapsing results for hereditary ataxia (G11)
  results/az_variant_carriers.tsv  AZ PheWAS variant-level heterozygote counts for c.781+1G>T, per dataset
"""
import collections
import gzip
import json
import re

from common import POP, ANNOT, RES, MANE_TX

RES.mkdir(parents=True, exist_ok=True)

# ---------- the 32 MANE splice sites ----------
ens = json.load(open(ANNOT / "ens_EBF3.json"))
ex = sorted([(e["start"], e["end"]) for e in [t for t in ens["Transcript"] if t["id"] == MANE_TX][0]["Exon"]],
            key=lambda x: -x[0])
site_of = {}
for i, (s, e) in enumerate(ex):
    if i > 0:
        site_of[e + 1] = site_of[e + 2] = f"acceptor_exon{i + 1}"
    if i < len(ex) - 1:
        site_of[s - 1] = site_of[s - 2] = f"donor_exon{i + 1}"
short = {129873478: "short_donor_exon8", 129873477: "short_donor_exon8"}
sites = sorted(set(site_of.values()), key=lambda s: (int(re.sub(r"\D", "", s)), s.startswith("donor")))
if len(sites) != 32:
    raise SystemExit(f"expected 32 MANE splice sites, found {len(sites)}")

gene = json.load(open(POP / "gnomad_gene_EBF3.json"))["resp"]["data"]["gene"]
cnt = {k: collections.Counter() for k in ("gnomad_exome", "gnomad_genome", "aou")}
for x in gene["variants"]:
    if len(x["ref"]) != 1 or len(x["alt"]) != 1:
        continue
    s = site_of.get(x["pos"]) or short.get(x["pos"])
    if s is None:
        continue
    for src, key in (("exome", "gnomad_exome"), ("genome", "gnomad_genome")):
        d = x.get(src)
        if d and not d.get("filters") and (d.get("ac") or 0) > 0:
            cnt[key][s] += d["ac"]
aw = json.load(open(POP / "aou_splice_windows.json"))
seen = set()
for name, r in aw["resp"].items():
    for it in r["items"]:
        if it["variantType"] != "SNV" or it["variantId"] in seen:
            continue
        seen.add(it["variantId"])
        pos = int(it["variantId"].split("-")[1])
        s = site_of.get(pos) or short.get(pos)
        if s is not None and it["alleleCount"] > 0:
            cnt["aou"][s] += it["alleleCount"]
with open(RES / "splice_site_alleles.tsv", "w") as o:
    o.write("site\tgnomad_exome\tgnomad_genome\taou\n")
    for s in sites + ["short_donor_exon8"]:
        o.write(f"{s}\t{cnt['gnomad_exome'][s]}\t{cnt['gnomad_genome'][s]}\t{cnt['aou'][s]}\n")
with open(RES / "gnomad_constraint.tsv", "w") as o:
    c = gene["gnomad_constraint"]
    o.write("pli\toe_lof\toe_lof_upper\tobs_lof\texp_lof\n")
    o.write(f"{c['pli']}\t{c['oe_lof']}\t{c['oe_lof_upper']}\t{c['obs_lof']}\t{c['exp_lof']}\n")

# ---------- the c.781+1/+2 substitutions ----------
gv = json.load(open(POP / "gnomad_variants.json"))
nu = json.load(open(POP / "gnomad_non_ukb.json"))
aou = json.load(open(POP / "aou_variant_details.json"))
HGVS = {"10-129873451-C-T": "c.781+1G>A", "10-129873451-C-A": "c.781+1G>T", "10-129873451-C-G": "c.781+1G>C",
        "10-129873450-A-T": "c.781+2T>A", "10-129873450-A-G": "c.781+2T>C", "10-129873450-A-C": "c.781+2T>G"}
rows = []
for vid, hg in HGVS.items():
    v = (gv[vid]["resp"].get("data") or {}).get("variant") or {}
    w = (nu[vid]["resp"].get("data") or {}).get("variant") or {}
    e, g, we = v.get("exome") or {}, v.get("genome") or {}, w.get("exome") or {}
    nfe = {p["id"]: p for p in e.get("populations", [])}.get("nfe", {})
    gpop = {p["id"]: p["ac"] for p in g.get("populations", []) if p["ac"]}
    wnfe = {p["id"]: p for p in we.get("populations", [])}.get("nfe", {})
    a = json.loads(aou[vid]["body"]) if aou[vid]["http"] == 200 and aou[vid]["body"].strip().startswith("{") else {}
    rows.append([vid, hg, e.get("ac", 0), e.get("an", 0), ";".join(e.get("filters") or []) or "PASS" if e else "",
                 nfe.get("ac", 0), nfe.get("an", 0), g.get("ac", 0), g.get("an", 0),
                 ",".join(f"{k}:{gpop[k]}" for k in sorted(gpop)), wnfe.get("ac", 0), wnfe.get("an", 0),
                 a.get("totalAlleleCount", 0), a.get("totalAlleleNumber", 0), a.get("eurAlleleCount", 0),
                 a.get("eurAlleleNumber", 0), a.get("afrAlleleCount", 0), a.get("afrAlleleNumber", 0)])
with open(RES / "donor_variants.tsv", "w") as o:
    o.write("variant\thgvsc\texome_ac\texome_an\texome_filters\texome_nfe_ac\texome_nfe_an\tgenome_ac\tgenome_an\t"
            "genome_pops\tnonukb_exome_nfe_ac\tnonukb_exome_nfe_an\taou_ac\taou_an\taou_eur_ac\taou_eur_an\t"
            "aou_afr_ac\taou_afr_an\n")
    for r in rows:
        o.write("\t".join(map(str, r)) + "\n")

# ---------- Genebass ----------
gb = json.load(open(POP / "genebass.json"))
meta = {r["analysis_id"]: r for r in json.loads(gzip.decompress(open(POP / "genebass_phenotypes.json.gz", "rb").read()))}
qc = json.loads(gb["variant-qc"]["body"])
hc = sorted([q for q in qc if q.get("lof") == "HC" and q["allele_count"] > 0], key=lambda q: q["variant_id"])
with open(RES / "genebass_plof_alleles.tsv", "w") as o:
    o.write("variant\tallele_count\n")
    for q in hc:
        o.write(f"{q['variant_id']}\t{q['allele_count']}\n")
P = json.loads(gb["phewas|pLoF"]["body"])["phewas"]
aid = lambda r: f"{r['trait_type']}-{r['phenocode']}-{r['pheno_sex']}-{r['coding']}-{r['modifier']}"  # noqa: E731
KEEP = {"continuous-20016-both_sexes--irnt": "Fluid intelligence score",
        "icd_first_occurrence-130962-both_sexes--": "Specific developmental disorders of speech and language (F80)",
        "icd_first_occurrence-130964-both_sexes--": "Specific developmental disorders of scholastic skills (F81)",
        "icd_first_occurrence-131014-both_sexes--": "Hereditary ataxia (G11)",
        "icd_first_occurrence-131048-both_sexes--": "Epilepsy (G40)",
        "icd_first_occurrence-131100-both_sexes--": "Infantile cerebral palsy (G80)",
        "categorical-Epilepsy_custom-both_sexes--custom": "Epilepsy (custom)"}
n_tests = len(P)
with open(RES / "genebass_burden.tsv", "w") as o:
    o.write("analysis_id\tlabel\tcatalog_description\tn_cases_or_n\ttotal_variants\tbeta_burden\tp_burden\tp_skato\t"
            "n_phenome_tests\n")
    for r in sorted(P, key=aid):
        a = aid(r)
        if a in KEEP:
            m = meta.get(a, {})
            o.write(f"{a}\t{KEEP[a]}\t{m.get('description') or ''}\t{m.get('n_cases', '')}\t{r['total_variants']}\t"
                    f"{r['BETA_Burden']}\t{r['Pvalue_Burden']}\t{r['Pvalue']}\t{n_tests}\n")

# Which of the high-confidence pLoF variants enter the burden test: those present in the variant-level association
# results of a phenotype (hereditary ataxia, G11). Their number must equal the total_variants that Genebass reports.
ATAXIA = "icd_first_occurrence-131014-both_sexes--"
assoc = {x["variant_id"]: x for x in json.loads(gb[ATAXIA]["body"])}
tv = {r["total_variants"] for r in P}
if len(tv) != 1:
    raise SystemExit(f"Genebass pLoF burden total_variants differs across phenotypes: {sorted(tv)}")
tested = [q for q in hc if q["variant_id"] in assoc]
if len(tested) != tv.pop():
    raise SystemExit("high-confidence pLoF variants in the association results do not match total_variants")
with open(RES / "genebass_burden_variants.tsv", "w") as o:
    o.write("variant	consequence	allele_count_qc	in_burden_test	ataxia_ac	ataxia_af_cases	ataxia_p\n")
    for q in hc:
        a = assoc.get(q["variant_id"], {})
        o.write(f"{q['variant_id']}\t{q['consequence']}\t{q['allele_count']}\t{q['variant_id'] in assoc}\t"
                f"{a.get('AC', '')}\t{a.get('AF.Cases', '')}\t{a.get('Pvalue', '')}\n")

# ---------- AZ PheWAS ----------
VN = {"6319c068": "UKB 500k genomes v2", "ba08a93f": "UKB 470k exomes v5"}
azg = json.load(open(POP / "az_gene_EBF3.json"))
out = []
for k, v in azg.items():
    if k.endswith("|models") or v["http"] != 200:
        continue
    V, model, trait = k.split("|")
    for cm, rr in json.loads(v["body"])["data"]["associations"].items():
        for r in rr:
            if "G11" in r["phenotype_name"]:
                s = r.get("stats", {})
                out.append([VN[V[:8]], model, r["phenotype_name"], r["pvalue"],
                            (s.get("qv_cases") or 0) + (s.get("qv_controls") or 0), r.get("samples")])
with open(RES / "az_gene_ataxia.tsv", "w") as o:
    o.write("dataset\tmodel\tphenotype\tpvalue\tqualifying_carriers\tsamples\n")
    for r in sorted(out):
        o.write("\t".join(map(str, r)) + "\n")
azv = json.load(open(POP / "az_phewas.json"))
het = collections.defaultdict(int)
for k, vv in azv.items():
    if "|" in k and vv["http"] == 200:
        for cm, rr in json.loads(vv["body"])["data"]["associations"].items():
            for a in rr:
                st = a.get("stats") or {}
                if st.get("no_ab_cases") is not None and st.get("no_ab_controls") is not None:
                    het[VN[k[:8]]] = max(het[VN[k[:8]]], st["no_ab_cases"] + st["no_ab_controls"])
with open(RES / "az_variant_carriers.tsv", "w") as o:
    o.write("dataset\tmax_heterozygotes_in_displayed_analyses\n")
    for k in sorted(het):
        o.write(f"{k}\t{het[k]}\n")
print("done")
