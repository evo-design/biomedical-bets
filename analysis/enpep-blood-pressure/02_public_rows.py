#!/usr/bin/env python3
"""Parse the cached public association rows for the ENPEP stop-gain rs33966350-A and the common allele rs6818198-A.

  - GWAS Catalog REST v2 curated associations (with sample sizes from each study record).
  - Open Targets Platform credible sets: UK Biobank exome hypertension (ICD-10 I10), gnomAD allele frequencies,
    and a sign check over every blood pressure or hypertension credible set that contains the variant.
  - FinnGen release R12 hypertension (I9_HYPTENS) rows and case/control counts (a cohort independent of UK Biobank).
  - Ensembl VEP: which allele is the stop codon.

Writes results/gwascat_rows.tsv, results/bp_credible_sets.tsv and results/numbers_public_rows.json.
"""
import glob
import json
import math
import re
import sys
from pathlib import Path

import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
DL = DATA / "enpep-blood-pressure" / "dl"
API = DL / "api"
RES = HERE / "results"
RES.mkdir(exist_ok=True)


def load(p):
    return json.loads(Path(p).read_text())


# ---------------------------------------------------------------- GWAS Catalog curated associations
rows = []
for rs in ("rs33966350", "rs6818198"):
    for f in sorted(glob.glob(str(API / "gwascat" / f"assoc_{rs}_p*.json"))):
        for a in load(f)["_embedded"]["associations"]:
            eff = [x["effect_allele"] for x in a["snp_allele"]]
            m = re.match(r"([\d.]+) unit (increase|decrease)", a.get("beta") or "")
            sign = -1 if m and m.group(2) == "decrease" else 1
            beta = sign * float(m.group(1)) if m else float("nan")
            lo, hi = (float(a["ci_lower"]), float(a["ci_upper"])) if a.get("ci_lower") is not None else (float("nan"),) * 2
            st = load(API / "gwascat" / f"study_{a['accession_id']}.json")
            rows.append({
                "rsid": rs, "accession": a["accession_id"], "pmid": a["pubmed_id"], "first_author": a["first_author"],
                "trait": "; ".join(a["reported_trait"]), "effect_allele": ";".join(eff), "beta": beta,
                "ci_lo": min(sign * lo, sign * hi), "ci_hi": max(sign * lo, sign * hi), "p": float(a["p_value"]),
                "risk_allele_freq": a.get("risk_frequency"), "sample": st.get("initial_sample_size"),
                "cohort": ";".join(st.get("cohort") or []),
            })
gc = pd.DataFrame(rows).sort_values(["rsid", "accession"]).reset_index(drop=True)
gc.to_csv(RES / "gwascat_rows.tsv", sep="\t", index=False, float_format="%.6g")


def n_from(sample):
    """Sum the counts in a GWAS Catalog sample-size string ('31,904 ... cases, 172,474 ... controls')."""
    return sum(int(x.replace(",", "")) for x in re.findall(r"(\d[\d,]*) [A-Za-z]", sample))


def gcrow(rs, acc):
    r = gc[(gc.rsid == rs) & (gc.accession == acc)]
    if len(r) != 1:
        raise RuntimeError(f"expected one GWAS Catalog row for {rs} {acc}, found {len(r)}")
    r = r.iloc[0]
    if r.effect_allele != "A":
        raise RuntimeError(f"{rs} {acc}: effect allele {r.effect_allele}, expected A")
    return {"beta": float(r.beta), "ci_lo": float(r.ci_lo), "ci_hi": float(r.ci_hi), "p": float(r.p),
            "n": n_from(r["sample"]), "sample": r["sample"], "trait": r.trait, "first_author": r.first_author}


num = {
    "gc_csf_western": gcrow("rs33966350", "GCST90422728"),
    "gc_plasma_somascan_pietzner": gcrow("rs33966350", "GCST90247742"),
    "gc_plasma_olink_loya": gcrow("rs33966350", "GCST90469114"),
    "gc_sbp_teixeira": gcrow("rs33966350", "GCST90310304"),
    "gc_sbp_warren": gcrow("rs33966350", "GCST004279"),
    "gc_htn_loya": gcrow("rs33966350", "GCST90468135"),
    "gc_ccb_wu": gcrow("rs33966350", "GCST007929"),
    "gc_fpa_8_16_feofanova": gcrow("rs33966350", "GCST90300628"),
    "gc_desala_fpa_feofanova": gcrow("rs33966350", "GCST90299593"),
    "gc_aspartate_feofanova": gcrow("rs33966350", "GCST90299546"),
    "gc_rs6818198_htn_loya": gcrow("rs6818198", "GCST90468135"),
    "gc_rs6818198_fpa_8_16_feofanova": gcrow("rs6818198", "GCST90300628"),
}
num["gc_csf_western"]["risk_allele_freq"] = float(gc[(gc.rsid == "rs33966350") & (gc.accession == "GCST90422728")].risk_allele_freq.iloc[0])
num["gc_rs6818198_A_freq"] = float(gc[(gc.rsid == "rs6818198") & (gc.accession == "GCST90468135")].risk_allele_freq.iloc[0])
num["gc_n_rows_rs33966350"] = int((gc.rsid == "rs33966350").sum())
# Fibrinopeptide A fragments measured in the same study: every curated row and its direction
fpa = gc[(gc.rsid == "rs33966350") & gc.trait.str.contains("Fibrinopeptide")]
num["gc_fpa_rows_n"] = int(len(fpa))
num["gc_fpa_rows_decrease_n"] = int((fpa.beta < 0).sum())

# ---------------------------------------------------------------- Open Targets Platform
ot_rows, meta, var = [], None, None
for f in sorted(glob.glob(str(API / "opentargets" / "variant_4_110510288_G_A_p*.json"))):
    d = load(f)
    meta = d["data"]["meta"]["dataVersion"]
    var = d["data"]["variant"]
    ot_rows += var["credibleSets"]["rows"]
if len(ot_rows) != var["credibleSets"]["count"]:
    raise RuntimeError(f"Open Targets: {len(ot_rows)} rows, expected {var['credibleSets']['count']}")
af = {a["populationName"]: a["alleleFrequency"] for a in var["alleleFrequencies"]}
bp_re = re.compile(r"hypertens|blood pressure|systolic|diastolic", re.I)
recs = []
for r in ot_rows:
    s = r["study"]
    loc = [x for x in r["locus"]["rows"] if x["variant"]["id"] == "4_110510288_G_A"]
    if s["studyType"] != "gwas" or not bp_re.search(s["traitFromSource"] or "") or not loc:
        continue
    # medication-use traits are not blood pressure measures; blood pressure traits adjusted for medication are kept
    if re.search(r"medication use|drug", s["traitFromSource"], re.I):
        continue
    recs.append({"study": s["id"], "author": s["publicationFirstAuthor"], "project": s["projectId"],
                 "trait": s["traitFromSource"], "n": s["nSamples"], "n_cases": s["nCases"], "n_controls": s["nControls"],
                 "beta": loc[0]["beta"], "pip": loc[0]["posteriorProbability"],
                 "p": (loc[0]["pValueMantissa"] * 10 ** loc[0]["pValueExponent"]) if loc[0]["pValueMantissa"] else None})
bp = pd.DataFrame(recs).sort_values(["study"]).reset_index(drop=True)
bp.to_csv(RES / "bp_credible_sets.tsv", sep="\t", index=False, float_format="%.6g")
bk = bp[bp.study == "GCST90077646"]
if len(bk) != 1:
    raise RuntimeError("Open Targets: UK Biobank exome ICD-10 I10 hypertension credible set (GCST90077646) not found")
bk = bk.iloc[0]
z_bk = stats.norm.isf(bk.p / 2)
se_bk = abs(bk.beta) / z_bk
num["ot_release"] = f"{meta['year']}.{meta['month']}"
num["ot_htn_backman"] = {"beta": float(bk.beta), "p": float(bk.p), "n_cases": int(bk.n_cases), "n_controls": int(bk.n_controls),
                         "or": math.exp(bk.beta), "se_from_p": float(se_bk),
                         "or_lo": math.exp(bk.beta - 1.96 * se_bk), "or_hi": math.exp(bk.beta + 1.96 * se_bk)}
num["ot_af_nfe"] = af["nfe_adj"]
num["ot_af_fin"] = af["fin_adj"]
num["ot_bp_credible_sets_n"] = int(len(bp))
num["ot_bp_credible_sets_positive_n"] = int((bp.beta > 0).sum())
num["ot_bp_credible_sets_non_ukb_n"] = int((bp.project == "FINNGEN_R12").sum())

# ---------------------------------------------------------------- FinnGen R12
fg = pd.read_csv(DL / "finngen" / "finngen_R12_I9_HYPTENS_enpep.tsv", sep="\t")
fg.columns = [c.lstrip("#") for c in fg.columns]
man = pd.read_csv(DL / "finngen" / "finngen_R12_manifest.tsv", sep="\t")
mrow = man[man.phenocode == "I9_HYPTENS"]
if len(mrow) != 1:
    raise RuntimeError("FinnGen manifest: I9_HYPTENS not found")
mrow = mrow.iloc[0]


def fgrow(pos, ref, alt):
    r = fg[(fg.pos == pos) & (fg.ref == ref) & (fg.alt == alt)]
    if len(r) != 1:
        raise RuntimeError(f"FinnGen: expected one row at {pos} {ref}>{alt}, found {len(r)}")
    r = r.iloc[0]
    return {"rsid": r.rsids, "beta": float(r.beta), "se": float(r.sebeta), "p": float(r.pval), "af_alt": float(r.af_alt),
            "or": math.exp(r.beta), "or_lo": math.exp(r.beta - 1.96 * r.sebeta), "or_hi": math.exp(r.beta + 1.96 * r.sebeta)}


num["finngen_htn_stop"] = fgrow(110510288, "G", "A")
num["finngen_htn_rs6818198"] = fgrow(110434637, "G", "A")
num["finngen_htn_cases"] = int(mrow.num_cases)
num["finngen_htn_controls"] = int(mrow.num_controls)
num["finngen_htn_phenotype"] = f"{mrow.phenocode}: {mrow.phenotype}"

# ---------------------------------------------------------------- Ensembl VEP
vep = load(API / "ensembl" / "vep_rs33966350.json")[0]
can = [t for t in vep["transcript_consequences"] if t.get("gene_symbol") == "ENPEP" and t.get("canonical")]
if len(can) != 1:
    raise RuntimeError(f"VEP: expected one canonical ENPEP consequence, found {len(can)}")
can = can[0]
if can["variant_allele"] != "A" or "stop_gained" not in can["consequence_terms"]:
    raise RuntimeError(f"VEP: allele A is not the stop allele: {can}")
num["vep"] = {"transcript": can["transcript_id"], "allele": can["variant_allele"], "consequence": can["consequence_terms"][0],
              "amino_acids": can["amino_acids"], "protein_position": can["protein_start"], "codons": can["codons"],
              "ensembl_release": load(API / "ensembl" / "info_data.json")["releases"][0]}

lk = load(API / "ensembl" / "lookup_ENPEP.json")
if lk["display_name"] != "ENPEP" or lk["assembly_name"] != "GRCh38":
    raise RuntimeError(f"unexpected Ensembl lookup: {lk.get('display_name')} {lk.get('assembly_name')}")
num["enpep_gene"] = {"chrom": lk["seq_region_name"], "start": lk["start"], "end": lk["end"], "strand": lk["strand"]}

# ---------------------------------------------------------------- Ensembl LD (1000 Genomes phase 3, Europeans)
for a, b in (("rs33966350", "rs139051778"), ("rs6818198", "rs2087160")):
    ld = load(API / "ensembl" / f"ld_{a}_{b}_EUR.json")
    if len(ld) != 1:
        raise RuntimeError(f"Ensembl LD: expected one row for {a}-{b}, got {ld}")
    num[f"ld_{a}_{b}"] = {"r2": float(ld[0]["r2"]), "d_prime": float(ld[0]["d_prime"]), "population": ld[0]["population_name"]}

json.dump(num, open(RES / "numbers_public_rows.json", "w"), indent=1, sort_keys=True)
print(json.dumps(num, indent=1))
