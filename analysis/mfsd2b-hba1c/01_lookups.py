#!/usr/bin/env python3
"""Per-allele rows for the haplotype tags and the control variants in every summary-statistics file used.

Variants (GRCh38 / GRCh37), each oriented to one named allele:
  rs145091408 2:24058053 / 2:24280923 C>G     effects for G, the HbA1c-lowering allele of the haplotype
  rs11887523  2:24013366 / 2:24236236 G>A     MFSD2B p.A60T; effects for A (same haplotype)
  rs114686503 2:23885811 / 2:24108681 T>C     effects for C (same haplotype)
  rs7903146   10:112998590 / 10:114758349 C>T TCF7L2; effects for T (raises glucose)
  rs10830963  11:92975544 / 11:92708710 C>G   MTNR1B; effects for G (raises glucose)
  rs334       11:5227002 / 11:5248232 T>A     HBB sickle allele; effects for A
  rs1050828   X:153764217 (GRCh37) C>T        G6PD A- (G202A); effects for T (MAGIC files only)

Sources (rows read by fetch_data.sh): MVP African-ancestry analyses (GWAS Catalog harmonised files; quantitative
traits are inverse-normal transformed, so betas are in SD units; phecodes give odds ratios), Pan-UK Biobank African
ancestry (inverse-normal biomarkers; phecode 250.2), and MAGIC 2021 African-American and Ugandan files (HbA1c in %
units, glucose in mmol/L).

Writes results/lookups.tsv (one row per source x trait x variant; any missing or ambiguous row raises) and
results/ensembl_ld.json (LD between the haplotype tags and the Ensembl release, from the cached REST responses).
"""
import gzip
import json
import math
import sys
from pathlib import Path

import pandas as pd
import yaml
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
DL = DATA / "mfsd2b-hba1c" / "dl"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
Z975 = stats.norm.isf(0.025)

# name, chrom, pos38, pos37, other allele, allele of interest
VARIANTS = [
    ("rs145091408", "2", 24058053, 24280923, "C", "G"),
    ("rs11887523", "2", 24013366, 24236236, "G", "A"),
    ("rs114686503", "2", 23885811, 24108681, "T", "C"),
    ("rs7903146", "10", 112998590, 114758349, "C", "T"),
    ("rs10830963", "11", 92975544, 92708710, "C", "G"),
    ("rs334", "11", 5227002, 5248232, "T", "A"),
    ("rs1050828", "X", None, 153764217, "C", "T"),
]

MVP = [  # accession, short trait name, kind
    ("GCST90475093", "HbA1c", "q"), ("GCST90475331", "glucose", "q"), ("GCST90475666", "T2D_250.2", "b"),
    ("GCST90475672", "T2D_eye_250.23", "b"), ("GCST90475375", "hemoglobin", "q"), ("GCST90475445", "MCH", "q"),
    ("GCST90475457", "MCHC", "q"), ("GCST90475340", "hematocrit", "q"), ("GCST90476348", "RBC", "q"),
    ("GCST90476360", "RDW", "q"),
]
MAGIC = [  # accession, cohort, trait, units
    ("GCST90002242", "MAGIC African American", "HbA1c", "%"), ("GCST90002248", "MAGIC Uganda", "HbA1c", "%"),
    ("GCST90002230", "MAGIC African American", "fasting_glucose", "mmol/L"),
    ("GCST90002225", "MAGIC African American", "2h_glucose", "mmol/L"),
]
PAN = [("biomarkers-30750-both_sexes-irnt", "HbA1c", False), ("biomarkers-30740-both_sexes-irnt", "glucose", False),
       ("biomarkers-30840-both_sexes-irnt", "total_bilirubin", False), ("phecode-250.2-both_sexes", "T2D_250.2", True)]


def orient(df, chrom, pos, ref_col, alt_col, other, allele, label, required=True):
    """Return (sign, row) for the unique row at pos whose alleles are {other, allele}; sign +1 if alt_col == allele."""
    m = df[(df["_chrom"] == chrom) & (df["_pos"] == pos)]
    hits = []
    for _, r in m.iterrows():
        if r[ref_col] == other and r[alt_col] == allele:
            hits.append((1, r))
        elif r[ref_col] == allele and r[alt_col] == other:
            hits.append((-1, r))
    if len(hits) != 1:
        if not required and not hits:
            return None
        raise RuntimeError(f"{label}: expected one row at {chrom}:{pos} {other}/{allele}, found {len(hits)} "
                           f"(rows at position: {len(m)})")
    return hits[0]


rows = []


def add(source, cohort, trait, units, vname, allele, beta, se, p_rep, n=None, n_cases=None, n_controls=None,
        eaf=None, note=""):
    z = beta / se
    rows.append(dict(source=source, cohort=cohort, trait=trait, units=units, variant=vname, allele=allele,
                     beta=float(beta), se=float(se), z=float(z), p_reported=float(p_rep),
                     p_wald=float(2 * stats.norm.sf(abs(z))), ci_lo=float(beta - Z975 * se),
                     ci_hi=float(beta + Z975 * se), n=n, n_cases=n_cases, n_controls=n_controls, allele_freq=eaf,
                     note=note))


# ---------------------------------------------------------------- MVP, African ancestry (GRCh38)
for acc, trait, kind in MVP:
    meta = yaml.safe_load((DL / "mvp" / f"{acc}.h.tsv.gz-meta.yaml").read_text())
    anc = meta["samples"][0]["sample_ancestry_category"]
    if anc != ["African American or Afro-Caribbean"]:
        raise RuntimeError(f"{acc}: unexpected ancestry {anc}")
    df = pd.read_csv(DL / "mvp" / f"{acc}_rows.tsv", sep="\t", dtype={"chromosome": str}, na_values=["NA"])
    df["_chrom"], df["_pos"] = df["chromosome"].astype(str), df["base_pair_location"].astype(int)
    for vname, chrom, p38, _, other, allele in VARIANTS:
        if p38 is None:
            continue
        s, r = orient(df, chrom, p38, "other_allele", "effect_allele", other, allele, f"MVP {acc} {vname}")
        eaf = r.effect_allele_frequency if s == 1 else 1 - r.effect_allele_frequency
        if kind == "q":
            add("MVP", "MVP African ancestry", trait, "SD", vname, allele, s * r.beta, r.standard_error, r.p_value,
                n=int(r.n) if "n" in df.columns and not pd.isna(r.get("n")) else int(meta["samples"][0]["sample_size"]),
                eaf=float(eaf), note=acc)
        else:
            # odds ratio with 95% CI in the file (standard_error is NA): SE of log OR from the CI width
            lo, hi = (r.ci_lower, r.ci_upper)
            se = (math.log(hi) - math.log(lo)) / (2 * Z975)
            add("MVP", "MVP African ancestry", trait, "log OR", vname, allele, s * math.log(r.odds_ratio), se,
                r.p_value, n=int(r.n), n_cases=int(r.num_cases), n_controls=int(r.num_controls), eaf=float(eaf),
                note=acc)

# ---------------------------------------------------------------- Pan-UK Biobank, African ancestry (GRCh37)
with gzip.open(DL / "panukbb" / "phenotype_manifest.tsv.bgz", "rt") as fh:
    pman = pd.read_csv(fh, sep="\t", low_memory=False, dtype={"phenocode": str})
for fname, trait, binary in PAN:
    m = pman[pman.filename == f"{fname}.tsv.bgz"]
    if len(m) != 1:
        raise RuntimeError(f"Pan-UKBB manifest: {len(m)} rows for {fname}")
    m = m.iloc[0]
    df = pd.read_csv(DL / "panukbb" / f"{fname}_rows.tsv", sep="\t", dtype={"chr": str}, na_values=["NA"])
    df["_chrom"], df["_pos"] = df["chr"].astype(str), df["pos"].astype(int)
    vname, chrom, _, p37, other, allele = VARIANTS[0]
    s, r = orient(df, chrom, p37, "ref", "alt", other, allele, f"Pan-UKBB {fname} {vname}")
    if r.low_confidence_AFR not in (False, "false"):
        raise RuntimeError(f"Pan-UKBB {fname}: low_confidence_AFR = {r.low_confidence_AFR}")
    afc = "af_controls_AFR" if binary else "af_AFR"
    eaf = r[afc] if s == 1 else 1 - r[afc]
    if binary:
        add("Pan-UKBB", "UK Biobank African ancestry", trait, "log OR", vname, allele, s * r.beta_AFR, r.se_AFR,
            10 ** -r.neglog10_pval_AFR, n_cases=int(m.n_cases_AFR), n_controls=int(m.n_controls_AFR),
            eaf=float(eaf), note=fname)
    else:
        add("Pan-UKBB", "UK Biobank African ancestry", trait, "SD", vname, allele, s * r.beta_AFR, r.se_AFR,
            10 ** -r.neglog10_pval_AFR, n=int(m.n_cases_AFR), eaf=float(eaf), note=fname)

# ---------------------------------------------------------------- MAGIC 2021 (GRCh37; per-file reported p-values)
for acc, cohort, trait, units in MAGIC:
    df = pd.read_csv(DL / "magic" / f"{acc}_rows.tsv", sep="\t", dtype={"chromosome": str}, na_values=["NA"])
    df["_chrom"] = df["chromosome"].astype(str).replace({"23": "X"})
    df["_pos"] = df["base_pair_location"].astype(int)
    for vname, chrom, _, p37, other, allele in VARIANTS:
        hit = orient(df, chrom, p37, "other_allele", "effect_allele", other, allele, f"MAGIC {acc} {vname}",
                     required=False)
        if hit is None:
            print(f"WARNING: {vname} absent from MAGIC {acc}", file=sys.stderr)
            continue
        s, r = hit
        eaf = r.effect_allele_frequency if s == 1 else 1 - r.effect_allele_frequency
        add("MAGIC 2021", cohort, trait, units, vname, allele, s * r.beta, r.standard_error, r.p_value,
            n=int(round(r.sample_size)), eaf=float(eaf), note=acc)

out = pd.DataFrame(rows).sort_values(["source", "cohort", "trait", "variant"]).reset_index(drop=True)
out.to_csv(RES / "lookups.tsv", sep="\t", index=False, float_format="%.6g")
print(f"wrote {RES / 'lookups.tsv'} ({len(out)} rows)")

# Ensembl LD between the haplotype tags and the Ensembl release, from the cached REST responses (00_fetch_api.py),
# copied to results/ so that numbers.json can be rebuilt without the download cache
API = DL / "api" / "ensembl"
ld = {}
for f in sorted(API.glob("ld_*.json")):
    rec = json.loads(f.read_text())[0]
    ld[f"{rec['variation1']}|{rec['variation2']}|{rec['population_name'].split(':')[-1]}"] = dict(
        r2=float(rec["r2"]), d_prime=float(rec["d_prime"]))
if not ld:
    raise SystemExit(f"no Ensembl LD responses in {API}")
ens = dict(ld=ld, ensembl_release=json.loads((API / "info_data.json").read_text())["releases"][0])
(RES / "ensembl_ld.json").write_text(json.dumps(ens, indent=1, sort_keys=True))
print(f"wrote {RES / 'ensembl_ld.json'} ({len(ld)} LD pairs)")
