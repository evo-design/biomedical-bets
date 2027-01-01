#!/usr/bin/env python3
"""Per-allele rows for the GYPB-region allele and the comparison variants in every summary-statistics file used.

Variants (GRCh38 / GRCh37), each oriented to the allele that raises HbA1c:
  rs7679687   4:144024031 / 4:144945184   G>T  T   the GYPB-region allele studied here
  rs13134327  4:143738642 / 4:144659795   G>A  A   published lead of the same signal (Wheeler et al. 2017)
  rs113373052 17:82739582 / 17:80697458   C>T  T   FN3K (non-glycaemic comparison)
  rs17476364  10:69334748 / 10:71094504   T>C  T   HK1 (red cell)
  rs857691    1:158656588 / 1:158626378   C>T  T   SPTA1 (red cell)
  rs4737009   8:41772887 / 8:41630405     G>A  A   ANK1 (red cell)
  rs855791    22:37066896 / 22:37462936   A>G  A   TMPRSS6 (iron)
  rs1800562   6:26092913 / 6:26093141     G>A  G   HFE (iron)
  rs10830963  11:92975544 / 11:92708710   C>G  G   MTNR1B (glycaemic)
  rs7903146   10:112998590 / 10:114758349 C>T  T   TCF7L2 (glycaemic)
  rs4607517   7:44196069 / 7:44235668     G>A  A   GCK (glycaemic)

Sources (rows read by fetch_data.sh): MVP European-ancestry analyses (GWAS Catalog harmonised files; quantitative
traits are inverse-normal transformed, so betas are in SD units; phecodes give odds ratios), FinnGen release 12 type
2 diabetes, Pan-UK Biobank European ancestry (inverse-normal biomarkers and blood counts; phecode 250.2), and MAGIC
2021 European-ancestry files (HbA1c in % units, fasting glucose in mmol/L, fasting insulin in log pmol/L).

Writes results/lookups.tsv (one row per source x trait x variant; any missing or ambiguous row raises) and
results/ensembl_ld.json (the cached Ensembl LD responses and release).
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
DL = DATA / "gypb-hba1c" / "dl"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
Z975 = stats.norm.isf(0.025)

# name, gene label, class, chrom, pos38, pos37, other allele, allele that raises HbA1c
VARIANTS = [
    ("rs7679687", "GYPB", "test", "4", 144024031, 144945184, "G", "T"),
    ("rs13134327", "GYPB lead", "test", "4", 143738642, 144659795, "G", "A"),
    ("rs113373052", "FN3K", "comparison", "17", 82739582, 80697458, "C", "T"),
    ("rs17476364", "HK1", "red cell", "10", 69334748, 71094504, "C", "T"),
    ("rs857691", "SPTA1", "red cell", "1", 158656588, 158626378, "C", "T"),
    ("rs4737009", "ANK1", "red cell", "8", 41772887, 41630405, "G", "A"),
    ("rs855791", "TMPRSS6", "iron", "22", 37066896, 37462936, "G", "A"),
    ("rs1800562", "HFE", "iron", "6", 26092913, 26093141, "A", "G"),
    ("rs10830963", "MTNR1B", "glycaemic", "11", 92975544, 92708710, "C", "G"),
    ("rs7903146", "TCF7L2", "glycaemic", "10", 112998590, 114758349, "C", "T"),
    ("rs4607517", "GCK", "glycaemic", "7", 44196069, 44235668, "G", "A"),
]

MVP = [  # accession, short trait name, kind, words expected in the GWAS Catalog trait description
    ("GCST90475094", "HbA1c", "q", "hemoglobin a1c"), ("GCST90475332", "glucose", "q", "glucose"),
    ("GCST90475667", "T2D_250.2", "b", "250.2"), ("GCST90475673", "T2D_eye_250.23", "b", "250.23"),
    ("GCST90475446", "MCH", "q", "corpuscular hemoglobin"), ("GCST90475470", "MCV", "q", "corpuscular volume"),
    ("GCST90476361", "RDW", "q", "(rdw"), ("GCST90476349", "RBC", "q", "red blood cell"),
    ("GCST90475376", "hemoglobin", "q", "hemoglobin"), ("GCST90475458", "MCHC", "q", "concentration"),
    ("GCST90475341", "hematocrit", "q", "hematocrit"),
]
MAGIC = [  # accession, trait, units
    ("GCST90002244", "HbA1c", "%"), ("GCST90002232", "fasting_glucose", "mmol/L"),
    ("GCST90002238", "fasting_insulin", "log pmol/L"),
]
PAN = [("biomarkers-30750-both_sexes-irnt", "HbA1c", False), ("biomarkers-30740-both_sexes-irnt", "glucose", False),
       ("continuous-30040-both_sexes-irnt", "MCV", False), ("continuous-30020-both_sexes-irnt", "hemoglobin", False),
       ("phecode-250.2-both_sexes", "T2D_250.2", True)]


def orient(df, chrom, pos, ref_col, alt_col, other, allele, label):
    """Return (sign, row) for the unique row at pos whose alleles are {other, allele}; sign +1 if alt_col == allele."""
    m = df[(df["_chrom"] == chrom) & (df["_pos"] == pos)]
    hits = []
    for _, r in m.iterrows():
        if r[ref_col] == other and r[alt_col] == allele:
            hits.append((1, r))
        elif r[ref_col] == allele and r[alt_col] == other:
            hits.append((-1, r))
    if len(hits) != 1:
        raise RuntimeError(f"{label}: expected one row at {chrom}:{pos} {other}/{allele}, found {len(hits)} "
                           f"(rows at position: {len(m)})")
    return hits[0]


rows = []


def add(source, cohort, trait, units, v, beta, se, p_rep, n=None, n_cases=None, n_controls=None, eaf=None, note=""):
    z = beta / se
    rows.append(dict(source=source, cohort=cohort, trait=trait, units=units, variant=v[0], gene=v[1], cls=v[2],
                     allele=v[7], beta=float(beta), se=float(se), z=float(z), p_reported=float(p_rep),
                     p_wald=float(2 * stats.norm.sf(abs(z))), ci_lo=float(beta - Z975 * se),
                     ci_hi=float(beta + Z975 * se), n=n, n_cases=n_cases, n_controls=n_controls, allele_freq=eaf,
                     note=note))


# ---------------------------------------------------------------- MVP, European ancestry (GRCh38)
for acc, trait, kind, words in MVP:
    meta = yaml.safe_load((DL / "mvp" / f"{acc}.h.tsv.gz-meta.yaml").read_text())
    anc = meta["samples"][0]["sample_ancestry_category"]
    if anc != ["European"]:
        raise RuntimeError(f"{acc}: unexpected ancestry {anc}")
    desc = str(meta.get("trait_description")).lower()
    if words not in desc:
        raise RuntimeError(f"{acc}: trait description {desc!r} lacks {words!r}")
    df = pd.read_csv(DL / "mvp" / f"{acc}_rows.tsv", sep="\t", dtype={"chromosome": str}, na_values=["NA"])
    df["_chrom"], df["_pos"] = df["chromosome"].astype(str), df["base_pair_location"].astype(int)
    for v in VARIANTS:
        s, r = orient(df, v[3], v[4], "other_allele", "effect_allele", v[6], v[7], f"MVP {acc} {v[0]}")
        eaf = r.effect_allele_frequency if s == 1 else 1 - r.effect_allele_frequency
        if kind == "q":
            add("MVP", "MVP European ancestry", trait, "SD", v, s * r.beta, r.standard_error, r.p_value,
                n=int(r.n), eaf=float(eaf), note=acc)
        else:
            # odds ratio with 95% CI in the file (standard_error is NA): SE of log OR from the CI width
            se = (math.log(r.ci_upper) - math.log(r.ci_lower)) / (2 * Z975)
            add("MVP", "MVP European ancestry", trait, "log OR", v, s * math.log(r.odds_ratio), se, r.p_value,
                n=int(r.n), n_cases=int(r.num_cases), n_controls=int(r.num_controls), eaf=float(eaf), note=acc)

# ---------------------------------------------------------------- FinnGen R12 type 2 diabetes (GRCh38)
fman = pd.read_csv(DL / "finngen" / "finngen_R12_manifest.tsv", sep="\t")
fm = fman[fman.phenocode == "T2D"]
if len(fm) != 1:
    raise RuntimeError(f"FinnGen manifest: {len(fm)} rows for T2D")
fm = fm.iloc[0]
df = pd.read_csv(DL / "finngen" / "finngen_R12_T2D_rows.tsv", sep="\t", dtype={"chrom": str})
df["_chrom"], df["_pos"] = df["chrom"].astype(str), df["pos"].astype(int)
for v in VARIANTS:
    s, r = orient(df, v[3], v[4], "ref", "alt", v[6], v[7], f"FinnGen T2D {v[0]}")
    eaf = r.af_alt if s == 1 else 1 - r.af_alt
    add("FinnGen", "FinnGen", "T2D", "log OR", v, s * r.beta, r.sebeta, r.pval, n_cases=int(fm.num_cases),
        n_controls=int(fm.num_controls), eaf=float(eaf), note="finngen_R12_T2D")

# ---------------------------------------------------------------- Pan-UK Biobank, European ancestry (GRCh37)
with gzip.open(DL / "panukbb" / "phenotype_manifest.tsv.bgz", "rt") as fh:
    pman = pd.read_csv(fh, sep="\t", low_memory=False, dtype={"phenocode": str})
for fname, trait, binary in PAN:
    m = pman[pman.filename == f"{fname}.tsv.bgz"]
    if len(m) != 1:
        raise RuntimeError(f"Pan-UKBB manifest: {len(m)} rows for {fname}")
    m = m.iloc[0]
    df = pd.read_csv(DL / "panukbb" / f"{fname}_rows.tsv", sep="\t", dtype={"chr": str}, na_values=["NA"])
    df["_chrom"], df["_pos"] = df["chr"].astype(str), df["pos"].astype(int)
    for v in VARIANTS:
        s, r = orient(df, v[3], v[5], "ref", "alt", v[6], v[7], f"Pan-UKBB {fname} {v[0]}")
        if "low_confidence_EUR" in df.columns and r.low_confidence_EUR not in (False, "false"):
            raise RuntimeError(f"Pan-UKBB {fname} {v[0]}: low_confidence_EUR = {r.low_confidence_EUR}")
        afc = "af_controls_EUR" if binary else "af_EUR"
        eaf = r[afc] if s == 1 else 1 - r[afc]
        if binary:
            add("Pan-UKBB", "UK Biobank European ancestry", trait, "log OR", v, s * r.beta_EUR, r.se_EUR,
                10 ** -r.neglog10_pval_EUR, n_cases=int(m.n_cases_EUR), n_controls=int(m.n_controls_EUR),
                eaf=float(eaf), note=f"{fname}; -log10 p {r.neglog10_pval_EUR:.6g}")
        else:
            add("Pan-UKBB", "UK Biobank European ancestry", trait, "SD", v, s * r.beta_EUR, r.se_EUR,
                10 ** -r.neglog10_pval_EUR, n=int(m.n_cases_EUR), eaf=float(eaf),
                note=f"{fname}; -log10 p {r.neglog10_pval_EUR:.6g}")

# ---------------------------------------------------------------- MAGIC 2021, European ancestry (GRCh37)
for acc, trait, units in MAGIC:
    df = pd.read_csv(DL / "magic" / f"{acc}_rows.tsv", sep="\t", dtype={"chromosome": str}, na_values=["NA"])
    df["_chrom"], df["_pos"] = df["chromosome"].astype(str), df["base_pair_location"].astype(int)
    for v in VARIANTS:
        s, r = orient(df, v[3], v[5], "other_allele", "effect_allele", v[6], v[7], f"MAGIC {acc} {v[0]}")
        eaf = (r.effect_allele_frequency if s == 1 else 1 - r.effect_allele_frequency) \
            if not pd.isna(r.effect_allele_frequency) else None
        add("MAGIC 2021", "MAGIC European ancestry", trait, units, v, s * r.beta, r.standard_error, r.p_value,
            n=int(round(r.sample_size)), eaf=eaf, note=acc)

out = pd.DataFrame(rows).sort_values(["source", "cohort", "trait", "variant"]).reset_index(drop=True)
out.to_csv(RES / "lookups.tsv", sep="\t", index=False, float_format="%.6g")
print(f"wrote {RES / 'lookups.tsv'} ({len(out)} rows)")

# Ensembl pairwise LD of rs7679687 (1000 Genomes phase 3 populations) and the Ensembl release, for numbers.json
API = DL / "api" / "ensembl"
ld = {}
for f in sorted(API.glob("ld_*.json")):
    rec = json.loads(f.read_text())[0]
    ld[f"{rec['variation1']}|{rec['variation2']}|{rec['population_name'].split(':')[-1]}"] = dict(
        r2=float(rec["r2"]), d_prime=float(rec["d_prime"]))
if not ld:
    raise ValueError(f"no Ensembl LD responses in {API}")
ens = dict(release=json.loads((API / "info_data.json").read_text())["releases"][0], ld=ld)
(RES / "ensembl_ld.json").write_text(json.dumps(ens, indent=1, sort_keys=True))
print(f"wrote {RES / 'ensembl_ld.json'} ({len(ld)} pairs)")
