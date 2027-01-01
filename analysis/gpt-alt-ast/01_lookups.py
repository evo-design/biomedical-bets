#!/usr/bin/env python3
"""Per-allele rows for the GPT-region haplotype and the control variants in every summary-statistics file used.

Variants (GRCh38 / GRCh37), each oriented to one named allele:
  rs73716220  8:144493557 / 8:145718940 G>A     effects for A, the ALT-lowering allele of the haplotype
  rs201082887 8:144507115 / 8:145732498 T>G     MVP lead at the locus; effects for G (ALT-lowering; MVP only)
  rs738409    22:43928847 / 22:44324727 C>G     PNPLA3 I148M; effects for G (raises liver fat, ALT and AST)
  rs6834314   4:87292656 / 4:88213808 A>G       HSD17B13 region; effects for G (lowers ALT and AST)
  Orientation controls for the Uganda files (effects for the second allele listed):
  rs61730509 7:87412017 / 7:87041333 C>T (ABCB4); rs4841132 8:9326086 / 8:9183596 A>G (PPP1R3B);
  rs1621388 12:121184760 / 12:121622563 G>A (P2RX7); rs13395911 2:232655544 / 2:233520254 A>T (EFHD1).

Sources (rows read by fetch_data.sh): MVP African-ancestry analyses (GWAS Catalog harmonised files; quantitative traits
inverse-normal transformed, so betas are in SD units; phecodes give odds ratios), Pan-UK Biobank African ancestry
(inverse-normal ALT, AST, GGT), and the Uganda Genome Resource ALT and AST files (Uganda and three other African
cohorts; inverse-normal traits). In the Uganda files the reported beta refers to the first allele of the identifier
chr:pos:allele1:allele2; 02_tests.py checks this orientation against MVP.

Writes results/lookups.tsv (one row per source x cohort x trait x variant). Any missing or ambiguous required row raises.
Also copies the cached Ensembl pairwise LD records (1000 Genomes) and the Ensembl release into results/ensembl_ld.json,
so that 08_numbers.py reads only results/.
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
DL = DATA / "gpt-alt-ast" / "dl"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
Z975 = stats.norm.isf(0.025)

# name, chrom, pos38, pos37, other allele, allele of interest, role
VARIANTS = [
    ("rs73716220", "8", 144493557, 145718940, "G", "A", "target"),
    ("rs201082887", "8", 144507115, 145732498, "T", "G", "target"),
    ("rs738409", "22", 43928847, 44324727, "C", "G", "control"),
    ("rs6834314", "4", 87292656, 88213808, "A", "G", "control"),
    ("rs61730509", "7", 87412017, 87041333, "C", "T", "orientation"),
    ("rs4841132", "8", 9326086, 9183596, "A", "G", "orientation"),
    ("rs1621388", "12", 121184760, 121622563, "G", "A", "orientation"),
    ("rs13395911", "2", 232655544, 233520254, "A", "T", "orientation"),
]
MVP = [  # accession, trait, kind
    ("GCST90475111", "ALT", "q"), ("GCST90475120", "AST", "q"), ("GCST90475108", "ALT_max", "q"),
    ("GCST90475117", "AST_max", "q"), ("GCST90475102", "albumin", "q"),
    ("GCST90476096", "phe_573.7", "b"), ("GCST90478462", "phe_573.6", "b"), ("GCST90476080", "phe_571", "b"),
    ("GCST90476083", "phe_571.5", "b"), ("GCST90478453", "phe_571.51", "b"), ("GCST90478457", "phe_572", "b"),
    ("GCST90477185", "phe_155.1", "b"),
]
PAN = [("biomarkers-30620-both_sexes-irnt", "ALT"), ("biomarkers-30650-both_sexes-irnt", "AST"),
       ("biomarkers-30730-both_sexes-irnt", "GGT")]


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
    for vname, chrom, p38, _, other, allele, role in VARIANTS:
        if role == "orientation" and trait != "ALT":
            continue
        s, r = orient(df, chrom, p38, "other_allele", "effect_allele", other, allele, f"MVP {acc} {vname}")
        eaf = r.effect_allele_frequency if s == 1 else 1 - r.effect_allele_frequency
        if kind == "q":
            add("MVP", "MVP African ancestry", trait, "SD", vname, allele, s * r.beta, r.standard_error, r.p_value,
                n=int(r.n), eaf=float(eaf), note=acc)
        else:
            se = (math.log(r.ci_upper) - math.log(r.ci_lower)) / (2 * Z975)
            add("MVP", "MVP African ancestry", trait, "log OR", vname, allele, s * math.log(r.odds_ratio), se,
                r.p_value, n=int(r.n), n_cases=int(r.num_cases), n_controls=int(r.num_controls), eaf=float(eaf),
                note=acc)

# ---------------------------------------------------------------- Pan-UK Biobank, African ancestry (GRCh37)
with gzip.open(DL / "panukbb" / "phenotype_manifest.tsv.bgz", "rt") as fh:
    pman = pd.read_csv(fh, sep="\t", low_memory=False, dtype={"phenocode": str})
for fname, trait in PAN:
    m = pman[pman.filename == f"{fname}.tsv.bgz"]
    if len(m) != 1:
        raise RuntimeError(f"Pan-UKBB manifest: {len(m)} rows for {fname}")
    m = m.iloc[0]
    df = pd.read_csv(DL / "panukbb" / f"{fname}_rows.tsv", sep="\t", dtype={"chr": str}, na_values=["NA"])
    df["_chrom"], df["_pos"] = df["chr"].astype(str), df["pos"].astype(int)
    vname, chrom, _, p37, other, allele, _ = VARIANTS[0]
    s, r = orient(df, chrom, p37, "ref", "alt", other, allele, f"Pan-UKBB {fname} {vname}")
    if r.low_confidence_AFR not in (False, "false"):
        raise RuntimeError(f"Pan-UKBB {fname}: low_confidence_AFR = {r.low_confidence_AFR}")
    eaf = r.af_AFR if s == 1 else 1 - r.af_AFR
    add("Pan-UKBB", "UK Biobank African ancestry", trait, "SD", vname, allele, s * r.beta_AFR, r.se_AFR,
        10 ** -r.neglog10_pval_AFR, n=int(m.n_cases_AFR), eaf=float(eaf), note=fname)

# ---------------------------------------------------------------- Uganda Genome Resource (GRCh37)
for trait, fname in (("ALT", "ALT_rows.tsv"), ("AST", "AST_rows.tsv")):
    lines = (DL / "uganda" / fname).read_text().strip().split("\n")
    hdr = lines[0].split()
    recs = {}
    for ln in lines[1:]:
        f = ln.split()
        if len(f) == len(hdr):
            recs[f[0]] = dict(zip(hdr, f))
        elif "NOT FOUND" not in ln:
            raise RuntimeError(f"Uganda {fname}: malformed row {ln[:80]}")
    for vname, chrom, _, p37, other, allele, role in VARIANTS:
        if vname == "rs201082887" or (role == "orientation" and trait != "ALT"):
            continue  # the MVP lead is an indel-like record in these files; orientation controls are ALT only
        key = None
        for cand in (f"{chrom}:{p37}:{other}:{allele}", f"{chrom}:{p37}:{allele}:{other}"):
            if cand in recs:
                if key is not None:
                    raise RuntimeError(f"Uganda {fname}: both allele orders present for {vname}")
                key = cand
        if key is None:
            raise RuntimeError(f"Uganda {fname}: no row for {vname} ({chrom}:{p37} {other}/{allele})")
        r = recs[key]
        first = key.split(":")[2]
        s = 1 if first == allele else -1   # reported beta is for the first allele
        def num(x):
            return float("nan") if x == "NA" else float(x)
        n_ug = int(float(r["no_uganda"]))
        af_first = num(r["af_uganda"])
        add("Uganda Genome Resource", "Uganda", trait, "SD", vname, allele, s * num(r["beta_uganda"]),
            num(r["se_uganda"]), num(r["pval_uganda"]), n=n_ug, eaf=af_first if s == 1 else 1 - af_first, note=key)
        for c in ("DCC", "DDS", "AADM"):
            if r.get(f"beta_{c}", "NA") == "NA":
                continue
            af_c = num(r[f"af_{c}"])
            add("Uganda Genome Resource", c, trait, "SD", vname, allele, s * num(r[f"beta_{c}"]), num(r[f"se_{c}"]),
                num(r[f"pval_{c}"]), n=int(float(r[f"no_{c}"])), eaf=(af_c if s == 1 else 1 - af_c), note=key)
        add("Uganda Genome Resource", "four African cohorts (fixed effect)", trait, "SD", vname, allele,
            s * num(r["beta_fe"]), num(r["se_fe"]), num(r["pval_fe"]), note=f"{key}; I2 {r['Isquare']}; Q p {r['pval_Q']}")

# Ensembl pairwise LD records and release, for numbers.json
API = DL / "api" / "ensembl"
ld_files = sorted(API.glob("ld_*.json"))
if not ld_files:
    raise SystemExit(f"no Ensembl LD records in {API}")
ld = {}
for f in ld_files:
    rec = json.loads(f.read_text())[0]
    ld[f"{rec['variation1']}|{rec['variation2']}|{rec['population_name'].split(':')[-1]}"] = dict(
        r2=float(rec["r2"]), d_prime=float(rec["d_prime"]))
ens = dict(ld=ld, release=json.loads((API / "info_data.json").read_text())["releases"][0])
(RES / "ensembl_ld.json").write_text(json.dumps(ens, indent=1, sort_keys=True) + "\n")

out = pd.DataFrame(rows).sort_values(["source", "cohort", "trait", "variant"]).reset_index(drop=True)
out.to_csv(RES / "lookups.tsv", sep="\t", index=False, float_format="%.6g")
print(f"wrote {RES / 'lookups.tsv'} ({len(out)} rows)")
