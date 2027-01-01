"""Single-variant lookups for the two TMEM174 missense variants and the control variants.

    python3 -I analysis/tmem174-urate/01_lookups.py

Inputs (region queries written by fetch_data.sh, GRCh38):
- FinnGen R12 GOUT_STRICT and M13_GOUT summary statistics (log odds ratios), and the endpoint manifest;
- FinnGen R12 Kanta serum urate (OMOP 3026493) and serum phosphate (OMOP 3003458), inverse-rank-normalised (SD units),
  and the Kanta summary table (sample sizes);
- UK Biobank exomes, Backman et al. 2021: serum urate (GCST90079045) and phosphate (GCST90079037), harmonised.
Variants: T123I (chr5:73173611 C>T, rs199655211), Y139N (chr5:73173658 T>A, rs540236234), the common urate locus
rs17632159 (chr5:73135655 G>C) and ABCG2 Q141K (rs2231142, chr4:88131171 G>T), and rs145842297 (chr5:73173472 G>A), a
second rare TMEM174 variant 139 bp from T123I. Effects are reported for a stated allele: T for T123I, A for Y139N,
G (urate-raising) for rs17632159, T for Q141K, and A for rs145842297.
Writes results/lookups.json and results/lookups.tsv.
"""
import json
import math
import sys
from pathlib import Path

import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "tmem174-urate"
DL = DATA / SLUG / "dl"
OUT = REPO / "analysis" / SLUG / "results"
OUT.mkdir(parents=True, exist_ok=True)

# name: (chrom, pos, ref, alt, allele reported, file prefix)
VAR = {
    "T123I": ("5", 73173611, "C", "T", "T", "locus"),
    "Y139N": ("5", 73173658, "T", "A", "A", "locus"),
    "rs17632159": ("5", 73135655, "G", "C", "G", "locus"),
    "ABCG2_Q141K": ("4", 88131171, "G", "T", "T", "abcg2"),
    "rs145842297": ("5", 73173472, "G", "A", "A", "locus"),
}


def read(path):
    df = pd.read_csv(path, sep="\t", dtype=str)
    df.columns = [c.lstrip("#") for c in df.columns]
    if len(df) == 0:
        raise SystemExit(f"ERROR: {path} has no rows")
    return df


def finngen_row(df, name):
    c, pos, ref, alt, rep, _ = VAR[name]
    hit = df[(df["chrom"] == c) & (df["pos"].astype(int) == pos)]
    if len(hit) == 0:
        return None
    hit = hit[(hit["ref"] == ref) & (hit["alt"] == alt)]
    if len(hit) != 1:
        raise SystemExit(f"ERROR: {name} has {len(hit)} rows with ref {ref} alt {alt}")
    r = hit.iloc[0]
    sign = 1 if rep == alt else -1
    b, se = sign * float(r["beta"]), float(r["sebeta"])
    af_alt = float(r["af_alt"])
    return {"allele": rep, "beta": b, "se": se, "p": float(r["pval"]),
            "af_allele": af_alt if sign == 1 else 1 - af_alt,
            "lo": b - 1.96 * se, "hi": b + 1.96 * se}


def backman_row(df, name):
    c, pos, ref, alt, rep, _ = VAR[name]
    hit = df[(df["chromosome"] == c) & (df["base_pair_location"].astype(int) == pos)]
    if len(hit) == 0:
        return None
    if len(hit) != 1 or {hit.iloc[0]["effect_allele"], hit.iloc[0]["other_allele"]} != {ref, alt}:
        raise SystemExit(f"ERROR: unexpected Backman row(s) for {name}: {hit.to_dict('records')}")
    r = hit.iloc[0]
    sign = 1 if r["effect_allele"] == rep else -1
    b, se = sign * float(r["beta"]), float(r["standard_error"])
    eaf = float(r["effect_allele_frequency"])
    return {"allele": rep, "beta": b, "se": se, "p": float(r["p_value"]), "af_allele": eaf if sign == 1 else 1 - eaf,
            "lo": b - 1.96 * se, "hi": b + 1.96 * se, "rsid": r["rsid"]}


man = pd.read_csv(DL / "finngen_r12" / "finngen_R12_manifest.tsv", sep="\t").set_index("phenocode")
kanta = pd.read_csv(DL / "finngen_r12" / "Kanta_labs_GWAS_results_v2_summary.txt", sep="\t")
kanta["OMOPID"] = kanta["OMOPID"].astype(str)
kanta = kanta.set_index("OMOPID")

sources = {}
for e in ("GOUT_STRICT", "M13_GOUT"):
    sources[f"finngen_{e}"] = ("finngen", e, {"cases": int(man.loc[e, "num_cases"]), "controls": int(man.loc[e, "num_controls"]),
                                              "label": man.loc[e, "phenotype"]})
for omop, lab in (("3026493", "urate"), ("3003458", "phosphate")):
    sources[f"kanta_{lab}"] = ("kanta", omop, {"n": int(kanta.loc[omop, "N_total"]), "label": kanta.loc[omop, "phenostring"]})
for g, lab in (("GCST90079045", "urate"), ("GCST90079037", "phosphate")):
    sources[f"ukb_{lab}"] = ("backman", g, {"label": f"UK Biobank exomes, serum {lab} ({g})"})

res, rows = {}, []
for key, (kind, ident, meta) in sources.items():
    res[key] = {"meta": meta, "variants": {}}
    for name, v in VAR.items():
        if kind == "backman":
            if v[5] != "locus":
                continue
            df = read(DL / "backman2021" / f"locus_{ident}.tsv")
            r = backman_row(df, name)
        else:
            stem = f"{v[5]}_{ident}" if kind == "finngen" else f"{v[5]}_kanta_{ident}"
            df = read(DL / "finngen_r12" / f"{stem}.tsv")
            r = finngen_row(df, name)
        if r is None:
            print(f"note: {name} absent from {key}")
            res[key]["variants"][name] = {"present": False}
            continue
        r["present"] = True
        r["p_one_sided_pos"] = float(stats.norm.sf(r["beta"] / r["se"]))
        if kind == "finngen":
            r.update({"OR": math.exp(r["beta"]), "OR_lo": math.exp(r["lo"]), "OR_hi": math.exp(r["hi"])})
        res[key]["variants"][name] = r
        rows.append({"source": key, "variant": name, **{k: r[k] for k in ("allele", "beta", "se", "p", "af_allele")}})

# Primary Kanta urate test of T123I (prediction beta > 0, one-sided alpha 0.05) and its power.
t = res["kanta_urate"]["variants"]["T123I"]
z = stats.norm.ppf(0.95)
res["kanta_urate"]["power_T123I"] = {f"{d:.2f}": float(stats.norm.cdf(d / t["se"] - z)) for d in (0.10, 0.20)}
p = res["kanta_phosphate"]["variants"]["T123I"]
res["kanta_phosphate"]["power_T123I"] = {f"{d:.2f}": float(stats.norm.cdf(d / p["se"] - z)) for d in (0.10, 0.20)}
# Smallest Y139N phosphate effect excluded by the 95% CI (two-sided).
y = res["ukb_phosphate"]["variants"]["Y139N"]
res["ukb_phosphate"]["Y139N_ci_max_abs"] = max(abs(y["lo"]), abs(y["hi"]))

json.dump(res, open(OUT / "lookups.json", "w"), indent=1)
pd.DataFrame(rows).to_csv(OUT / "lookups.tsv", sep="\t", index=False)
for r in rows:
    print(f"{r['source']:18s} {r['variant']:12s} {r['allele']} beta {r['beta']:+.4f} se {r['se']:.4f} p {r['p']:.3g} af {r['af_allele']:.3g}")
print("Kanta urate T123I power", res["kanta_urate"]["power_T123I"], "one-sided p", f"{t['p_one_sided_pos']:.3g}")
