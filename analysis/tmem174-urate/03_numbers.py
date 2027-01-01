"""Merge results/*.json into numbers.json, with the derived values the web page shows.

    python3 -I analysis/tmem174-urate/03_numbers.py
"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import REPO  # noqa: E402

A = REPO / "analysis" / "tmem174-urate"
R = A / "results"
lk = json.load(open(R / "lookups.json"))
pub = json.load(open(R / "published.json"))

t_gout = lk["finngen_GOUT_STRICT"]["variants"]["T123I"]

# Allele check: the T123I allele read from FinnGen must be the base that the GWAS Catalog sulfate row (Yin et al.)
# reports as raising sulfate, and gnomAD must place that rsID at the FinnGen position (chr5:73173611 C>T).
t_allele = t_gout["allele"]
if lk["kanta_urate"]["variants"]["T123I"]["allele"] != t_allele:
    raise SystemExit("ERROR: T123I is oriented to different alleles in the FinnGen gout and Kanta urate rows")
yin = [a for a in pub["gwas_catalog"]["rs199655211"] if a["first_author"] == "Yin X"]
if len(yin) != 1:
    raise SystemExit(f"ERROR: expected one Yin et al. GWAS Catalog row for rs199655211, found {len(yin)}")
if yin[0]["effect_allele"] != [f"rs199655211-{t_allele}"] or not yin[0]["beta_value"] > 0:
    raise SystemExit(f"ERROR: GWAS Catalog sulfate row does not report T123I allele {t_allele} as an increase: {yin[0]}")
gt = pub["gnomad"]["T123I"]
if gt["variant_id"] != f"5-73173611-C-{t_allele}" or "rs199655211" not in gt["rsids"]:
    raise SystemExit(f"ERROR: gnomAD does not place rs199655211 at chr5:73173611 C>{t_allele}: {gt['variant_id']} {gt['rsids']}")
y_ur = lk["ukb_urate"]["variants"]["Y139N"]
gn = pub["gnomad"]
d = {
    # allele frequencies in percent
    "T123I_af_pct_finngen": 100 * t_gout["af_allele"],
    "Y139N_af_pct_ukb": 100 * y_ur["af_allele"],
    "T123I_af_pct_gnomad_fin": 100 * gn["T123I"]["exome_groups"]["fin"]["af"],
    "T123I_af_pct_gnomad_nfe": 100 * gn["T123I"]["exome_groups"]["nfe"]["af"],
    "Y139N_af_pct_gnomad_nfe": 100 * gn["Y139N"]["exome_groups"]["nfe"]["af"],
    "T123I_share_fin_pct": 100 * gn["T123I"]["exome_share_top_group"]["share"],
    "Y139N_share_nfe_pct": 100 * gn["Y139N"]["exome_share_top_group"]["share"],
    # ratio of the T123I urate effect to the ABCG2 Q141K urate effect in the same Kanta data
    "T123I_vs_Q141K_urate_ratio": lk["kanta_urate"]["variants"]["T123I"]["beta"] / lk["kanta_urate"]["variants"]["ABCG2_Q141K"]["beta"],
}
out = {"lookups": lk, "published": pub, "derived": d}
json.dump(out, open(A / "numbers.json", "w"), indent=1, sort_keys=True, default=str)
print(json.dumps(d, indent=1))
