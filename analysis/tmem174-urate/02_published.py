"""Published rows, allele frequencies, variant annotation and gene-level UK Biobank results for TMEM174.

    python3 -I analysis/tmem174-urate/02_published.py

Inputs (cached API responses written by 00_fetch_api.py):
- GWAS Catalog v2 associations of rs199655211 (T123I), rs540236234 (Y139N) and rs662962;
- gnomAD release 4 allele counts by genetic ancestry group for T123I and Y139N;
- Ensembl VEP annotations of both variants, the canonical TMEM174 transcript, and TMEM171 coordinates;
- Genebass phenome-wide TMEM174 burden results (pLoF and missense|LC masks) and the phenotype list.
Writes results/published.json and results/gnomad_af.tsv.
"""
import gzip
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "tmem174-urate"
DL = DATA / SLUG / "dl"
OUT = REPO / "analysis" / SLUG / "results"


def load(path):
    b = Path(path).read_bytes()
    return json.loads(gzip.decompress(b) if b[:2] == b"\x1f\x8b" else b)


res = {}

# GWAS Catalog rows.
gc = {}
for rs in ("rs199655211", "rs540236234", "rs662962"):
    rows = load(DL / "gwas_catalog" / f"{rs}.json").get("_embedded", {}).get("associations", [])
    if not rows:
        raise SystemExit(f"ERROR: no GWAS Catalog association for {rs}")
    gc[rs] = [{"p": a["p_value"], "beta": a.get("beta"), "ci_lower": a.get("ci_lower"), "ci_upper": a.get("ci_upper"),
               "effect_allele": a["snp_effect_allele"], "trait": a["reported_trait"], "accession": a["accession_id"],
               "pubmed": a["pubmed_id"], "first_author": a["first_author"], "risk_frequency": a.get("risk_frequency")}
              for a in rows]
    for a in gc[rs]:
        a["beta_value"] = float(a["beta"].split()[0]) * (-1 if "decrease" in a["beta"] else 1) if a["beta"] else None
res["gwas_catalog"] = gc

# gnomAD allele frequencies (exomes and genomes) by genetic ancestry group.
LAB = {"afr": "African", "amr": "Admixed American", "asj": "Ashkenazi Jewish", "eas": "East Asian", "fin": "Finnish",
       "mid": "Middle Eastern", "nfe": "Non-Finnish European", "sas": "South Asian", "remaining": "Remaining",
       "ami": "Amish"}
af_rows, gn = [], {}
for name in ("T123I", "Y139N"):
    v = load(DL / "gnomad" / f"{name}.json")["data"]["variant"]
    if v is None:
        raise SystemExit(f"ERROR: gnomAD returned no record for {name}")
    gn[name] = {"variant_id": v["variant_id"], "rsids": v["rsids"]}
    for kind in ("exome", "genome"):
        d = v[kind]
        if d is None:
            print(f"WARNING: gnomAD has no {kind} record for {name}")
            continue
        gn[name][kind] = {"ac": d["ac"], "an": d["an"], "af": d["ac"] / d["an"]}
        for p in d["populations"]:
            if p["id"] in LAB and p["an"] > 0:
                af_rows.append({"variant": name, "data": kind, "group": p["id"], "label": LAB[p["id"]],
                                "ac": p["ac"], "an": p["an"], "af": p["ac"] / p["an"]})
af = pd.DataFrame(af_rows)
af.to_csv(OUT / "gnomad_af.tsv", sep="\t", index=False)
for name in ("T123I", "Y139N"):
    ex = af[(af.variant == name) & (af.data == "exome")].set_index("group")
    gn[name]["exome_groups"] = {g: {"ac": int(r.ac), "an": int(r.an), "af": float(r.af)} for g, r in ex.iterrows()}
    nonzero = ex[ex.ac > 0]
    gn[name]["exome_share_top_group"] = {"group": nonzero.ac.idxmax(), "share": float(nonzero.ac.max() / ex.ac.sum())}
res["gnomad"] = gn

# Variant annotation and gene coordinates.
ann = {}
for name in ("T123I", "Y139N"):
    tc = [t for t in load(DL / "ensembl" / f"vep_{name}.json")[0]["transcript_consequences"]
          if t.get("gene_symbol") == "TMEM174" and t.get("canonical")]
    if len(tc) != 1 or "missense_variant" not in tc[0]["consequence_terms"]:
        raise SystemExit(f"ERROR: expected one canonical TMEM174 missense consequence for {name}")
    t = tc[0]
    ann[name] = {"hgvsp": t["hgvsp"].split(":")[1], "protein_start": t["protein_start"], "exon": t["exon"],
                 "transcript": t["transcript_id"], "mane_select": t.get("mane_select"),
                 "sift": t.get("sift_prediction"), "polyphen": t.get("polyphen_prediction")}
    expected = {"T123I": "p.Thr123Ile", "Y139N": "p.Tyr139Asn"}[name]
    if ann[name]["hgvsp"] != expected:
        raise SystemExit(f"ERROR: VEP gives {ann[name]['hgvsp']} for {name}")
tx = load(DL / "ensembl" / "tmem174_canonical_transcript.json")
g171 = load(DL / "ensembl" / "tmem171_gene.json")
res["annotation"] = ann
res["genes"] = {"TMEM174": {"start": tx["start"], "end": tx["end"], "strand": tx["strand"],
                            "exons": sorted([e["start"], e["end"]] for e in tx["Exon"]),
                            "cds": [tx["Translation"]["start"], tx["Translation"]["end"]],
                            "protein_length": tx["Translation"]["length"]},
                "TMEM171": {"start": g171["start"], "end": g171["end"], "strand": g171["strand"]}}

# Genebass gene-level results for urate, phosphate and gout.
ph = load(DL / "genebass" / "phenotypes.json")


def key(x):
    return (x["trait_type"], str(x["phenocode"]), x["pheno_sex"], str(x.get("coding") or ""), str(x.get("modifier") or ""))


want = {}
for p in ph:
    desc = f"{p.get('description') or ''} {p.get('coding_description') or ''}".lower()
    if p["pheno_sex"] != "both_sexes":
        continue
    if (str(p["phenocode"]) in ("30880", "30810") and p["trait_type"] == "continuous") or "gout" in desc:
        want[key(p)] = {"description": p.get("description"), "coding_description": p.get("coding_description"),
                        "n_cases": p.get("n_cases"), "phenocode": str(p["phenocode"]), "trait_type": p["trait_type"]}
if len(want) < 4:
    raise SystemExit(f"ERROR: expected urate, phosphate and two gout phenotypes in Genebass, found {list(want)}")
gb = {}
for tag in ("pLoF", "missenseLC"):
    d = load(DL / "genebass" / f"tmem174_phewas_{tag}.json")
    for x in d["phewas"]:
        k = key(x)
        if k in want:
            name = {"30880": "urate", "30810": "phosphate", "131858": "gout_icd", "20002": "gout_selfreport"}.get(want[k]["phenocode"])
            if name is None:
                print(f"WARNING: unmapped Genebass gout phenotype {k}; skipped")
                continue
            if name in ("urate", "phosphate") and x.get("modifier") not in ("irnt", None, ""):
                continue
            gb.setdefault(name, {"meta": want[k]})[tag] = {"p_burden": x["Pvalue_Burden"], "p_skat": x["Pvalue_SKAT"],
                                                           "p_skato": x["Pvalue"], "beta_burden": x["BETA_Burden"],
                                                           "n_variants": x["total_variants"]}
for name in ("urate", "phosphate", "gout_icd", "gout_selfreport"):
    if name not in gb or "pLoF" not in gb[name] or "missenseLC" not in gb[name]:
        raise SystemExit(f"ERROR: Genebass results missing for {name}")
res["genebass"] = gb

json.dump(res, open(OUT / "published.json", "w"), indent=1, default=str)
print(json.dumps({"gwas_catalog": {k: [(a["p"], a["beta"], a["first_author"]) for a in v] for k, v in gc.items()},
                  "gnomad_top": {k: v["exome_share_top_group"] for k, v in gn.items()},
                  "genebass": {k: {t: (v[t]["p_burden"], v[t]["p_skato"], v[t]["n_variants"]) for t in ("pLoF", "missenseLC")}
                               for k, v in gb.items()}}, indent=1))
