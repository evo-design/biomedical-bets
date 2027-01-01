"""UK Biobank exomes (Genebass): COL9A3 truncating-variant burden and retinal detachment, with controls; Brock et al. 2026.

    python3 -I analysis/col9a3-retinal-detachment/03_ukb.py

For ICD-10 H33 (retinal detachments and breaks, first occurrence), Genebass reports gene-level SAIGE-GENE burden and
SKAT-O P values and, per variant, the allele frequency in cases and controls. Carrier counts are those frequencies
times twice the number of cases or controls (all carriers are heterozygous at these frequencies); the crude odds ratio
and its Woolf 95% interval come from the summed counts. Controls: the synonymous and missense masks of COL9A3 and the
pLoF mask of the paralog COL9A1. Robustness: the odds ratio after leaving out each case-carrier variant in turn.
The phenome-wide COL9A3 pLoF results give the strongest other associations. The published UK Biobank genome
collapsing table of Brock et al. 2026 (S3 Table, European ancestry) gives a second pipeline on overlapping people.
Writes results/ukb.json, results/ukb_case_variants.tsv and results/ukb_phewas_top.tsv.
"""
import json
import math
import sys
from pathlib import Path

import pandas as pd
from scipy.stats import fisher_exact

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "col9a3-retinal-detachment"
DL = DATA / SLUG / "dl"
GB = DL / "genebass"
OUT = REPO / "analysis" / SLUG / "results"
H33 = "icd_first_occurrence-131178-both_sexes--"
GENES = {"COL9A3": "ENSG00000092758", "COL9A1": "ENSG00000112280"}

phen = {p["analysis_id"]: p for p in json.load(open(GB / "phenotypes.json"))}
n1, n0 = float(phen[H33]["n_cases"]), float(phen[H33]["n_controls"])


def crude(a, c):
    """Crude odds ratio, Woolf 95% CI and one-sided Fisher P for a carriers among n1 cases and c among n0 controls."""
    b, d = n1 - a, n0 - c
    orr = a * d / (b * c)
    se = math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    fp = fisher_exact([[round(a), round(b)], [round(c), round(d)]], alternative="greater")[1]
    return orr, math.exp(math.log(orr) - 1.96 * se), math.exp(math.log(orr) + 1.96 * se), fp


res = {"n_cases": int(n1), "n_controls": int(n0), "description": phen[H33]["description"], "masks": {}}
case_var = None
for g, ens in GENES.items():
    ga = json.load(open(GB / f"gene_{ens}_analysis_{H33}.json"))
    va = pd.DataFrame(json.load(open(GB / f"gene_{ens}_variant-associations_{H33}.json")))
    va["car_cases"] = va["AF.Cases"] * 2 * n1
    va["car_ctrls"] = va["AF.Controls"] * 2 * n0
    for m in ga:
        if m["annotation"] not in ("pLoF", "synonymous", "missense|LC"):
            continue
        ids = set(m["marker_ids"])
        V = va[va.variant_id.isin(ids)]
        if len(V) != len(ids):
            print(f"WARNING {g} {m['annotation']}: {len(ids) - len(V)} mask variants missing from the variant table",
                  file=sys.stderr)
        a, c = V.car_cases.sum(), V.car_ctrls.sum()
        orr, lo, hi, fp = crude(a, c)
        key = f"{g}_{m['annotation'].replace('|', '_')}"
        res["masks"][key] = {"n_variants": len(ids), "carrier_cases": a, "carrier_controls": c,
                             "n_case_carrier_variants": int((V.car_cases >= 0.5).sum()),
                             "crude_OR": orr, "OR_lo": lo, "OR_hi": hi, "fisher_1s": fp,
                             "burden_p": m["Pvalue_Burden"], "skato_p": m["Pvalue"], "burden_beta": m["BETA_Burden"],
                             "pct_cases_carrying": 100 * a / n1, "pct_controls_carrying": 100 * c / n0}
        if key == "COL9A3_pLoF":
            case_var = V[V.car_cases >= 0.5].sort_values("variant_id").reset_index(drop=True)
            tot_a, tot_c = a, c
            # the Finnish stop-gained allele: is it among the COL9A3 variants Genebass reports for this phenotype?
            res["finnish_allele"] = {"variant_id": "20-62838758-C-T", "n_variants_reported": int(len(va)),
                                     "in_variant_table": bool((va.variant_id == "20-62838758-C-T").any()),
                                     "in_pLoF_mask": "20-62838758-C-T" in ids}
p = res["masks"]["COL9A3_pLoF"]
res["masks"]["COL9A3_pLoF"]["one_sided_burden_p"] = p["burden_p"] / 2 if p["burden_beta"] > 0 else 1 - p["burden_p"] / 2

# Leave each case-carrier variant out in turn.
loo = []
for _, r in case_var.iterrows():
    orr, lo, hi, fp = crude(tot_a - r.car_cases, tot_c - r.car_ctrls)
    loo.append({"variant_id": r.variant_id, "car_cases": r.car_cases, "car_ctrls": r.car_ctrls, "AC": r.AC,
                "loo_OR": orr, "loo_lo": lo, "loo_hi": hi, "loo_fisher_1s": fp})
LOO = pd.DataFrame(loo)
LOO["pos"] = LOO.variant_id.str.split("-").str[1].astype(int)
LOO.sort_values("pos").to_csv(OUT / "ukb_case_variants.tsv", sep="\t", index=False, float_format="%.6g")
top = LOO.sort_values(["car_cases", "variant_id"], ascending=[False, True]).iloc[0]
res["loo"] = {"min_OR": float(LOO.loo_OR.min()), "max_OR": float(LOO.loo_OR.max()),
              "max_fisher_1s": float(LOO.loo_fisher_1s.max()), "top_variant": top.variant_id,
              "top_variant_cases": float(top.car_cases), "drop_top_OR": float(top.loo_OR),
              "drop_top_fisher_1s": float(top.loo_fisher_1s)}

qc = {m["annotation"]: m for m in json.load(open(GB / "col9a3_gene_analysis_qc.json"))}
res["qc_pLoF"] = {"CAF": qc["pLoF"]["CAF"], "keep_gene_burden": qc["pLoF"]["keep_gene_burden"],
                  "keep_gene_skato": qc["pLoF"]["keep_gene_skato"],
                  "lambda_gc_burden": qc["pLoF"]["annotation_lambda_gc_burden"]}
res["carriers_est_caf"] = 2 * qc["pLoF"]["CAF"] * (n1 + n0)

# Canonical COL9A3 transcript (Ensembl, GRCh38) and the VEP annotation of the Finnish stop-gained allele, for the
# gene model in the figure and the position of the stop.
ENS = GB.parent / "ensembl"
vep = json.load(open(ENS / "vep_chr20_62838758_C_T.json"))
tc = [t for t in vep[0]["transcript_consequences"]
      if t.get("gene_symbol") == "COL9A3" and t.get("canonical") and "stop_gained" in t["consequence_terms"]]
if len(tc) != 1:
    raise SystemExit(f"ERROR: expected one canonical COL9A3 stop_gained consequence, found {len(tc)}")
tc = tc[0]
tx = json.load(open(ENS / "col9a3_canonical_transcript.json"))
if tx["id"] != tc["transcript_id"] or tx["strand"] != 1:
    raise SystemExit("ERROR: transcript record does not match the VEP canonical transcript, or is not on the plus strand")
t0, t1 = tx["Translation"]["start"], tx["Translation"]["end"]
cds = [[max(e["start"], t0), min(e["end"], t1)] for e in sorted(tx["Exon"], key=lambda e: e["start"])
       if e["end"] >= t0 and e["start"] <= t1]
json.dump({"symbol": "COL9A3", "chrom": 20, "transcript": tx["id"], "mane_select": tc.get("mane_select"),
           "start": tx["start"], "stop": tx["end"], "strand": "+", "cds": cds,
           "stop_variant": {"hgvsc": tc["hgvsc"].split(":")[1], "hgvsp": tc["hgvsp"].split(":")[1],
                            "protein_start": tc["protein_start"], "cds_start": tc["cds_start"], "exon": tc["exon"]}},
          open(OUT / "col9a3_gene.json", "w"), indent=1)

# Phenome-wide COL9A3 pLoF results.
pwj = json.load(open(GB / "col9a3_phewas_pLoF.json"))
pw = pwj["phewas"]
rows = []
for r in pw:
    if r["Pvalue_Burden"] is None:
        continue
    aid = f"{r['trait_type']}-{r['phenocode']}-{r['pheno_sex']}-{r['coding']}-{r['modifier']}"
    ph = phen.get(aid, {})
    rows.append({"analysis_id": aid, "description": ph.get("description"), "coding": ph.get("coding_description"),
                 "n_cases": ph.get("n_cases"), "burden_p": r["Pvalue_Burden"], "skato_p": r["Pvalue"],
                 "burden_beta": r["BETA_Burden"]})
P = pd.DataFrame(rows).sort_values(["burden_p", "analysis_id"]).reset_index(drop=True)
P = P.astype(object).where(P.notna(), None)  # missing coding descriptions are written as null, not NaN
P.head(25).to_csv(OUT / "ukb_phewas_top.tsv", sep="\t", index=False, float_format="%.6g")
res["phewas_n_tests"] = int(len(P))
res["phewas_top"] = P.head(8).to_dict("records")
want = {"categorical-20004-both_sexes-1437-": "vitrectomy", "categorical-20002-both_sexes-1281-": "rd_selfreport",
        "categorical-41200-both_sexes-C751-": "lens_prosthesis", H33: "h33"}
res["phewas_rank"] = {}
for aid, k in want.items():
    s = P[P.analysis_id == aid]
    if s.empty:
        print(f"WARNING: {aid} absent from the COL9A3 phenome-wide results", file=sys.stderr)
        continue
    res["phewas_rank"][k] = {"rank": int(s.index[0]) + 1, "burden_p": float(s.burden_p.iloc[0]),
                             "description": s.description.iloc[0], "coding": s.coding.iloc[0],
                             "n_cases": s.n_cases.iloc[0]}

# Brock et al. 2026, S3 Table (UK Biobank genomes, European-ancestry collapsing analysis).
B = pd.read_excel(DL / "brock2026" / "journal.pgen.1012027.s008.xlsx", header=0)
b = B[(B.Gene == "COL9A3") & (B.model == "ptv")]
if len(b) != 1:
    raise SystemExit(f"ERROR: expected one COL9A3 ptv row in Brock S3 Table, found {len(b)}")
b = b.iloc[0]
res["brock"] = {"cases_qual": int(b.QualCase), "cases_noqual": int(b.NoQualCase), "ctrl_qual": int(b.QualCtrl),
                "ctrl_noqual": int(b.NoQualCtrl), "OR": float(b.oddsRatio), "OR_lo": float(b.oddsLCI),
                "OR_hi": float(b.oddsUCI), "p": float(b.pValue), "phenotype": b.Phenotype,
                "n_cases": int(b.QualCase + b.NoQualCase), "n_controls": int(b.QualCtrl + b.NoQualCtrl),
                "rank_in_table": int(B.index[(B.Gene == "COL9A3") & (B.model == "ptv")][0]) + 1, "n_rows": int(len(B)),
                "genes_in_table": sorted(B.Gene.unique().tolist())}
res["brock"]["fisher_p"] = fisher_exact([[res["brock"]["cases_qual"], res["brock"]["cases_noqual"]],
                                         [res["brock"]["ctrl_qual"], res["brock"]["ctrl_noqual"]]])[1]
json.dump(res, open(OUT / "ukb.json", "w"), indent=1, sort_keys=True, default=str)
print(json.dumps({k: v for k, v in res.items() if k not in ("phewas_top",)}, indent=1, default=str))
