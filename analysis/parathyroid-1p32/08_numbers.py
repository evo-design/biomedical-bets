#!/usr/bin/env python3
"""Collect every number shown on the page into numbers.json (values as computed; the page rounds them)."""
import json
import math
import re
import sys
from pathlib import Path

import pandas as pd

A = Path(__file__).resolve().parent
R = A / "results"
sys.path.insert(0, str(A))
from common import TARGETS  # noqa: E402

L = pd.read_csv(R / "lookups.tsv", sep="\t", dtype={"source": str})
S = json.load(open(R / "stats.json"))
C = json.load(open(R / "context.json"))
E = pd.read_csv(R / "encode_leads.tsv", sep="\t")
RL = pd.read_csv(R / "region_leads.tsv", sep="\t")
G = pd.read_csv(R / "genes_window.tsv", sep="\t")
CL = pd.read_csv(R / "pth_at_calcium_leads.tsv", sep="\t")


def row(cohort, anc, trait, var="rs112174050"):
    m = L[(L.cohort == cohort) & (L.ancestry == anc) & (L.trait == trait) & (L.variant == var)]
    if len(m) != 1:
        raise RuntimeError(f"{cohort}/{anc}/{trait}/{var}: {len(m)} rows")
    r = m.iloc[0]
    d = {"beta": r.beta, "se": r.se, "p": r.p, "lo95": r.beta - 1.96 * r.se, "hi95": r.beta + 1.96 * r.se}
    if not math.isnan(r.af):
        d["af"] = r.af
    if r.binary:
        d.update({"or": math.exp(r.beta), "or_lo95": math.exp(d["lo95"]), "or_hi95": math.exp(d["hi95"])})
    return d


def cases(acc):
    s = S["study_sizes"][acc]
    m = re.search(r"([\d,]+) [^,]*?cases", s)
    return int(m.group(1).replace(",", "")) if m else None


def total_n(acc):
    return sum(int(x.replace(",", "")) for x in re.findall(r"([\d,]+) [A-Za-z]", S["study_sizes"][acc]))


N = {}
lead, afr = "rs112174050", "rs78132596"
N["lead_pos38"] = TARGETS[lead]["pos38"]
N["afr_lead_distance_bp"] = TARGETS[afr]["pos38"] - TARGETS[lead]["pos38"]

# Disease.
N["hpt"] = {
    "finngen": row("FinnGen R12", "FIN", "hyperparathyroidism"),
    "finngen_parathyroid_disorders": row("FinnGen R12", "FIN", "disorders of the parathyroid gland"),
    "ukb_e21": row("Pan-UKBB", "EUR", "hyperparathyroidism (ICD-10 E21)"),
    "ukb_wgs_e21": row("UK Biobank genomes", "EUR", "hyperparathyroidism (ICD-10 E21)"),
    "mvp_eur": row("MVP", "EUR", "hyperparathyroidism (phecode 252.1)"),
    "mvp_afr": row("MVP", "AFR", "hyperparathyroidism (phecode 252.1)", afr),
    "mvp_afr_rs80219979": row("MVP", "AFR", "hyperparathyroidism (phecode 252.1)", "rs80219979"),
    "mvp_amr": row("MVP", "AMR", "hyperparathyroidism (phecode 252.1)", afr),
    "mvp_all": row("MVP", "ALL", "hyperparathyroidism (phecode 252.1)"),
    "mvp_all_afr_lead": row("MVP", "ALL", "hyperparathyroidism (phecode 252.1)", afr),
}
N["hpt_cases"] = {"mvp_eur": cases("GCST90475693"), "mvp_afr": cases("GCST90475692"), "mvp_eur_588_2": cases("GCST90476138"),
                  "mvp_afr_588_2": cases("GCST90476137"), "mvp_amr": cases("GCST90477331")}
N["renal_split"] = {"eur": S["mvp_eur_252_vs_588"], "afr": S["mvp_afr_252_vs_588"],
                    "afr_rs80219979": S["mvp_afr_tag2_252_vs_588"], "all": S["mvp_all_252_vs_588"]}
N["neoplasm"] = {"finngen": row("FinnGen R12", "FIN", "benign parathyroid neoplasm"),
                 "ukb_227_2": row("Pan-UKBB", "EUR", "benign parathyroid neoplasm (phecode 227.2)"),
                 "ukb_227_2_proxy": row("Pan-UKBB", "EUR", "benign parathyroid neoplasm (phecode 227.2)", "rs41287288")}

# Calcium.
N["calcium"] = {
    "ukb_eur": row("Pan-UKBB", "EUR", "calcium"),
    "mvp_eur": row("MVP", "EUR", "calcium"),
    "biovu": row("BioVU", "EUR", "calcium"),
    "mvp_afr": row("MVP", "AFR", "calcium", afr),
    "mvp_afr_rs80219979": row("MVP", "AFR", "calcium", "rs80219979"),
    "ukb_afr": row("Pan-UKBB", "AFR", "calcium", afr),
    "mvp_amr": row("MVP", "AMR", "calcium", afr),
}
N["calcium_n"] = {"mvp_eur": total_n("GCST90475176"), "mvp_afr": total_n("GCST90475175"), "mvp_amr": total_n("GCST90475174"),
                  "biovu": total_n("GCST90012622")}

# PTH and the rest of the biochemical pattern.
N["pth"] = {"ukb_olink": row("UK Biobank Olink", "EUR", "PTH (Olink)"), "interval": row("INTERVAL", "EUR", "PTH (SomaScan)"),
            "biovu": row("BioVU", "EUR", "PTH (clinical intact)"), "meta": S["pth_meta"], "controls": S["pth_controls"],
            "ukb_olink_proxy_rs41287288": row("UK Biobank Olink", "EUR", "PTH (Olink)", "rs41287288")}
N["pth"]["ukb_over_calcium"] = N["pth"]["ukb_olink"]["beta"] / N["calcium"]["ukb_eur"]["beta"]
N["pth_n"] = {"ukb_olink": total_n("GCST90470372"), "interval": total_n("GCST90242201"), "biovu": total_n("GCST90012708")}
N["phosphate"] = {"ukb": row("Pan-UKBB", "EUR", "phosphate"), "biovu": row("BioVU", "EUR", "phosphate"),
                  "mvp_afr_lead_ukb_afr": row("Pan-UKBB", "AFR", "phosphate", afr)}
N["other"] = {
    "albumin": row("Pan-UKBB", "EUR", "albumin"),
    "alp": row("Pan-UKBB", "EUR", "alkaline phosphatase"),
    "vitd": row("Pan-UKBB", "EUR", "25-hydroxyvitamin D"),
    "vitd_biovu": row("BioVU", "EUR", "25-hydroxyvitamin D"),
    "creatinine": row("Pan-UKBB", "EUR", "creatinine"),
    "cystatin_c": row("Pan-UKBB", "EUR", "cystatin C"),
    "ckd_ukb": row("Pan-UKBB", "EUR", "chronic kidney disease (phecode 585.3)"),
    "egfr_mvp": row("MVP", "EUR", "eGFR"),
    "egfr_mvp_afr": row("MVP", "AFR", "eGFR", afr),
    "ckd3_mvp": row("MVP", "EUR", "chronic kidney disease stage III (phecode 585.33)"),
    "ckd3_mvp_afr": row("MVP", "AFR", "chronic kidney disease stage III (phecode 585.33)", afr),
    "ckd_finngen": row("FinnGen R12", "FIN", "chronic kidney disease"),
    "renfail_finngen": row("FinnGen R12", "FIN", "renal failure"),
    "dialysis_finngen": row("FinnGen R12", "FIN", "dialysis"),
    "vitd_def_mvp": row("MVP", "EUR", "vitamin D deficiency (phecode 261.4)"),
    "stones_mvp": row("MVP", "EUR", "kidney calculus (phecode 594.1)"),
    "stones_ukb": row("Pan-UKBB", "EUR", "kidney or ureter stones (ICD-10 N20)"),
}
N["c1orf185_stop"] = {"ukb_calcium": row("Pan-UKBB", "EUR", "calcium", "rs184105748"),
                      "mvp_calcium": row("MVP", "EUR", "calcium", "rs184105748"),
                      "biovu_calcium": row("BioVU", "EUR", "calcium", "rs184105748"),
                      "ukb_e21": row("Pan-UKBB", "EUR", "hyperparathyroidism (ICD-10 E21)", "rs184105748"),
                      "ukb_wgs_e21": row("UK Biobank genomes", "EUR", "hyperparathyroidism (ICD-10 E21)", "rs184105748"),
                      "mvp_252_1": row("MVP", "EUR", "hyperparathyroidism (phecode 252.1)", "rs184105748")}

# Allele frequency of the lead.
N["af_lead"] = {"finngen": N["hpt"]["finngen"]["af"], "ukb_eur": N["calcium"]["ukb_eur"]["af"],
                "mvp_eur": N["calcium"]["mvp_eur"]["af"], "biovu": N["calcium"]["biovu"]["af"],
                "mvp_afr": row("MVP", "AFR", "calcium")["af"], "mvp_afr_rs78132596": N["calcium"]["mvp_afr"]["af"],
                "mvp_amr_rs78132596": N["calcium"]["mvp_amr"]["af"], "mvp_eur_rs78132596": row("MVP", "EUR", "calcium", afr)["af"]}

# Share of people carrying at least one copy (Hardy-Weinberg), and its reciprocal ("1 in n").
N["carriers"] = {k: {"frac": 1 - (1 - N["af_lead"][k]) ** 2, "one_in": 1 / (1 - (1 - N["af_lead"][k]) ** 2)}
                 for k in ("ukb_eur", "finngen", "mvp_eur")}

# Locus: regional leads, genes and distances, chromatin.
N["region_leads"] = {r.track: {"pos": int(r.pos), "mlogp": r.mlogp, "rsid": r.rsid} for r in RL.itertuples()}
N["region_leads"]["FinnGen hyperparathyroidism"]["p"] = 10 ** -N["region_leads"]["FinnGen hyperparathyroidism"]["mlogp"]
gd = {}
for g in G.itertuples():
    d = 0 if g.start <= N["lead_pos38"] <= g.end else min(abs(N["lead_pos38"] - g.start), abs(N["lead_pos38"] - g.end))
    gd[g.gene] = {"distance_kb": d / 1000, "start": int(g.start), "end": int(g.end)}
N["gene_distance"] = gd
enc = {}
for r in E.itertuples():
    key = f"{r.tissue}|{r.mark}|{r.donor}".rstrip("|")
    enc[key] = {"n_peaks": int(r.n_peaks), "genome_share": r.genome_share, "cdkn2c_promoter_peak": bool(r.cdkn2c_promoter_peak),
                "lead_in_peak": isinstance(r.rs112174050_peak, str) and r.rs112174050_peak != "",
                "afr_lead_in_peak": isinstance(r.rs78132596_peak, str) and r.rs78132596_peak != "",
                "lead_top_pct": None if math.isnan(r.rs112174050_top_pct) else r.rs112174050_top_pct,
                "afr_lead_top_pct": None if math.isnan(r.rs78132596_top_pct) else r.rs78132596_top_pct}
N["encode"] = enc
pt = E[E.tissue == "parathyroid adenoma"]
other = E[E.tissue != "parathyroid adenoma"]
N["encode_summary"] = {
    "parathyroid_files_with_both_leads": int(((pt.rs112174050_peak.fillna("") != "") & (pt.rs78132596_peak.fillna("") != "")).sum()),
    "parathyroid_files": int(len(pt)),
    "other_tissues": int(len(other)),
    "other_tissues_with_lead": int((other.rs112174050_peak.fillna("") != "").sum()),
    "other_tissues_with_cdkn2c_promoter": int(other.cdkn2c_promoter_peak.sum()),
    "h3k27ac_parathyroid_genome_share_min": float(pt[pt.mark == "H3K27ac"].genome_share.min()),
    "h3k27ac_parathyroid_genome_share_max": float(pt[pt.mark == "H3K27ac"].genome_share.max()),
    "other_genome_share_min": float(other.genome_share.min()),
    "other_genome_share_max": float(other.genome_share.max()),
    "h3k27ac_lead_top_pct": sorted(pt[pt.mark == "H3K27ac"].rs112174050_top_pct.tolist()),
}
N["hpa_parathyroid_ntpm"] = S["hpa_parathyroid_ntpm"]
N["hpa_c1orf185_top"] = S["hpa_c1orf185_top_tissue"]
gt = S["gtex_rows"]
N["gtex"] = {"lead_and_proxies_rows": sum(v for k, v in gt.items() if "109274968" not in k),
             "sort1_control_eqtl_rows": gt["singleTissueEqtl_chr1_109274968_G_T_b38"]}
# LD of the two proxies with the lead (Ensembl REST, 1000 Genomes phase 3; 00b_fetch_ld.py)
LD = pd.read_csv(R / "ld_proxies.tsv", sep="\t")
N["ld_proxies"] = {f"{r.proxy}_{r.population}": {"r2": float(r.r2), "d_prime": float(r.d_prime)} for r in LD.itertuples()}
N["ld_proxies_min_r2"] = float(LD.r2.min())

# Exploratory context.
N["pth_at_calcium_leads"] = C["pth_at_calcium_leads"]
N["finngen_phewas"] = C["finngen_phewas"]

json.dump(N, open(A / "numbers.json", "w"), indent=1, sort_keys=True)
print("numbers.json written")
