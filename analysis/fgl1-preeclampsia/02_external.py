"""The two FGL1 alleles outside FinnGen: frequencies by ancestry (gnomAD v4.1), linkage disequilibrium in Finns
(1000 Genomes, Ensembl), the FGL1 gene-burden results in UK Biobank exomes (Genebass), and pre-eclampsia in BioBank
Japan (pheweb.jp).

    python3 -I analysis/fgl1-preeclampsia/02_external.py

Writes results/external.json, results/gnomad_af.tsv, results/genebass_fgl1_pregnancy.tsv and results/genes_window.tsv.
"""
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "fgl1-preeclampsia"
DL = DATA / SLUG / "dl"
OUT = REPO / "analysis" / SLUG / "results"
GROUPS = ["fin", "nfe", "eas", "sas", "amr", "afr", "asj", "mid", "remaining"]
res = {}

# gnomAD v4.1: exome + genome allele counts by genetic ancestry group
rows = []
for tag, v in (("frameshift", "8-17868961-A-AT"), ("missense", "8-17868560-C-A")):
    d = json.loads((DL / f"gnomad/{v}.json").read_text())["data"]["variant"]
    if d is None:
        raise SystemExit(f"ERROR: gnomAD returned no record for {v}")
    can = [t for t in d["transcript_consequences"] if t["gene_symbol"] == "FGL1" and t["is_canonical"]]
    if len(can) != 1:
        raise SystemExit(f"ERROR: expected one canonical FGL1 consequence for {v}")
    tot = {"ac": 0, "an": 0, "hom": 0}
    by = {g: {"ac": 0, "an": 0, "hom": 0} for g in GROUPS}
    for part in ("exome", "genome"):
        x = d[part]
        tot["ac"] += x["ac"]; tot["an"] += x["an"]; tot["hom"] += x["homozygote_count"]
        for p in x["populations"]:
            if p["id"] in by:
                by[p["id"]]["ac"] += p["ac"]; by[p["id"]]["an"] += p["an"]; by[p["id"]]["hom"] += p["homozygote_count"]
    res[tag] = {"variant": v, "rsid": d["rsids"][0], "transcript": can[0]["transcript_id"], "hgvsc": can[0]["hgvsc"],
                "hgvsp": can[0]["hgvsp"], "consequence": can[0]["major_consequence"], "lof": can[0]["lof"],
                "af_all": tot["ac"] / tot["an"], "hom_all": tot["hom"],
                "hom_exome": d["exome"]["homozygote_count"], "hom_genome": d["genome"]["homozygote_count"],
                "af": {g: by[g]["ac"] / by[g]["an"] for g in GROUPS if by[g]["an"] > 0},
                "an": {g: by[g]["an"] for g in GROUPS}}
    for g in GROUPS:
        rows.append({"variant": tag, "group": g, "ac": by[g]["ac"], "an": by[g]["an"], "hom": by[g]["hom"],
                     "af": by[g]["ac"] / by[g]["an"] if by[g]["an"] else float("nan")})
pd.DataFrame(rows).to_csv(OUT / "gnomad_af.tsv", sep="\t", index=False, float_format="%.6g")
fs, ms = res["frameshift"], res["missense"]
res["fin_over_nfe_frameshift"] = fs["af"]["fin"] / fs["af"]["nfe"]
res["fin_over_all_frameshift"] = fs["af"]["fin"] / fs["af_all"]
res["fin_over_nfe_missense"] = ms["af"]["fin"] / ms["af"]["nfe"]
# Largest r2 that the two allele frequencies allow in Finns (both alleles on one haplotype background).
p1, p2 = sorted([fs["af"]["fin"], ms["af"]["fin"]], reverse=True)
res["max_r2_given_fin_af"] = (p2 * (1 - p1)) / (p1 * (1 - p2))

# Ensembl LD (1000 Genomes phase 3 FIN)
pair_ms = json.loads((DL / "ensembl_ld/pair_rs201941547_rs2653414_FIN.json").read_text())
pair_px = json.loads((DL / "ensembl_ld/pair_rs201941547_rs80085789_FIN.json").read_text())
win_fs = json.loads((DL / "ensembl_ld/window_rs201941547_FIN.json").read_text())
win_ms = json.loads((DL / "ensembl_ld/window_rs2653414_FIN.json").read_text())
if not win_fs or not win_ms or not pair_px:
    raise SystemExit("ERROR: an Ensembl LD query returned nothing where results were expected")
in_win = [x for x in win_fs if "rs2653414" in (x["variation1"], x["variation2"])]
res["ld"] = {"fs_ms_pair_reported": bool(pair_ms), "fs_ms_r2": float(pair_ms[0]["r2"]) if pair_ms else None,
             "fs_ms_in_window": bool(in_win), "fs_proxy_r2": float(pair_px[0]["r2"]),
             "fs_proxy_dprime": float(pair_px[0]["d_prime"]), "n_window_fs": len(win_fs), "n_window_ms": len(win_ms),
             "reporting_threshold_r2": 0.05}

# Genebass: FGL1 burden results for pregnancy hypertension codes, and the phenome-wide spread of P values
ph = json.loads((DL / "genebass/phenotypes.json").read_text())
key = lambda r: (r["trait_type"], r["phenocode"], r["pheno_sex"], r["coding"], r["modifier"])  # noqa: E731
P = {key(r): r for r in ph}
gb = {}
rows = []
for tag in ("pLoF", "missense_LC", "synonymous"):
    g = json.loads((DL / f"genebass/fgl1_phewas_{tag}.json").read_text())["phewas"]
    if not g:
        raise SystemExit(f"ERROR: empty Genebass phewas for {tag}")
    ps = [r["Pvalue_Burden"] for r in g if r.get("Pvalue_Burden") is not None]
    gb[tag] = {"n_phenotypes": len(ps), "n_p01": int(sum(p < 0.01 for p in ps)), "min_p": min(ps),
               "n_variants": int(g[0]["total_variants"])}
    gb[tag]["frac_p01"] = gb[tag]["n_p01"] / gb[tag]["n_phenotypes"]
    for r in g:
        m = P[key(r)]
        desc = m.get("description") or ""
        if r["trait_type"] == "icd_first_occurrence" and any(f"Date {c} first" in desc for c in ("O13", "O14", "O16", "O99")):
            code = desc.split()[1]
            rows.append({"burden_set": tag, "icd10": code, "description": desc, "n_cases": int(m["n_cases"]),
                         "beta_burden": float(r["BETA_Burden"]), "p_burden": float(r["Pvalue_Burden"])})
            gb[tag][code] = {"beta": float(r["BETA_Burden"]), "p": float(r["Pvalue_Burden"]), "cases": int(m["n_cases"])}
pd.DataFrame(rows).sort_values(["burden_set", "icd10"]).to_csv(OUT / "genebass_fgl1_pregnancy.tsv", sep="\t", index=False,
                                                               float_format="%.6g")
res["genebass"] = gb

# BioBank Japan (pheweb.jp, GRCh37): pre-eclampsia
bbj = {}
for tag, v in (("frameshift", "8-17726470-A-AT"), ("missense", "8-17726069-C-A")):
    d = json.loads((DL / f"bbj_pheweb/variant_{v}.json").read_text())
    want = {"frameshift": "rs201941547", "missense": "rs2653414"}[tag]
    if want not in str(d.get("rsids")):
        raise SystemExit(f"ERROR: pheweb.jp record {v} is not {want}")
    s = [r for r in d["phenos"] if r["phenocode"] == "PreEclampsia"]
    if len(s) != 1:
        raise SystemExit(f"ERROR: no BBJ pre-eclampsia row for {v}")
    r = s[0]
    bbj[tag] = {"beta": r["beta"], "se": r["sebeta"], "p": r["pval"], "af": r["af"], "cases": r["num_cases"],
                "controls": r["num_controls"]}
res["bbj"] = bbj

# UniProt Q08830: length, fibrinogen C-terminal domain, and signal peptide (used by 03_numbers.py)
up = json.loads((DL / "uniprot/Q08830.json").read_text())
dom = [f for f in up["features"] if f["type"] == "Domain"][0]
sig = [f for f in up["features"] if f["type"] == "Signal"][0]
res["uniprot"] = {"length": up["sequence"]["length"],
                  "domain_start": dom["location"]["start"]["value"], "domain_end": dom["location"]["end"]["value"],
                  "signal_start": sig["location"]["start"]["value"], "signal_end": sig["location"]["end"]["value"]}
# Ensembl genes in the plotted window (gene track of Fig. 1B)
genes = json.loads((DL / "ensembl/genes_chr8_17.37-18.37Mb.json").read_text())
pd.DataFrame([{"external_name": g["external_name"], "start": g["start"], "end": g["end"]} for g in genes
              if g.get("external_name")]).sort_values("start").to_csv(OUT / "genes_window.tsv", sep="\t", index=False)

json.dump(res, open(OUT / "external.json", "w"), indent=1, sort_keys=True)
print(json.dumps(res, indent=1))
