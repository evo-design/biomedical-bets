"""FinnGen R12: associations of the ADAMTS5 haplotype with prolapse, hernia, Dupuytren's contracture and osteoarthritis,
oriented to the ADAMTS5-lowering allele; the regional picture within +/-1 Mb; a phenome-wide ranking of rs235929; and
an HMGCR positive control (LDL-lowering alleles and type 2 diabetes).

Input:  DATA/adamts5-connective-tissue/dl/finngen_r12/ (manifest, region_*.tsv, header.tsv, phewas_*.json),
        results/hap_orientation.tsv (from 02_gtex.py)
Output: results/finngen.json, results/finngen_assoc.tsv, results/finngen_region.tsv, results/finngen_phewas.tsv
"""
import csv
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
DL = DATA / "adamts5-connective-tissue" / "dl" / "finngen_r12"
GTEX = DATA / "adamts5-connective-tissue" / "dl" / "gtex_v8"
ENDPOINTS = ["N14_FEMGENPROL", "ABDOM_HERNIA", "K11_UMBHER", "K11_VENTHER", "K11_HERING", "K11_HERNIA", "K11_DIAHER",
             "M13_DUPUTRYEN", "M13_ARTHROSIS", "M13_ARTHROSIS_KNEE", "M13_ARTHTROSIS_COX",
             "M13_ARTHTROSIS_COX_PRIM_HIPSURG", "M13_ARTHROSIS_KNEE_PRIM_KNEESURG"]
REGION_FIG = ["N14_FEMGENPROL", "ABDOM_HERNIA", "M13_ARTHROSIS_KNEE", "M13_ARTHTROSIS_COX"]
HAP_LO, HAP_HI = 27_260_000, 27_275_000       # the block containing the six haplotype SNPs (27.264-27.271 Mb)
Z = 1.959963984540054


def read_region(path, cols):
    rows = []
    with open(path) as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) != len(cols):
                raise RuntimeError(f"{path}: {len(c)} columns, expected {len(cols)}")
            r = dict(zip(cols, c))
            r["pos"] = int(r["pos"])
            for k in ("pval", "mlogp", "beta", "sebeta", "af_alt"):
                r[k] = float(r[k])
            rows.append(r)
    if not rows:
        raise RuntimeError(f"{path} is empty")
    return rows


def lowering_effect(r, lowering):
    """log OR per ADAMTS5-lowering allele, given a FinnGen row (beta is per alternate allele)."""
    if lowering == r["alt"]:
        return r["beta"]
    if lowering == r["ref"]:
        return -r["beta"]
    raise RuntimeError(f"allele {lowering} not in {r['ref']}/{r['alt']} at {r['rsids']}")


def main():
    cols = open(DL / "header.tsv").readline().rstrip("\n").lstrip("#").split("\t")
    if cols[:4] != ["chrom", "pos", "ref", "alt"]:
        raise RuntimeError(f"unexpected FinnGen header {cols}")
    man = {}
    with open(DL / "finngen_R12_manifest.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            man[r["phenocode"]] = {"name": r["phenotype"], "category": r["category"], "n_case": int(r["num_cases"]),
                                   "n_control": int(r["num_controls"])}
    orient = {}
    with open(RES / "hap_orientation.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            orient[r["rsid"]] = r

    assoc, region, leads, per_snp = [], {}, {}, {}
    for e in ENDPOINTS:
        rows = read_region(DL / f"region_chr21_{e}.tsv", cols)
        by_rs = {r["rsids"]: r for r in rows}
        lead = min(rows, key=lambda r: (r["pval"], r["pos"]))
        leads[e] = {"rsid": lead["rsids"], "pos": lead["pos"], "p": lead["pval"], "in_hap_block": HAP_LO <= lead["pos"] <= HAP_HI,
                    "n_gw": sum(r["pval"] < 5e-8 for r in rows), "n_variants": len(rows)}
        per_snp[e] = {}
        for rs, o in orient.items():
            r = by_rs.get(rs)
            if r is None:
                raise RuntimeError(f"{rs} missing from FinnGen {e}")
            b = lowering_effect(r, o["lowering"])
            per_snp[e][rs] = {"logor_lowering": b, "se": r["sebeta"], "p": r["pval"], "beta_alt": r["beta"],
                              "alt": r["alt"], "pos": r["pos"]}
        r = by_rs["rs235929"]
        b = lowering_effect(r, orient["rs235929"]["lowering"])
        assoc.append({"endpoint": e, "name": man[e]["name"], "n_case": man[e]["n_case"], "n_control": man[e]["n_control"],
                      "logor": b, "se": r["sebeta"], "or": math.exp(b), "lo": math.exp(b - Z * r["sebeta"]),
                      "hi": math.exp(b + Z * r["sebeta"]), "p": r["pval"],
                      "af_lowering": 1 - r["af_alt"] if orient["rs235929"]["lowering"] == r["ref"] else r["af_alt"]})
        if e in REGION_FIG:
            region[e] = {x["pos"]: (x["rsids"], x["mlogp"]) for x in rows}

    with open(RES / "finngen_assoc.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["endpoint", "name", "n_case", "n_control", "logor_lowering", "se", "or_lowering", "ci_lo", "ci_hi",
                    "p", "af_lowering"])
        for a in assoc:
            w.writerow([a["endpoint"], a["name"], a["n_case"], a["n_control"], f"{a['logor']:.6g}", f"{a['se']:.6g}",
                        f"{a['or']:.6g}", f"{a['lo']:.6g}", f"{a['hi']:.6g}", f"{a['p']:.6g}", f"{a['af_lowering']:.6g}"])
    shared = sorted(set.intersection(*[set(v) for v in region.values()]))
    with open(RES / "finngen_region.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["pos", "rsid"] + [f"mlogp_{e}" for e in REGION_FIG])
        for p in shared:
            w.writerow([p, region[REGION_FIG[0]][p][0]] + [f"{region[e][p][1]:.4g}" for e in REGION_FIG])

    # checks against the values reported for specific SNPs (alternate allele of FinnGen = allele named)
    def alt_row(e, rs):
        return per_snp[e][rs]
    chk = {
        "rs237045G_FEMGENPROL": alt_row("N14_FEMGENPROL", "rs237045"),
        "rs235932A_ABDOM_HERNIA": alt_row("ABDOM_HERNIA", "rs235932"),
        "rs235932A_UMBHER": alt_row("K11_UMBHER", "rs235932"),
        "rs237045G_HIPOA_SURG": alt_row("M13_ARTHTROSIS_COX_PRIM_HIPSURG", "rs237045"),
    }
    # every haplotype SNP points the same way (lowering allele raises risk) for prolapse and abdominal wall hernia
    concord = {e: sum(per_snp[e][rs]["logor_lowering"] > 0 for rs in orient) for e in ENDPOINTS}

    # phenome-wide ranking of rs235929 (FinnGen browser API; P only for endpoints with P < 0.05)
    ph = json.load(open(DL / "phewas_21-27264365-G-C.json"))
    assert ph["variant"]["annotation"]["rsids"] == "rs235929" and ph["variant"]["alt"] == "C"
    res = ph["results"]
    tested = [r for r in res if r["pval"] is not None]
    tested.sort(key=lambda r: (r["pval"], r["phenocode"]))
    with open(RES / "finngen_phewas.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["rank", "phenocode", "phenostring", "category", "category_index", "n_case", "beta_C", "se", "p"])
        for i, r in enumerate(tested, 1):
            w.writerow([i, r["phenocode"], r["phenostring"], r["category"], r["category_index"], r["n_case"],
                        f"{r['beta']:.6g}", f"{r['sebeta']:.6g}", f"{r['pval']:.6g}"])
    gw = [r["phenocode"] for r in tested if r["pval"] < 5e-8]
    oa_codes = [c for c in ("M13_ARTHROSIS", "M13_ARTHROSIS_KNEE", "M13_ARTHTROSIS_COX", "M13_ARTHROSIS_KNEE_PRIM_KNEESURG",
                            "M13_ARTHTROSIS_COX_PRIM_HIPSURG")]

    # positive control: HMGCR LDL-lowering alleles (Swerdlow et al. 2015: rs17238484-G, rs12916-T) and T2D
    t2d = read_region(DL / "region_chr5_T2D.tsv", cols)
    pc = {}
    for rs, low in (("rs17238484", "G"), ("rs12916", "T")):
        m = [r for r in t2d if r["rsids"] == rs]
        if len(m) != 1:
            raise RuntimeError(f"{rs}: {len(m)} rows in FinnGen T2D region")
        r = m[0]
        b = lowering_effect(r, low)
        pc[rs] = {"ldl_lowering_allele": low, "logor": b, "se": r["sebeta"], "or": math.exp(b),
                  "lo": math.exp(b - Z * r["sebeta"]), "hi": math.exp(b + Z * r["sebeta"]), "p": r["pval"], "pos": r["pos"]}

    a = {x["endpoint"]: x for x in assoc}
    out = {
        "finngen_max_n": max(v["n_case"] + v["n_control"] for v in man.values()),
        "n_region_endpoints": len(ENDPOINTS),
        "hap_span_kb": round((max(v["pos"] for v in per_snp[ENDPOINTS[0]].values()) -
                              min(v["pos"] for v in per_snp[ENDPOINTS[0]].values())) / 1e3, 1),
        "finngen_n_endpoints_manifest": len(man),
        "assoc": {k: {kk: vv for kk, vv in v.items() if kk not in ("endpoint",)} for k, v in a.items()},
        "leads": leads, "haplotype_concordance_n_of_6": concord, "per_snp": per_snp, "checks": chk,
        "phewas_n_endpoints": len(res), "phewas_n_p05": len(tested),
        "phewas_n_categories": len({r["category_index"] for r in res}), "phewas_n_gw": len(gw), "phewas_gw": gw,
        "phewas_top10": [{"phenocode": r["phenocode"], "name": r["phenostring"], "p": r["pval"], "beta_C": r["beta"],
                          "category": r["category"]} for r in tested[:10]],
        "phewas_oa_p": {c: next((r["pval"] for r in tested if r["phenocode"] == c), None) for c in oa_codes},
        "phewas_next_after_gw": {"phenocode": tested[len(gw)]["phenocode"], "name": tested[len(gw)]["phenostring"],
                                 "p": tested[len(gw)]["pval"]},
        "t2d_n_case": man["T2D"]["n_case"], "t2d_n_control": man["T2D"]["n_control"],
        "hmgcr_t2d": pc,
        "femgenprol_case_fraction": man["N14_FEMGENPROL"]["n_case"] / (man["N14_FEMGENPROL"]["n_case"] +
                                                                      man["N14_FEMGENPROL"]["n_control"]),
    }
    # is the hip osteoarthritis lead in the window a significant GTEx v8 eQTL for ADAMTS5 or ADAMTS1?
    hip_pos = leads["M13_ARTHTROSIS_COX_PRIM_HIPSURG"]["pos"]
    for g in ("ADAMTS5", "ADAMTS1"):
        sig = json.load(open(GTEX / f"sig_{g}.json"))["data"]
        if not sig:
            raise SystemExit(f"empty GTEx significant-eQTL list for {g}")
        out[f"hip_lead_gtex_sig_rows_{g}"] = sum(1 for r in sig if r["pos"] == hip_pos)
    json.dump(out, open(RES / "finngen.json", "w"), indent=1, sort_keys=True)
    for x in assoc:
        print(f"{x['endpoint']:34s} n_case {x['n_case']:6d} OR {x['or']:.3f} ({x['lo']:.3f}-{x['hi']:.3f}) p {x['p']:.2e}")
    print(json.dumps({k: out[k] for k in ("leads", "haplotype_concordance_n_of_6", "checks", "phewas_n_endpoints",
                                         "phewas_n_p05", "phewas_gw", "phewas_next_after_gw", "phewas_oa_p", "hmgcr_t2d",
                                         "finngen_max_n")}, indent=1))


if __name__ == "__main__":
    main()
