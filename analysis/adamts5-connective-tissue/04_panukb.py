"""Pan-UK Biobank (European-ancestry analysis): rs235929 and hernia, prolapse, Dupuytren's contracture and
osteoarthritis, oriented to the ADAMTS5-lowering allele, and the HMGCR positive control for type 2 diabetes.

UK Biobank does not overlap FinnGen, so the hernia results replicate FinnGen independently. UK Biobank was part of the
published prolapse and Dupuytren meta-analyses, so those two are reported as overlapping.

Input:  DATA/adamts5-connective-tissue/dl/panukb/ (phenotype_manifest.tsv.bgz, region_*.tsv, header_*.tsv),
        results/hap_orientation.tsv
Output: results/panukb.json, results/panukb_assoc.tsv
"""
import csv
import gzip
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
DL = DATA / "adamts5-connective-tissue" / "dl" / "panukb"
Z = 1.959963984540054
PHENOS = [("icd10-K42-both_sexes", "icd10", "K42", "Umbilical hernia", "primary"),
          ("icd10-K43-both_sexes", "icd10", "K43", "Ventral hernia", "primary"),
          ("icd10-K40-both_sexes", "icd10", "K40", "Inguinal hernia", "secondary"),
          ("phecode-550-both_sexes", "phecode", "550", "Abdominal hernia (phecode)", "secondary"),
          ("icd10-N81-both_sexes", "icd10", "N81", "Female genital prolapse", "overlapping"),
          ("phecode-728.71-both_sexes", "phecode", "728.71", "Dupuytren's disease (phecode)", "overlapping"),
          ("phecode-740-both_sexes", "phecode", "740", "Osteoarthrosis (phecode)", "contrast")]
RS235929_B37 = ("21", 28636684, "G", "C")          # GRCh37; GTEx/FinnGen GRCh38 21:27,264,365 G>C
HMGCR_B37 = {"rs17238484": ("5", 74648496, "G"), "rs12916": ("5", 74656539, "T")}   # LDL-lowering alleles


def manifest():
    out = {}
    with gzip.open(DL / "phenotype_manifest.tsv.bgz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            out[(r["trait_type"], r["phenocode"], r["pheno_sex"])] = r
    return out


def find(path, header, chrom, pos):
    cols = open(header).readline().rstrip("\n").split("\t")
    hits = []
    with open(path) as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if len(c) != len(cols):
                raise RuntimeError(f"{path}: {len(c)} columns, header has {len(cols)}")
            r = dict(zip(cols, c))
            if r["chr"] == chrom and int(r["pos"]) == pos:
                hits.append(r)
    return hits


def eur(r):
    for k in ("beta_EUR", "se_EUR", "neglog10_pval_EUR"):
        if r.get(k) in (None, "", "NA"):
            raise RuntimeError(f"missing {k}")
    return float(r["beta_EUR"]), float(r["se_EUR"]), 10 ** (-float(r["neglog10_pval_EUR"]))


def main():
    man = manifest()
    orient = {r["rsid"]: r for r in csv.DictReader(open(RES / "hap_orientation.tsv"), delimiter="\t")}
    low = orient["rs235929"]["lowering"]
    assoc = []
    for fn, ttype, code, name, role in PHENOS:
        m = man[(ttype, code, "both_sexes")]
        hits = find(DL / f"region_chr21_{fn}.tsv", DL / f"header_{fn}.tsv", RS235929_B37[0], RS235929_B37[1])
        hits = [h for h in hits if (h["ref"], h["alt"]) == RS235929_B37[2:]]
        if len(hits) != 1:
            raise RuntimeError(f"{fn}: {len(hits)} rows for rs235929")
        b, se, p = eur(hits[0])
        bl = b if low == hits[0]["alt"] else -b
        assoc.append({"pheno": fn, "code": code, "name": name, "role": role, "n_case": int(m["n_cases_EUR"]),
                      "n_control": int(m["n_controls_EUR"]), "logor": bl, "se": se, "or": math.exp(bl),
                      "lo": math.exp(bl - Z * se), "hi": math.exp(bl + Z * se), "p": p,
                      "af_alt_controls": float(hits[0]["af_controls_EUR"])})
    pc = {}
    t2d_m = man[("phecode", "250.2", "both_sexes")]
    for rs, (ch, pos, ldl_low) in HMGCR_B37.items():
        hits = find(DL / "region_chr5_phecode-250.2-both_sexes.tsv", DL / "header_phecode-250.2-both_sexes.tsv", ch, pos)
        hits = [h for h in hits if ldl_low in (h["ref"], h["alt"])]
        if len(hits) != 1:
            raise RuntimeError(f"{rs}: {len(hits)} rows in Pan-UKB T2D")
        b, se, p = eur(hits[0])
        bl = b if ldl_low == hits[0]["alt"] else -b
        pc[rs] = {"ldl_lowering_allele": ldl_low, "ref": hits[0]["ref"], "alt": hits[0]["alt"], "logor": bl, "se": se,
                  "or": math.exp(bl), "lo": math.exp(bl - Z * se), "hi": math.exp(bl + Z * se), "p": p}
    with open(RES / "panukb_assoc.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["pheno", "name", "role", "n_case_EUR", "n_control_EUR", "logor_lowering", "se", "or_lowering",
                    "ci_lo", "ci_hi", "p"])
        for a in assoc:
            w.writerow([a["pheno"], a["name"], a["role"], a["n_case"], a["n_control"], f"{a['logor']:.6g}",
                        f"{a['se']:.6g}", f"{a['or']:.6g}", f"{a['lo']:.6g}", f"{a['hi']:.6g}", f"{a['p']:.6g}"])
    # inverse-variance combination of FinnGen and UK Biobank for the hernia endpoints measured in both
    fg = {}
    with open(RES / "finngen_assoc.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            fg[r["endpoint"]] = r
    pairs = {"umbilical": ("K11_UMBHER", "K42"), "ventral": ("K11_VENTHER", "K43"), "inguinal": ("K11_HERING", "K40")}
    comb = {}
    for k, (fe, uc) in pairs.items():
        a = [x for x in assoc if x["code"] == uc][0]
        b1, s1 = float(fg[fe]["logor_lowering"]), float(fg[fe]["se"])
        w1, w2 = 1 / s1 ** 2, 1 / a["se"] ** 2
        bb = (w1 * b1 + w2 * a["logor"]) / (w1 + w2)
        ss = (w1 + w2) ** -0.5
        zz = bb / ss
        q = w1 * (b1 - bb) ** 2 + w2 * (a["logor"] - bb) ** 2
        comb[k] = {"or": math.exp(bb), "lo": math.exp(bb - Z * ss), "hi": math.exp(bb + Z * ss),
                   "p": math.erfc(abs(zz) / math.sqrt(2)), "het_q": q, "het_p": math.erfc(math.sqrt(q) / math.sqrt(2)),
                   "n_case": int(fg[fe]["n_case"]) + a["n_case"]}
    out = {"assoc": {a["code"]: a for a in assoc}, "hmgcr_t2d": pc, "t2d_n_case": int(t2d_m["n_cases_EUR"]),
           "t2d_n_control": int(t2d_m["n_controls_EUR"]), "finngen_ukb_combined": comb,
           "eur_n_max": max(int(m["n_cases_EUR"]) + int(m["n_controls_EUR"]) for m in man.values()
                            if m["n_cases_EUR"] not in ("", "NA") and m["n_controls_EUR"] not in ("", "NA")
                            and m["trait_type"] in ("icd10", "phecode") and m["pheno_sex"] == "both_sexes")}
    json.dump(out, open(RES / "panukb.json", "w"), indent=1, sort_keys=True)
    for a in assoc:
        print(f"{a['name']:32s} {a['role']:11s} n_case {a['n_case']:6d} OR {a['or']:.3f} ({a['lo']:.3f}-{a['hi']:.3f}) p {a['p']:.2e}")
    print(json.dumps({"hmgcr_t2d": pc, "combined": comb}, indent=1))


if __name__ == "__main__":
    main()
