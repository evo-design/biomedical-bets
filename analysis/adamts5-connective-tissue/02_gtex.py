"""GTEx v8 eQTLs: is the haplotype upstream of ADAMTS5 an eQTL for ADAMTS5, in which tissues, and is it one for the
neighbouring ADAMTS1? Also sets, for each haplotype SNP, which allele raises ADAMTS5 (ovary effect), which later
steps use to orient associations to the ADAMTS5-lowering allele.

Haplotype phase and linkage among the six SNPs come from phased 1000 Genomes phase 3 genotypes of European-ancestry
samples. rs235931 is not in GTEx v8, so its ADAMTS5-lowering allele is the one on the same haplotype as the
lowering allele of rs235929.

Input:  DATA/adamts5-connective-tissue/dl/gtex_v8/{tissues,sig_ADAMTS5,sig_ADAMTS1,dyneqtl}.json,
        DATA/adamts5-connective-tissue/dl/1kg/{region_chr21.vcf,header.vcf,integrated_call_samples_v3.20130502.ALL.panel}
Output: results/gtex.json, results/gtex_rs235929_by_tissue.tsv, results/hap_orientation.tsv
"""
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
RES.mkdir(exist_ok=True)
DL = DATA / "adamts5-connective-tissue" / "dl"
HAP = ["rs235929", "rs235931", "rs235932", "rs235933", "rs235934", "rs237045"]


def eur_haplotypes():
    """Phased European haplotypes at the six SNPs: {rsid: (ref, alt, [0/1 per haplotype])}."""
    kg = DL / "1kg"
    eur = set()
    with open(kg / "integrated_call_samples_v3.20130502.ALL.panel") as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if c[0] != "sample" and c[2] == "EUR":
                eur.add(c[0])
    samples = open(kg / "header.vcf").readline().rstrip("\n").split("\t")[9:]
    idx = [i for i, x in enumerate(samples) if x in eur]
    out = {}
    with open(kg / "region_chr21.vcf") as f:
        for line in f:
            c = line.rstrip("\n").split("\t")
            if c[2] not in HAP:
                continue
            if "," in c[4]:
                raise RuntimeError(f"multi-allelic site {c[2]}")
            gts = c[9:]
            if len(gts) != len(samples):
                raise RuntimeError("genotype count does not match the header")
            h = []
            for i in idx:
                a, b = gts[i].split("|")
                h += [int(a), int(b)]
            out[c[2]] = (c[3], c[4], h)
    if set(out) != set(HAP):
        raise RuntimeError(f"1000 Genomes lacks {set(HAP) - set(out)}")
    return out, len(idx)


def ld(h1, h2):
    n = len(h1)
    p1, p2 = sum(h1) / n, sum(h2) / n
    p11 = sum(a & b for a, b in zip(h1, h2)) / n
    d = p11 - p1 * p2
    return d, d * d / (p1 * (1 - p1) * p2 * (1 - p2))


def main():
    tissues = json.load(open(DL / "gtex_v8" / "tissues.json"))["data"]
    n_samples = {t["tissueSiteDetailId"]: t["eqtlSampleSummary"]["totalCount"] for t in tissues}
    sig5 = json.load(open(DL / "gtex_v8" / "sig_ADAMTS5.json"))["data"]
    sig1 = json.load(open(DL / "gtex_v8" / "sig_ADAMTS1.json"))["data"]
    dyn = json.load(open(DL / "gtex_v8" / "dyneqtl.json"))
    haps, n_eur = eur_haplotypes()

    by_t5 = {}
    for r in sig5:
        by_t5.setdefault(r["tissueSiteDetailId"], []).append(r)
    hap5 = [r for r in sig5 if r["snpId"] in HAP]
    hap5_tissues = sorted({r["tissueSiteDetailId"] for r in hap5})
    hap5_nes = {t: sorted(round(r["nes"], 3) for r in hap5 if r["tissueSiteDetailId"] == t) for t in hap5_tissues}
    fib = sorted(r["pos"] for r in sig5 if r["tissueSiteDetailId"] == "Cells_Cultured_fibroblasts")
    hap1 = [r for r in sig1 if r["snpId"] in HAP]

    ok = [d for d in dyn if d["http_status"] == 200]
    bad = [d for d in dyn if d["http_status"] != 200]
    if len(ok) < 0.5 * len(dyn):
        raise RuntimeError(f"most dyneqtl calls failed ({len(bad)} of {len(dyn)})")
    rows = []
    for d in ok:
        if d["rsid"] != "rs235929":
            continue
        rows.append({"gene": d["gene"], "tissue": d["tissue"], "n": n_samples[d["tissue"]], "nes": d["nes"],
                     "se": d["error"], "p": d["pValue"], "lo": d["nes"] - 1.96 * d["error"],
                     "hi": d["nes"] + 1.96 * d["error"]})
    rows.sort(key=lambda r: (r["gene"], r["tissue"]))
    with open(RES / "gtex_rs235929_by_tissue.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["gene", "tissue", "n_samples", "nes_C_allele", "se", "p", "ci_lo", "ci_hi"])
        for r in rows:
            w.writerow([r["gene"], r["tissue"], r["n"], f"{r['nes']:.6g}", f"{r['se']:.6g}", f"{r['p']:.6g}",
                        f"{r['lo']:.6g}", f"{r['hi']:.6g}"])

    def get(rs, gene, tissue):
        m = [d for d in ok if d["rsid"] == rs and d["gene"] == gene and d["tissue"] == tissue]
        return m[0] if m else None

    # orientation: the allele that raises ADAMTS5 in ovary (GTEx NES is per alternate allele); for SNPs missing from
    # GTEx v8, the allele in phase with the lowering allele of rs235929 (1000 Genomes European haplotypes)
    ref9, alt9, h9 = haps["rs235929"]
    d9 = get("rs235929", "ADAMTS5", "Ovary")
    low9_is_alt = d9["nes"] < 0
    orient = []
    for rs in HAP:
        ref, alt, h = haps[rs]
        dd, r2 = ld(h, h9)
        # alt of this SNP travels with alt of rs235929 when D > 0
        phase_low = (alt if dd > 0 else ref) if low9_is_alt else (ref if dd > 0 else alt)
        d = get(rs, "ADAMTS5", "Ovary")
        t = get(rs, "ADAMTS5", "Testis")
        a1 = get(rs, "ADAMTS1", "Ovary")
        if d is not None:
            vid = d["variantId"].split("_")
            if (vid[2], vid[3]) != (ref, alt):
                raise RuntimeError(f"{rs}: GTEx alleles {vid[2:4]} differ from 1000 Genomes {ref}/{alt}")
            lowering = ref if d["nes"] > 0 else alt
            source = "GTEx v8 ovary eQTL"
            if lowering != phase_low:
                raise RuntimeError(f"{rs}: eQTL orientation {lowering} disagrees with phase {phase_low}")
        else:
            lowering = phase_low
            source = "phase with rs235929 (1000 Genomes EUR)"
        raising = alt if lowering == ref else ref
        orient.append({"rsid": rs, "ref": ref, "alt": alt, "raising": raising, "lowering": lowering, "source": source,
                       "r2_with_rs235929": round(r2, 4),
                       "ovary_nes_alt": d["nes"] if d else None, "ovary_p": d["pValue"] if d else None,
                       "testis_nes_alt": t["nes"] if t else None, "testis_p": t["pValue"] if t else None,
                       "adamts1_ovary_nes_alt": a1["nes"] if a1 else None,
                       "adamts1_ovary_p": a1["pValue"] if a1 else None})
    with open(RES / "hap_orientation.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        keys = list(orient[0])
        w.writerow(keys)
        for o in orient:
            w.writerow([o[k] for k in keys])

    r5 = {r["tissue"]: r for r in rows if r["gene"] == "ADAMTS5"}
    r1 = {r["tissue"]: r for r in rows if r["gene"] == "ADAMTS1"}
    nominal5 = sorted(t for t, r in r5.items() if r["p"] < 0.05)
    nominal1 = sorted(t for t, r in r1.items() if r["p"] < 0.05)
    bonf = 0.05 / len(r5) if r5 else None
    r2 = [ld(haps[a][2], haps[b][2])[1] for i, a in enumerate(HAP) for b in HAP[i + 1:]]
    out = {
        "gtex_n_eqtl_tissues": sum(1 for v in n_samples.values() if v >= 70),
        "adamts5_sig_rows": len(sig5), "adamts5_sig_tissues": len(by_t5),
        "adamts5_sig_rows_by_tissue": {t: len(v) for t, v in sorted(by_t5.items())},
        "adamts5_hap_sig_tissues": hap5_tissues, "adamts5_hap_sig_nes": hap5_nes,
        "adamts5_hap_sig_n_rows": len(hap5),
        "fibroblast_eqtl_min_mb": round(fib[0] / 1e6, 3) if fib else None,
        "fibroblast_eqtl_max_mb": round(fib[-1] / 1e6, 3) if fib else None,
        "fibroblast_eqtl_min_dist_to_hap_kb": round(min(abs(p - 27264365) for p in fib) / 1e3, 0) if fib else None,
        "adamts1_sig_rows": len(sig1), "adamts1_hap_sig_rows": len(hap1),
        "dyneqtl_calls": len(dyn), "dyneqtl_failed": len(bad),
        "dyneqtl_failed_list": [f"{d['rsid']}|{d['gene']}|{d['tissue']}|{d['http_status']}" for d in bad],
        "rs235929_tissues_tested_adamts5": len(r5), "rs235929_tissues_tested_adamts1": len(r1),
        "rs235929_adamts5_nominal_tissues": nominal5, "rs235929_adamts1_nominal_tissues": nominal1,
        "rs235929_bonferroni_threshold": bonf,
        "rs235929_adamts5_bonferroni_tissues": sorted(t for t, r in r5.items() if r["p"] < bonf),
        "rs235929_adamts1_bonferroni_tissues": sorted(t for t, r in r1.items() if r["p"] < bonf),
        "ovary_n": n_samples["Ovary"], "testis_n": n_samples["Testis"],
        "fibroblast_n": n_samples["Cells_Cultured_fibroblasts"],
        "rs235929C_ovary_adamts5_nes": r5["Ovary"]["nes"], "rs235929C_ovary_adamts5_p": r5["Ovary"]["p"],
        "rs235929C_ovary_adamts5_ci": [r5["Ovary"]["lo"], r5["Ovary"]["hi"]],
        "rs235929C_testis_adamts5_nes": r5["Testis"]["nes"], "rs235929C_testis_adamts5_p": r5["Testis"]["p"],
        "rs235929C_fibroblast_adamts5_nes": r5["Cells_Cultured_fibroblasts"]["nes"],
        "rs235929C_fibroblast_adamts5_p": r5["Cells_Cultured_fibroblasts"]["p"],
        "rs235929C_ovary_adamts1_nes": r1["Ovary"]["nes"], "rs235929C_ovary_adamts1_p": r1["Ovary"]["p"],
        "rs235929C_ovary_adamts1_ci": [r1["Ovary"]["lo"], r1["Ovary"]["hi"]],
        "rs237045G_ovary_adamts5_nes": [o for o in orient if o["rsid"] == "rs237045"][0]["ovary_nes_alt"],
        "rs237045G_ovary_adamts5_p": [o for o in orient if o["rsid"] == "rs237045"][0]["ovary_p"],
        "orientation": {o["rsid"]: {"raising": o["raising"], "lowering": o["lowering"]} for o in orient},
        "kg_n_eur_samples": n_eur,
        "ld_r2_min": min(r2), "ld_r2_max": max(r2), "ld_pairs": len(r2),
        "ld_r2_with_rs235929": {o["rsid"]: o["r2_with_rs235929"] for o in orient},
    }
    json.dump(out, open(RES / "gtex.json", "w"), indent=1, sort_keys=True)
    print(json.dumps(out, indent=1))
    for o in orient:
        print(o)


if __name__ == "__main__":
    main()
