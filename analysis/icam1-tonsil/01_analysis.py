#!/usr/bin/env python3
"""All computations for icam1-tonsil (light; one core, under 1 GB, about two minutes, most of it reading the FinnGen
loss-of-function file).

Inputs (data/icam1-tonsil/dl/, from fetch_data.sh): FinnGen R12 gene burden results and mask variants, R12 manifest,
R12 single-variant summary statistics and SuSiE fine-mapping around ICAM1, R10 Olink and SomaScan pQTLs for ICAM-1,
gnomAD v4.1 allele counts, GENCODE v44 genes.

Outputs (results/): icam1_lof_phewas.tsv (ICAM1 burden rows for every endpoint, ranked), endpoints.tsv (the
endpoints shown in the figure), region_cdta.tsv, susie_cdta.tsv, pqtl.tsv, genes.tsv, analysis.json.
"""
import gzip
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

HERE = Path(__file__).resolve().parent
R = HERE / "results"
R.mkdir(exist_ok=True)
DL = DATA / "icam1-tonsil" / "dl"
GENE, MASK = "ICAM1", "ICAM1.Mask1.0.01"
FS = "19_10283576_C_CG"          # ICAM1 p.Ala144GlyfsTer25, rs753950049
INTRON = "19_10279738_T_C"       # intronic ICAM1 partner, rs184461387
COMMON_PQTL = {"19_10285007_A_G": "rs5498", "19_10282558_A_G": "rs5030377", "19_10255946_A_G": "rs10402056"}
MAIN = "J10_CHRONTONSADEN"
TONSIL = ["J10_CHRONTONSADEN", "J10_TONSILLECTOMY", "J10_PERITONSABSC", "J10_TONSILLITIS"]
# primary comparison sets: upper-airway infections (U) and infections outside the airway (C)
SET_U = ["J10_UPPERINFEC", "J10_ACUTEUPPERINFEC", "J10_COLD", "J10_SINUSITIS", "J10_CHRONSINUSITIS", "J10_TONSILLITIS",
         "J10_CHRONRHINITIS", "H8_MED_SUPP"]
SET_C = ["N14_CYSTITIS", "AB1_ERYSIPELAS", "L12_CELLULITIS", "AB1_INTESTINAL_INFECTIONS", "AB1_ZOSTER", "AB1_HERPES_SIMPLEX"]
SURGERY = ["K11_APPENDECTOMY", "K11_CHOLECYSTECTOMY", "K11_HERNIA"]
FG_COLS = ["chrom", "pos", "ref", "alt", "rsids", "nearest_genes", "pval", "mlogp", "beta", "sebeta", "af_alt",
           "af_alt_cases", "af_alt_controls"]
PQ_COLS = ["CHR", "POS", "ID", "REF", "ALT", "ALT_FREQ", "BETA", "SE", "T_STAT", "P", "N"]


def ivw(d):
    w = 1 / d.SE ** 2
    b = float((w * d.BETA).sum() / w.sum())
    return b, float(math.sqrt(1 / w.sum()))


def main():
    out = {}
    man = pd.read_csv(DL / "finngen" / "finngen_R12_manifest.tsv", sep="\t").set_index("phenocode")

    # ---------------------------------------------------------------- mask content
    mv = pd.read_csv(DL / "finngen" / "finngen_R12_lof_variants.txt", sep="\t", header=None, names=["gene", "variants"])
    out["mask_variants"] = mv.loc[mv.gene == GENE, "variants"].iloc[0].split(",")
    if out["mask_variants"] != ["chr19_10283576_C_CG"]:
        raise RuntimeError(f"unexpected ICAM1 mask: {out['mask_variants']}")

    # ---------------------------------------------------------------- gene burden rows for every endpoint
    rows = []
    with gzip.open(DL / "finngen" / "finngen_R12_lof.txt.gz", "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        for line in f:
            p = line.split("\t", 4)
            if p[3] == MASK:
                rows.append(line.rstrip("\n").split("\t"))
    lof = pd.DataFrame(rows, columns=hdr)
    for c in ["A1FREQ", "N", "BETA", "SE", "LOG10P"]:
        lof[c] = pd.to_numeric(lof[c])
    if lof.PHENO.duplicated().any() or len(lof) == 0:
        raise RuntimeError("unexpected ICAM1 burden rows")
    lof["P"] = 10 ** (-lof.LOG10P)
    lof["OR"], lof["OR_lo"], lof["OR_hi"] = np.exp(lof.BETA), np.exp(lof.BETA - 1.96 * lof.SE), np.exp(lof.BETA + 1.96 * lof.SE)
    lof["n_cases"] = [int(man.loc[e, "num_cases"]) if e in man.index else -1 for e in lof.PHENO]
    lof["n_controls"] = [int(man.loc[e, "num_controls"]) if e in man.index else -1 for e in lof.PHENO]
    lof["category"] = [man.loc[e, "category"] if e in man.index else "" for e in lof.PHENO]
    lof = lof.sort_values(["LOG10P", "PHENO"], ascending=[False, True]).reset_index(drop=True)
    lof["rank"] = np.arange(1, len(lof) + 1)
    lof.drop(columns=["EXTRA"]).to_csv(R / "icam1_lof_phewas.tsv", sep="\t", index=False, float_format="%.6g")
    n = len(lof)
    out["n_endpoints"] = n
    L = lof.set_index("PHENO")
    out["rank_main"] = int(L.loc[MAIN, "rank"])
    out["bonferroni_p"] = 0.05 / n
    risk = lof[lof.BETA > 0]
    out["min_p_risk_direction"] = float(risk.P.min())
    out["min_p_risk_endpoint"] = risk.sort_values("P").PHENO.iloc[0]
    out["n_risk_below_bonferroni"] = int((risk.P < 0.05 / n).sum())
    out["n_below_bonferroni"] = int((lof.P < 0.05 / n).sum())
    out["below_bonferroni"] = lof[lof.P < 0.05 / n].PHENO.tolist()
    out["n_log10p_ge3"] = int((lof.LOG10P >= 3).sum())
    out["n_log10p_ge3_protective"] = int(((lof.LOG10P >= 3) & (lof.BETA < 0)).sum())
    out["expected_below_0.0013"] = 0.0013 * n
    out["a1freq_main"] = float(L.loc[MAIN, "A1FREQ"])

    sel = TONSIL + ["J10_UPPERDIS"] + SURGERY + ["C3_TONSIL_BASETONGUE_EXALLC", "L12_PSORIASIS"]
    ep = L.loc[sel, ["BETA", "SE", "P", "LOG10P", "OR", "OR_lo", "OR_hi", "N", "A1FREQ", "n_cases", "n_controls", "rank"]]
    ep.index.name = "endpoint"
    ep["phenotype"] = [man.loc[e, "phenotype"] for e in ep.index]
    ep.to_csv(R / "endpoints.tsv", sep="\t", float_format="%.6g")

    # primary specificity sets
    for nm, s in [("U", SET_U), ("C", SET_C)]:
        miss = set(s) - set(L.index)
        if miss:
            raise RuntimeError(f"missing endpoints {miss}")
        b, se = ivw(L.loc[s])
        out[f"set_{nm}"] = dict(beta=b, se=se, n=len(s), OR=math.exp(b), p_two_sided=float(2 * stats.norm.sf(abs(b / se))))
    out["z_C_minus_U"] = (out["set_C"]["beta"] - out["set_U"]["beta"]) / math.hypot(out["set_U"]["se"], out["set_C"]["se"])
    out["ratio_main_to_set_U"] = float(L.loc[MAIN, "BETA"] / out["set_U"]["beta"])
    out["ratio_main_to_set_C"] = float(L.loc[MAIN, "BETA"] / out["set_C"]["beta"])
    out["z_main_minus_U"] = float((L.loc[MAIN, "BETA"] - out["set_U"]["beta"]) / math.hypot(L.loc[MAIN, "SE"], out["set_U"]["se"]))

    # ---------------------------------------------------------------- single-variant results at the frameshift
    sv = {}
    for e in TONSIL + ["J10_UPPERDIS"]:
        d = pd.read_csv(DL / "finngen" / f"{e}_chr19_10.0-10.6Mb.tsv", sep="\t")
        d.columns = [c.lstrip("#") for c in d.columns]
        if list(d.columns) != FG_COLS:
            raise RuntimeError(f"unexpected columns for {e}")
        d["vid"] = d.chrom.astype(str) + "_" + d.pos.astype(str) + "_" + d.ref + "_" + d.alt
        d = d.set_index("vid")
        for v in [FS, INTRON] + (list(COMMON_PQTL) if e == MAIN else []):
            r = d.loc[v]
            sv[f"{e} {v}"] = dict(beta=float(r.beta), se=float(r.sebeta), p=float(r.pval), OR=math.exp(r.beta),
                                  OR_lo=math.exp(r.beta - 1.96 * r.sebeta), OR_hi=math.exp(r.beta + 1.96 * r.sebeta),
                                  af=float(r.af_alt), af_cases=float(r.af_alt_cases), af_controls=float(r.af_alt_controls),
                                  rsids=r.rsids)
        if e == MAIN:
            reg = d[["pos", "rsids", "pval", "beta", "sebeta", "af_alt"]].copy()
            reg["mlog10p"] = -np.log10(reg.pval)
            reg.reset_index().to_csv(R / "region_cdta.tsv", sep="\t", index=False, float_format="%.6g")
            top = d.sort_values("pval").iloc[0]
            out["region_top"] = dict(vid=d.pval.idxmin(), rsid=top.rsids, p=float(top.pval), af=float(top.af_alt))
            common = d[(d.af_alt > 0.01) & (d.af_alt < 0.99)].sort_values("pval").iloc[0]
            out["region_top_common"] = dict(vid=common.name, rsid=common.rsids, p=float(common.pval), af=float(common.af_alt))
    out["single_variant"] = sv
    out["n_cases_main"] = int(man.loc[MAIN, "num_cases"])
    out["n_controls_main"] = int(man.loc[MAIN, "num_controls"])

    # ---------------------------------------------------------------- SuSiE
    s = pd.read_csv(DL / "finngen" / "J10_CHRONTONSADEN.SUSIE_chr19_9.5-11.0Mb.tsv", sep="\t", low_memory=False)
    s["vid"] = s.v.str.replace(":", "_")
    cs = s[s.cs > 0].sort_values(["region", "cs", "cs_specific_prob"], ascending=[True, True, False])
    cs[["region", "cs", "vid", "rsid", "maf", "beta", "p", "prob", "cs_specific_prob", "low_purity", "lead_r2"]].to_csv(
        R / "susie_cdta.tsv", sep="\t", index=False)
    fs = cs[cs.vid == FS]
    if len(fs) != 1:
        raise RuntimeError("frameshift not in a SuSiE credible set")
    this = cs[(cs.region == fs.region.iloc[0]) & (cs.cs == fs.cs.iloc[0])]
    out["susie_cs_size"] = len(this)
    out["susie_members"] = {v: float(p) for v, p in zip(this.vid, this.cs_specific_prob)}
    out["susie_lead_r2"] = {v: float(r) for v, r in zip(this.vid, this.lead_r2)}
    out["n_susie_sets_in_window"] = int(cs.groupby(["region", "cs"]).ngroups)

    # ---------------------------------------------------------------- pQTL (FinnGen R10 proteomics)
    pq_rows = []
    for plat, fn in [("Olink", "Olink_ICAM1_chr19_9.8-10.8Mb.tsv"), ("SomaScan", "SomaScan_4342.10_chr19_9.8-10.8Mb.tsv")]:
        q = pd.read_csv(DL / "pqtl" / fn, sep="\t", header=None, names=PQ_COLS)
        q["vid"] = q.CHR.astype(str).str.replace("chr", "") + "_" + q.POS.astype(str) + "_" + q.REF + "_" + q.ALT
        for v in [FS, INTRON] + list(COMMON_PQTL):
            r = q[q.vid == v]
            if len(r) != 1:
                raise RuntimeError(f"{v} not found once in {fn}")
            r = r.iloc[0]
            pq_rows.append(dict(platform=plat, variant=v, beta=r.BETA, se=r.SE, p=r.P, n=int(r.N), alt_freq=r.ALT_FREQ,
                                expected_carriers=r.N * (1 - (1 - r.ALT_FREQ) ** 2)))
        top = q.sort_values("P").iloc[0]
        out[f"pqtl_top_{plat}"] = dict(vid=top.vid, p=float(top.P), beta=float(top.BETA))
    pqtl = pd.DataFrame(pq_rows)
    pqtl.to_csv(R / "pqtl.tsv", sep="\t", index=False, float_format="%.6g")

    # ---------------------------------------------------------------- gnomAD v4.1
    for v, tag in [("19-10283576-C-CG", "frameshift"), ("19-10279738-T-C", "intronic")]:
        g = json.load(open(DL / "gnomad" / f"gnomad_v4_{v}.json"))["data"]["variant"]
        for src in ["exome", "genome"]:
            if g.get(src) is None:
                continue
            pops = {p["id"]: p for p in g[src]["populations"]}
            out[f"gnomad_{tag}_{src}"] = {k: dict(ac=pops[k]["ac"], an=pops[k]["an"], af=pops[k]["ac"] / pops[k]["an"])
                                          for k in ["fin", "nfe"] if k in pops}

    # ---------------------------------------------------------------- genes (GENCODE v44) for the locus plot
    genes = []
    with gzip.open(PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz", "rt") as f:
        for line in f:
            if line.startswith("chr19\t") and "\tgene\t" in line:
                p = line.split("\t")
                a, b = int(p[3]), int(p[4])
                if b < 10_000_000 or a > 10_600_000 or 'gene_type "protein_coding"' not in p[8]:
                    continue
                genes.append(dict(gene=p[8].split('gene_name "')[1].split('"')[0], start=a, end=b, strand=p[6]))
    pd.DataFrame(genes).sort_values("start").to_csv(R / "genes.tsv", sep="\t", index=False)

    json.dump(out, open(R / "analysis.json", "w"), indent=1, sort_keys=True, default=float)
    print(json.dumps(out, indent=1, default=float)[:6000])
    print(ep.to_string())
    print(pqtl.to_string())


if __name__ == "__main__":
    main()
