#!/usr/bin/env python3
"""Every number of the page, from the downloaded summary statistics and the extracts of step 01.

All effects are oriented to the FAM117B-lowering allele (rs10208580-G; proxy rs72926952-T, unused because every
file has rs10208580).
Writes results/*.tsv (figure inputs) and results/numbers_02.json.
"""
import re

import numpy as np
import pandas as pd
from scipy.stats import norm

from common import (BV_LEAD_ALLELES, BV_LEAD_GRCH37, DL, EQTL_GENES, KIDNEY_FILTERED, LEAD, LYSOSOMAL, PANUKB, PROXY,
                    RES, WORK, write_json)


def panukb(num):
    rows, cys = [], None
    for field, (kind, name) in PANUKB.items():
        d = pd.read_csv(DL / "panukb" / f"{kind}-{field}-both_sexes-irnt_chr2.tsv", sep="\t", low_memory=False)
        r = d[(d["pos"] == LEAD["grch37"]) & (d["ref"] == LEAD["ref"]) & (d["alt"] == LEAD["alt"])]
        assert len(r) == 1, field
        r = r.iloc[0]
        z = r["beta_EUR"] / r["se_EUR"]
        rows.append({"field": field, "trait": name, "beta": r["beta_EUR"], "se": r["se_EUR"], "z": z,
                     "p": 10 ** (-r["neglog10_pval_EUR"]), "af": r["af_EUR"]})
        key = name.lower().replace(" ", "_")
        num[f"pu_{key}_z"] = z
        num[f"pu_{key}_beta"] = r["beta_EUR"]
        num[f"pu_{key}_p"] = 10 ** (-r["neglog10_pval_EUR"])
        num[f"pu_{key}_se"] = r["se_EUR"]
        if field == "30720":
            cys = d
            num["pu_lead_af_eur"] = r["af_EUR"]
            bv = d[d["pos"] == BV_LEAD_GRCH37]
            assert len(bv) == 1, "BloodVariome lead: expected one biallelic Pan-UKB row"
            bv = bv.iloc[0]
            assert (bv["ref"], bv["alt"]) == (BV_LEAD_ALLELES["ref"], BV_LEAD_ALLELES["alt"]), "BloodVariome lead alleles"
            num["pu_cystatin_c_z_at_bv_lead"] = bv["beta_EUR"] / bv["se_EUR"]
            num["pu_bv_lead_af_eur"] = bv["af_EUR"]
    man = pd.read_csv(DL / "panukb_phenotype_manifest.tsv.bgz", sep="\t", compression="gzip", low_memory=False,
                      dtype={"phenocode": str})
    man = man[(man["pheno_sex"] == "both_sexes") & (man["modifier"] == "irnt")].set_index("phenocode")
    for r in rows:
        r["n_eur"] = int(man.loc[r["field"], "n_cases_EUR"])
        num[f"pu_{r['trait'].lower().replace(' ', '_')}_n"] = r["n_eur"]
    pd.DataFrame(rows).to_csv(RES / "panukb_lead.tsv", sep="\t", index=False, float_format="%.6g")
    num["pu_cystatin_vs_creatinine_z_ratio"] = num["pu_cystatin_c_z"] / num["pu_creatinine_z"]
    return cys


def eqtl_profile(num, cys):
    e = pd.read_csv(WORK / "eqtlgen_chr2.tsv", sep="\t")
    num["eqtlgen_n_max"] = int(e["NrSamples"].max())
    c = cys.copy()
    c["z"] = c["beta_EUR"] / c["se_EUR"]
    c = c[np.isfinite(c["z"]) & (c["af_EUR"] > 0.01) & (c["af_EUR"] < 0.99)]
    lead = c.loc[c["z"].abs().idxmax()]
    num["cys_regional_lead_pos_grch37"] = int(lead["pos"])
    num["cys_regional_lead_z"] = float(lead["z"])
    num["cys_regional_lead_kb_from_rs10208580"] = abs(int(lead["pos"]) - LEAD["grch37"]) / 1000
    num["cys_n_common_variants"] = len(c)
    rows, points = [], []
    for g in EQTL_GENES:
        sym = {"CARF": "ALS2CR8"}.get(g, g)
        s = e[e["GeneSymbol"] == sym]
        if len(s) == 0:
            continue
        at = s[s["SNP"] == LEAD["rsid"]]
        z_lead = np.nan
        if len(at):
            a = at.iloc[0]
            z_lead = a["Zscore"] if a["AssessedAllele"] == LEAD["alt"] else -a["Zscore"]
        m = s.merge(c, left_on="SNPPos", right_on="pos")
        same = (m["AssessedAllele"] == m["alt"]) & (m["OtherAllele"] == m["ref"])
        flip = (m["AssessedAllele"] == m["ref"]) & (m["OtherAllele"] == m["alt"])
        m = m[same | flip].copy()
        m["ez"] = np.where(m["AssessedAllele"] == m["alt"], m["Zscore"], -m["Zscore"])
        r = np.corrcoef(m["ez"], m["z"])[0, 1]
        rows.append({"gene": g, "eqtl_z_at_lead": z_lead, "n_shared": len(m), "r": r, "r2": r * r})
        if g in ("FAM117B", "ICA1L", "BMPR2"):
            for _, x in m.iterrows():
                points.append({"gene": g, "pos": int(x["pos"]), "eqtl_z": x["ez"], "cys_z": x["z"]})
        num[f"eqtl_{g}_z_lead"] = z_lead
        num[f"eqtl_{g}_r2"] = r * r
        num[f"eqtl_{g}_n_shared"] = len(m)
    pd.DataFrame(rows).to_csv(RES / "eqtl_profile.tsv", sep="\t", index=False, float_format="%.6g")
    pts = pd.DataFrame(points).sort_values(["gene", "pos"])
    pts.to_csv(RES / "eqtl_points.tsv", sep="\t", index=False, float_format="%.6g")
    # the same comparison on the variants that are significant eQTLs (FDR < 0.05) for all three genes, singly and jointly
    # (ordinary least squares)
    w = pts.pivot_table(index="pos", columns="gene", values=["eqtl_z", "cys_z"]).dropna()
    y = w["cys_z"].iloc[:, 0].to_numpy()
    num["eqtl_common_n"] = len(w)
    for g in ("FAM117B", "ICA1L", "BMPR2"):
        num[f"eqtl_common_{g}_r2"] = float(np.corrcoef(w["eqtl_z"][g], y)[0, 1] ** 2)
    X = np.column_stack([np.ones(len(y)), w["eqtl_z"][["FAM117B", "ICA1L", "BMPR2"]].to_numpy()])
    b = np.linalg.lstsq(X, y, rcond=None)[0]
    num["eqtl_common_joint_r2"] = float(1 - ((y - X @ b) ** 2).sum() / ((y - y.mean()) ** 2).sum())
    num["eqtl_common_joint_beta_FAM117B"] = float(b[1])
    num["eqtl_fam117b_vs_ica1l_z_ratio"] = num["eqtl_FAM117B_z_lead"] / num["eqtl_ICA1L_z_lead"]


def olink(num):
    rows = []
    for prot in ["CST3"] + KIDNEY_FILTERED + LYSOSOMAL:
        f = next((DL / "loya").glob(f"GCST*_{prot}.tsv"))
        d = pd.read_csv(f, sep="\t")
        x = d[d["base_pair_location"] == LEAD["grch38"]]
        assert len(x) == 1, prot
        x = x.iloc[0]
        if (x["effect_allele"], x["other_allele"]) == (LEAD["alt"], LEAD["ref"]):
            b = x["beta"]
        elif (x["effect_allele"], x["other_allele"]) == (LEAD["ref"], LEAD["alt"]):
            b = -x["beta"]
        else:
            raise SystemExit(f"allele mismatch {prot}")
        panel = "cystatin C" if prot == "CST3" else ("kidney-filtered" if prot in KIDNEY_FILTERED else "lysosomal")
        rows.append({"protein": prot, "panel": panel, "accession": f.stem.split("_")[0], "beta": b,
                     "se": x["standard_error"], "z": b / x["standard_error"], "p_reported": x["p_value"],
                     "n": int(x["n"])})
    t = pd.DataFrame(rows)
    t.to_csv(RES / "olink_lead.tsv", sep="\t", index=False, float_format="%.6g")
    num["olink_n"] = int(t["n"].max())
    for _, x in t.iterrows():
        num[f"olink_{x['protein']}_z"] = x["z"]
    num["olink_CST3_p_reported"] = float(t.loc[t.protein == "CST3", "p_reported"].iloc[0])
    num["olink_CST3_beta"] = float(t.loc[t.protein == "CST3", "beta"].iloc[0])
    k = t[t.panel == "kidney-filtered"]
    num["olink_kidney_max_abs_z"] = float(k["z"].abs().max())
    # per-allele effects (units of the deposited statistics) of the three filtered proteins, judged at |z| > 1.96 uncorrected
    for _, x in k.iterrows():
        num[f"olink_{x['protein']}_beta"] = float(x["beta"])
    a = t[t.panel == "lysosomal"]
    zthr = norm.isf(0.05 / len(a) / 2)
    num["olink_lys_n"] = len(a)
    num["olink_lys_z_threshold"] = zthr
    num["olink_lys_median_z"] = float(a["z"].median())
    num["olink_lys_n_positive"] = int((a["z"] > 0).sum())
    num["olink_lys_n_up"] = int((a["z"] > zthr).sum())
    num["olink_lys_n_down"] = int((a["z"] < -zthr).sum())
    num["olink_cst3_vs_cys_panukb_beta_ratio"] = num["olink_CST3_beta"] / num["pu_cystatin_c_beta"]


def akbari(num):
    meta = pd.read_csv(DL / "akbari" / "studies.tsv", sep="\t")
    rows = []
    for _, s in meta.iterrows():
        d = pd.read_csv(DL / "akbari" / f"akbari_{s['accession']}.tsv", sep="\t", low_memory=False)
        use = None
        for v in (LEAD, PROXY):
            x = d[d["rsid"] == v["rsid"]]
            if len(x):
                use, x = v, x.iloc[0]
                break
        assert use is not None, s["accession"]
        if (x["effect_allele"], x["other_allele"]) == (use["alt"], use["ref"]):
            b = x["beta"]
        elif (x["effect_allele"], x["other_allele"]) == (use["ref"], use["alt"]):
            b = -x["beta"]
        else:
            raise SystemExit(f"allele mismatch {s['accession']}")
        trait = s["trait"]
        cell = trait.split()[0]
        cell = {"Red": "Red cell", "Hyper-haemoglobinised": "Red cell", "Macrocytic": "Red cell",
                "Microcytic": "Red cell", "Delta": "Red cell", "Reticulocyte": "Red cell", "High": None,
                "Medium": "Red cell", "Low": "Red cell", "Immature": None, "Reactive": "Lymphocyte"}.get(cell, cell)
        if cell is None:
            cell = "Platelet" if "platelet" in trait.lower() else ("Neutrophil" if "granulocyte" in trait.lower()
                                                                  else "Red cell")
        # scatter and fluorescence measurements; "High fluorescence immature platelet fraction" is a gated fraction
        scatter = any(k in trait.lower() for k in ("scatter", "fluorescence")) and "fraction" not in trait.lower()
        rows.append({"accession": s["accession"], "trait": trait, "cell": cell, "scatter": scatter,
                     "snp": use["rsid"], "beta": b, "se": x["standard_error"], "z": b / x["standard_error"],
                     "p": x["p_value"]})
    t = pd.DataFrame(rows).sort_values(["cell", "trait"]).reset_index(drop=True)
    t.to_csv(RES / "akbari_profile.tsv", sep="\t", index=False, float_format="%.6g")
    num["akbari_n_traits"] = len(t)
    mono = t[t.cell == "Monocyte"]
    other = t[t.cell != "Monocyte"]
    num["akbari_n_monocyte_traits"] = len(mono)
    num["akbari_n_other_traits"] = len(other)
    for name, key in [("Monocyte side scatter", "mono_ssc"), ("Monocyte side fluorescence", "mono_sfl"),
                      ("Monocyte side scatter distribution width", "mono_ssc_width"),
                      ("Monocyte forward scatter", "mono_fsc"), ("Neutrophil side scatter", "neut_ssc"),
                      ("Lymphocyte side scatter", "lymph_ssc"), ("Eosinophil side scatter", "eos_ssc")]:
        x = t[t.trait == name].iloc[0]
        num[f"akbari_{key}_z"] = x["z"]
        num[f"akbari_{key}_beta"] = x["beta"]
        num[f"akbari_{key}_p"] = x["p"]
    j = other["z"].abs().idxmax()
    num["akbari_other_max_abs_z"] = float(other.loc[j, "z"].__abs__())
    num["akbari_other_max_trait"] = other.loc[j, "trait"]
    num["akbari_n_p1e3"] = int((t["p"] < 1e-3).sum())
    num["akbari_n_p1e3_monocyte"] = int((mono["p"] < 1e-3).sum())
    num["akbari_mono_ssc_vs_other_max_ratio"] = num["akbari_other_max_abs_z"] / num["akbari_mono_ssc_z"]
    n = pd.read_csv(DL / "akbari" / "studies.tsv", sep="\t")["initial_sample_size"].str.extract(r"([\d,]+)")[0]
    n = n.str.replace(",", "").astype(int)
    num["akbari_n_min"] = int(n.min())
    num["akbari_n_max"] = int(n.max())


def population(trait):
    """Cell population a BloodVariome trait is measured in (or the numerator population of a proportion)."""
    if " in " in trait:
        return trait.split(" in ", 1)[1]
    if " % of " in trait:
        return trait.split(" % of ")[0]
    if ", absolute count" in trait:
        return trait.split(", absolute count")[0]
    return trait            # ratios and the few unparsed proportions; all are T-cell based


def lineage(pop):
    low = pop.lower()
    if "mono" in low or re.match(r"^(c|p)?dc\d?\b", low):
        return "Monocyte or DC"
    if re.search(r"\bnk\b", low):
        return "NK"
    if re.search(r"\bb\b|plasmablast|iga\+", low) and "ratio" not in low:
        return "B"
    return "T or other"


def bloodvariome(num):
    d = pd.read_csv(WORK / "bv_s4d_long.tsv", sep="\t")
    meta = pd.read_csv(WORK / "bv_s4d_meta.tsv", sep="\t").iloc[0]
    lead = pd.read_csv(WORK / "bv_s4b_row.tsv", sep="\t").iloc[0]
    n = len(d)
    thr = 0.05 / n
    d["scatter"] = d["trait"].str.match(r"^(SSC|FSC) in ")
    d["population"] = d["trait"].map(population)
    d["lineage"] = d["population"].map(lineage)
    d["sig"] = d["p"] < thr
    d.to_csv(RES / "bloodvariome_traits.tsv", sep="\t", index=False, float_format="%.6g")
    s = d[d["sig"]]
    num["bv_n_traits"] = n
    num["bv_threshold"] = thr
    num["bv_n_sig"] = len(s)
    num["bv_n_sig_scatter"] = int(s["scatter"].sum())
    num["bv_n_sig_mono_dc"] = int((s["lineage"] == "Monocyte or DC").sum())
    num["bv_n_sig_nk"] = int((s["lineage"] == "NK").sum())
    num["bv_n_sig_nk_hladr"] = int(((s["lineage"] == "NK") & s["trait"].str.contains("HLADR")).sum())
    num["bv_n_sig_t_b"] = int(s["lineage"].isin(["T or other", "B"]).sum())
    num["bv_n_scatter"] = int(d["scatter"].sum())
    for lin, key in [("Monocyte or DC", "mono_dc"), ("NK", "nk"), ("B", "b"), ("T or other", "t")]:
        x = d[d["scatter"] & (d["lineage"] == lin)]
        num[f"bv_n_scatter_{key}"] = len(x)
        num[f"bv_n_scatter_{key}_sig"] = int(x["sig"].sum())
    tb = d[d["scatter"] & d["lineage"].isin(["T or other", "B"])]
    num["bv_tb_scatter_max_abs_beta"] = float(tb["beta"].abs().max())
    num["bv_tb_scatter_n"] = len(tb)
    top = d.loc[d["p"].idxmin()]
    num["bv_top_trait"] = top["trait"]
    num["bv_top_beta"] = top["beta"]
    num["bv_top_p"] = top["p"]
    num["bv_eaf_pct"] = float(meta["EAF"])
    # the atlas effect allele is read as the Pan-UKB alt allele (A); their frequencies must agree
    assert abs(100 * num["pu_bv_lead_af_eur"] - num["bv_eaf_pct"]) < 1, "BloodVariome lead allele frequency mismatch"
    num["bv_pthr_genomewide"] = float(meta["Pthrs"])
    num["bv_n_genomewide"] = int(lead["n_total"])
    for k in ("n_T", "n_B", "n_DC", "n_MONO", "n_NK"):
        num[f"bv_genomewide_{k}"] = int(lead[k])
    num["bv_lead_grch38"] = int(meta["pos"])
    num["bv_lead_kb_from_rs10208580"] = abs(LEAD["grch38"] - int(meta["pos"])) / 1000


def finngen(num):
    man = pd.read_csv(DL / "finngen_R12_manifest.tsv", sep="\t").set_index("phenocode")
    for ep, key in [("N14_CHRONKIDNEYDIS", "ckd"), ("D3_SARCOIDOSIS", "sarc")]:
        num[f"fg_{key}_cases"] = int(man.loc[ep, "num_cases"])
        num[f"fg_{key}_controls"] = int(man.loc[ep, "num_controls"])
        d = pd.read_csv(DL / "finngen" / f"finngen_R12_{ep}_chr2.tsv", sep="\t")
        x = d[(d["pos"] == LEAD["grch38"]) & (d["alt"] == LEAD["alt"])].iloc[0]
        num[f"fg_{key}_beta"] = x["beta"]
        num[f"fg_{key}_z"] = x["beta"] / x["sebeta"]
        num[f"fg_{key}_p"] = x["pval"]
        num[f"fg_{key}_se"] = x["sebeta"]
        num[f"fg_{key}_or"] = float(np.exp(x["beta"]))
        num[f"fg_{key}_or_lo"] = float(np.exp(x["beta"] - 1.96 * x["sebeta"]))
        num[f"fg_{key}_or_hi"] = float(np.exp(x["beta"] + 1.96 * x["sebeta"]))
        num[f"fg_{key}_af_cases_pct"] = 100 * x["af_alt_cases"]
        num[f"fg_{key}_af_controls_pct"] = 100 * x["af_alt_controls"]


def main():
    RES.mkdir(parents=True, exist_ok=True)
    num = {}
    cys = panukb(num)
    eqtl_profile(num, cys)
    olink(num)
    akbari(num)
    bloodvariome(num)
    finngen(num)
    write_json(num, RES / "numbers_02.json")
    print("02_analyze: done;", len(num), "values")


if __name__ == "__main__":
    main()
