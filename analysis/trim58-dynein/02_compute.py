"""Step 2: every result table behind the trim58-dynein page (seconds, one core).

Reads the supplementary sheets (01_tables.py), hu.MAP 3.0, the platelet proteome, the GWAS Catalog downloads and
1000 Genomes genotypes (fetch_data.sh). Writes results/*.tsv:
  lead_ms.tsv          mass-spectrometry (MS) trans associations of rs1339847-A
  coverage.tsv         how well each dynein-1 / dynactin protein was measured, and whether it is listed at the lead
  lead_affinity.tsv    Olink and SomaLogic look-ups of those associations in the same donors
  lead_affinity_disc.tsv  aptamer- or antibody-discovered associations at the lead (Supplementary Table 14)
  complex_screen.tsv   best hu.MAP 3.0 complex overlap for every trans site with at least two targets
  site_targets.tsv     every trans target at the TRIM58 lead and at the ARHGEF3 platelet locus
  external.tsv         published rows for dynein, dynactin and TRIM58 at these variants in other cohorts
  external_other.tsv   published rows for other proteins at the missense allele in the same cohorts
  ld.tsv               r2, D' and allele pairing between TRIM58 variants in 1000 Genomes
  allelic_series.tsv   the TRIM58-raising haplotype and the dynein subunits in the same cohort
  samples_1000g.tsv    number of 1000 Genomes phase 3 samples in the panel file
  trim58_uniprot.tsv   TRIM58 length, domain boundaries and the rs1339847 residue from UniProt Q8NG06 (figure panel A)
"""
import json
import sys
from math import comb
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (ARHGEF3, DL, DYNEIN1, LEAD, PARTNERS, SIX, gwascat, num, se_from_beta_log10p, table, write)

st1, st9, st11, st14 = table("ST1"), table("ST9"), table("ST11"), table("ST14")
num(st9, ["EAF", "EAF - NFE (gnomAD)", "N", "BETA", "LOG10P", "PIP"])
num(st11, ["BETA.mass.spec", "LOG10P.mass.spec", "BETA.affinity", "SE.affinity", "LOG10P.affinity", "N.affinity",
           "Spearman corr."])
num(st14, ["EAF.affinity", "BETA.affinity", "LOG10P.affinity", "BETA.mass.spec", "LOG10P.mass.spec"])
num(st1, ["missing.per.mac5"])
seer2gene = dict(zip(st1["prot.id"], st1["hgnc_symbol"]))
seer2sp = dict(zip(st1["prot.id"], st1["uniprotswissprot"]))

# ------------------------------------------------------------------ 1. MS associations of the missense lead
at = lambda df, site: df[(df.chr == site[0]) & (df.pos == site[1])]
lead = at(st9, LEAD).copy()
assert (lead["cis/trans"] == "trans").all(), "a cis row at the lead"
assert sorted(lead["Protein coding gene"]) == sorted(SIX), sorted(lead["Protein coding gene"])
assert lead["EA"].nunique() == 1 and lead["EA"].iloc[0] == "A"
lead["se"] = se_from_beta_log10p(lead.BETA, lead.LOG10P)
lead["lo"], lead["hi"] = lead.BETA - 1.959964 * lead.se, lead.BETA + 1.959964 * lead.se
lead = lead.rename(columns={"Protein coding gene": "gene", "EAF - NFE (gnomAD)": "EAF_NFE"})
lead = lead.sort_values("BETA", ascending=False)
write(lead[["gene", "Variant ID", "OA", "EA", "EAF", "EAF_NFE", "N", "BETA", "se", "lo", "hi", "LOG10P", "PIP",
            "Consequence.lead", "SYMBOL.lead", "pQTL.categories", "Top effector gene(s) pQTL"]], "lead_ms.tsv")

# ------------------------------------------------------------------ 2. coverage of the motor and its partners
cov = st1[st1.hgnc_symbol.isin(DYNEIN1 + PARTNERS)][["hgnc_symbol", "uniprotswissprot", "protein_group_id",
                                                      "missing.per.mac5"]].copy()
cov["group"] = np.where(cov.hgnc_symbol.isin(DYNEIN1), "dynein-1", "dynactin or LIS1")
# protein groups with at least 30% missing values were not analysed genome-wide by the source study
cov["gwas_tested"] = cov["missing.per.mac5"] <= 30
cov["listed_at_lead"] = cov.hgnc_symbol.isin(lead.gene)
missing = sorted(set(DYNEIN1 + PARTNERS) - set(cov.hgnc_symbol))
cov = pd.concat([cov, pd.DataFrame({"hgnc_symbol": missing, "group": ["dynein-1" if g in DYNEIN1 else "dynactin or LIS1"
                                                                      for g in missing], "gwas_tested": False,
                                    "listed_at_lead": False})])
cov["measured"] = cov["missing.per.mac5"].notna()
write(cov.sort_values(["group", "hgnc_symbol"]), "coverage.tsv")

# ------------------------------------------------------------------ 3. same-donor affinity look-ups (ST11)
n_trans_st11 = int((st11["cis/trans"] == "trans").sum())
thr = -np.log10(0.05 / n_trans_st11)
aff = at(st11, LEAD).copy()
aff["gene"] = aff["Seer ID"].map(seer2gene)
aff["same_direction"] = np.sign(aff["BETA.affinity"]) == np.sign(aff["BETA.mass.spec"])
aff["significant"] = aff["LOG10P.affinity"] > thr
aff["agrees"] = aff.same_direction & aff.significant
aff["n_trans_lookups"] = n_trans_st11
aff["log10p_threshold"] = thr
write(aff.sort_values(["gene", "platform"])[["gene", "platform", "Affinity ID", "EA", "BETA.mass.spec",
                                             "LOG10P.mass.spec", "BETA.affinity", "SE.affinity", "LOG10P.affinity",
                                             "N.affinity", "Spearman corr.", "same_direction", "significant",
                                             "agrees", "n_trans_lookups", "log10p_threshold"]], "lead_affinity.tsv")

# aptamer- or antibody-discovered trans associations at the lead (ST14), with the MS value for the same protein
disc = at(st14, LEAD).copy()
disc["gene"] = disc["Seer ID"].map(seer2gene)
disc["dynein"] = disc.gene.isin(DYNEIN1)
write(disc.sort_values(["Platform", "gene"])[["Platform", "Affinity ID", "gene", "dynein", "EA", "BETA.affinity",
                                              "LOG10P.affinity", "BETA.mass.spec", "LOG10P.mass.spec"]],
      "lead_affinity_disc.tsv")

# ------------------------------------------------------------------ 4. complex screen over multi-target trans sites
tr = st9[(st9["cis/trans"] == "trans") & (st9["Protein coding gene"] != "")].copy()
tr["sp"] = tr["Seer ID"].map(seer2sp)
hm = pd.read_csv(DL / "hu.MAP3.0_complexes_wConfidenceScores_total15326_wGenenames_20240922.csv")
hm["genes"] = hm["genenames"].astype(str).str.split().map(frozenset)
plt_tab = pd.read_excel(DL / "41598_2021_91661_MOESM1_ESM.xlsx", sheet_name="Datafile 1")
pcol = [c for c in plt_tab.columns if str(c).startswith("PLT proteome")]
assert len(pcol) == 1
platelet_acc = set(plt_tab.loc[pd.to_numeric(plt_tab[pcol[0]], errors="coerce") == 1, "UniProtKB"].astype(str))
backgrounds = {"all": set(tr["Protein coding gene"]),
               "platelet": set(tr.loc[tr.sp.isin(platelet_acc), "Protein coding gene"])}
sites = [(c, p, frozenset(g["Protein coding gene"]), g["SYMBOL.lead"].iloc[0], g["Top effector gene(s) pQTL"].iloc[0])
         for (c, p), g in tr.groupby(["chr", "pos"])]
multi = [s for s in sites if len(s[2]) >= 2]
n_tests = len(multi) * len(hm)
rows = []
for c, p, targets, sym, eff in multi:
    for bg_name, bg in backgrounds.items():
        s = targets & bg
        best = (1.0, "", 0, 0)
        if len(s) >= 1:
            for cid, members in zip(hm.HuMAP3_ID, hm.genes):
                k = len(members & s)
                if k == 0:
                    continue
                K = len(members & bg)
                pv = hypergeom.sf(k - 1, len(bg), K, len(s))
                if pv < best[0] or (pv == best[0] and cid < best[1]):
                    best = (pv, cid, k, K)
        rows.append({"chr": c, "pos": p, "lead_gene": sym, "effector_gene": eff, "background": bg_name,
                     "M": len(bg), "n_targets": len(targets), "n_in_background": len(s), "best_complex": best[1],
                     "overlap": best[2], "complex_in_background": best[3], "P": best[0],
                     "bonferroni": min(1.0, best[0] * n_tests), "n_tests": n_tests})
screen = pd.DataFrame(rows).sort_values(["background", "P", "chr", "pos"])
write(screen, "complex_screen.tsv")
dyn_cx = hm[hm.HuMAP3_ID == screen.loc[(screen.chr == LEAD[0]) & (screen.pos == LEAD[1]), "best_complex"].iloc[0]]
write(pd.DataFrame({"HuMAP3_ID": dyn_cx.HuMAP3_ID, "confidence": dyn_cx.ComplexConfidence,
                    "members": dyn_cx.genenames, "n_members": dyn_cx.genes.map(len),
                    "one_over_C282_6": 1 / comb(len(backgrounds["all"]), 6)}), "dynein_complex.tsv")
# every member of that complex: measured by the study (in ST1) and analysed genome-wide (under 30% missing values)
miss = st1.groupby("hgnc_symbol")["missing.per.mac5"].min()
mem = pd.DataFrame({"gene": sorted(dyn_cx.genes.iloc[0])})
mem["measured"] = mem.gene.isin(miss.index)
mem["missing_pct"] = mem.gene.map(miss)
mem["analysed"] = mem.missing_pct <= 30
mem["trans_target"] = mem.gene.isin(lead.gene)
assert sorted(mem.loc[mem.analysed, "gene"]) == sorted(SIX), mem
write(mem, "dynein_complex_members.tsv")

# ------------------------------------------------------------------ 5. targets at the TRIM58 and ARHGEF3 sites
st = []
for name, site in [("TRIM58", LEAD), ("ARHGEF3", ARHGEF3)]:
    x = at(tr, site).copy()
    x["site"] = name
    st.append(x)
st = pd.concat(st)
st["dynein"] = st["Protein coding gene"].isin(DYNEIN1)
# express every row per copy of one allele (the TRIM58 A allele; the ARHGEF3 T allele, which lowers dynein)
ref = {"TRIM58": "A", "ARHGEF3": "T"}
alt = st.apply(lambda r: r.EA != ref[r.site], axis=1)
assert (st.loc[alt, "OA"] == st.loc[alt, "site"].map(ref)).all()
st["allele"] = st.site.map(ref)
st["beta_allele"] = np.where(alt, -st.BETA, st.BETA)
write(st.sort_values(["site", "beta_allele", "Protein coding gene"])[
    ["site", "Protein coding gene", "dynein", "Variant ID", "EA", "EAF", "BETA", "allele", "beta_allele", "LOG10P"]],
    "site_targets.tsv")

# ------------------------------------------------------------------ 6. published rows in other cohorts
COHORT = {"34648354": "Fenland (SomaScan)", "28240269": "KORA (SomaScan)", "39789286": "UK Biobank (Olink)",
          "41310232": "Tarkin (MS)"}
KEEP = ("dynein", "dyhc1", "dync1", "dynl", "dynactin", "dctn", "actr1a", "pafah1b1", "ndel1", "trim58")
ext = []
for rs in ["rs1339847", "rs4925753", "rs4925749", "rs10749636"]:
    for a in gwascat(rs):
        trait = a["reported_trait"][0]
        if not any(k in trait.lower() for k in KEEP) or "ratio" in trait.lower():
            continue
        pm = str(a["pubmed_id"])
        if pm not in COHORT:
            continue
        b = a["beta"].split()
        val = float(b[0]) * (-1 if "decrease" in a["beta"] else 1)
        ext.append({"rsid": rs, "effect_allele": a["snp_effect_allele"][0], "trait": trait, "cohort": COHORT[pm],
                    "pubmed": pm, "first_author": a["first_author"], "accession": a["accession_id"], "beta": val,
                    "p_mantissa": a["pvalue_mantissa"], "p_exponent": a["pvalue_exponent"],
                    "log10p": -(np.log10(a["pvalue_mantissa"]) + a["pvalue_exponent"]),
                    "risk_frequency": a["risk_frequency"]})
ext = pd.DataFrame(ext).sort_values(["rsid", "trait", "cohort"]).reset_index(drop=True)
write(ext, "external.tsv")
# the other protein levels listed at the missense allele by the same cohorts (protein ratios left out)
oth = [{"trait": a["reported_trait"][0], "effect_allele": a["snp_effect_allele"][0], "cohort": COHORT[str(a["pubmed_id"])],
        "accession": a["accession_id"], "beta": float(a["beta"].split()[0]) * (-1 if "decrease" in a["beta"] else 1),
        "p_mantissa": a["pvalue_mantissa"], "p_exponent": a["pvalue_exponent"]}
       for a in gwascat("rs1339847") if str(a["pubmed_id"]) in COHORT
       and "levels" in a["reported_trait"][0].lower()   # protein levels, not the blood counts also listed
       and not any(k in a["reported_trait"][0].lower() for k in KEEP) and "ratio" not in a["reported_trait"][0].lower()]
write(pd.DataFrame(oth).sort_values(["cohort", "trait"]), "external_other.tsv")

# blood-cell traits of the missense allele in the largest published blood-count study (Vuckovic et al. 2020)
bt = [{"trait": a["reported_trait"][0], "effect_allele": a["snp_effect_allele"][0], "accession": a["accession_id"],
       "beta": float(a["beta"].split()[0]) * (-1 if "decrease" in a["beta"] else 1), "p_mantissa": a["pvalue_mantissa"],
       "p_exponent": a["pvalue_exponent"], "risk_frequency": a["risk_frequency"]}
      for a in gwascat("rs1339847") if str(a["pubmed_id"]) == "32888494"]
bt += [{"trait": a["reported_trait"][0], "effect_allele": a["snp_effect_allele"][0], "accession": a["accession_id"],
        "beta": float(a["beta"].split()[0]) * (-1 if "decrease" in a["beta"] else 1),
        "p_mantissa": a["pvalue_mantissa"], "p_exponent": a["pvalue_exponent"], "risk_frequency": a["risk_frequency"]}
       for a in gwascat("rs1354034") if str(a["pubmed_id"]) == "32888494"
       and a["reported_trait"][0] in ("Platelet count", "Mean platelet volume")]
write(pd.DataFrame(bt).sort_values(["effect_allele", "p_exponent", "p_mantissa", "trait"]), "blood_traits.tsv")

# ------------------------------------------------------------------ 7. LD and allele pairing in 1000 Genomes
panel = pd.read_csv(DL / "1kg" / "integrated_call_samples_v3.20130502.ALL.panel", sep="\t")
pop = dict(zip(panel["sample"], panel["pop"]))
spop = dict(zip(panel["sample"], panel["super_pop"]))
write(pd.DataFrame([{"n_samples": int(panel["sample"].nunique())}]), "samples_1000g.tsv")  # haps() checks each file


def haps(rs):
    d = json.load(open(DL / "1kg" / f"gt_{rs}.json"))
    out = {}
    for g in d["genotypes"]:
        if not g["sample"].startswith("1000GENOMES:phase_3:"):
            continue
        s = g["sample"].split(":")[-1]
        a = g["genotype"].split("|")
        if len(a) != 2:
            raise ValueError(f"{rs} {s}: unphased genotype {g['genotype']}")
        out[s] = a
    if len(out) != 2504:
        raise ValueError(f"{rs}: {len(out)} phase 3 samples")
    return out


PAIRS = [("rs1339847", "A", "rs4925753", "T"), ("rs1339847", "A", "rs4925749", "A"),
         ("rs1339847", "A", "rs10749636", "A"), ("rs1339847", "A", "rs11204523", "C"),
         ("rs10749636", "A", "rs11204523", "C"), ("rs11204523", "C", "rs9787332", "T"),
         ("rs11204523", "C", "rs12045264", "A"), ("rs11204523", "C", "rs9787213", "T"),
         ("rs10749636", "A", "rs9787332", "T"), ("rs10749636", "A", "rs12045264", "A"),
         ("rs10749636", "A", "rs9787213", "T"), ("rs35340377", "A", "rs11204523", "C"),
         ("rs35340377", "A", "rs1339847", "A")]
GROUPS = {"PJL+BEB": lambda s: pop[s] in ("PJL", "BEB"), "SAS": lambda s: spop[s] == "SAS",
          "EUR": lambda s: spop[s] == "EUR"}
H = {rs: haps(rs) for rs in {p[0] for p in PAIRS} | {p[2] for p in PAIRS}}
ld = []
for r1, a1, r2_, a2 in PAIRS:
    for gname, keep in GROUPS.items():
        x, y = [], []
        for s in sorted(H[r1]):
            if not keep(s):
                continue
            for i in (0, 1):
                x.append(H[r1][s][i] == a1)
                y.append(H[r2_][s][i] == a2)
        x, y = np.array(x, float), np.array(y, float)
        p1, p2, p12 = x.mean(), y.mean(), (x * y).mean()
        dd = p12 - p1 * p2
        r = dd / np.sqrt(p1 * (1 - p1) * p2 * (1 - p2))
        dmax = min(p1 * (1 - p2), (1 - p1) * p2) if dd > 0 else min(p1 * p2, (1 - p1) * (1 - p2))
        ld.append({"snp1": r1, "allele1": a1, "snp2": r2_, "allele2": a2, "population": gname,
                   "n_haplotypes": len(x), "freq1": p1, "freq2": p2, "r": r, "r2": r * r, "dprime": dd / dmax})
write(pd.DataFrame(ld), "ld.tsv")

# ------------------------------------------------------------------ 8. the TRIM58-raising haplotype (same cohort)
reg = st9[(st9.chr == "1") & st9.pos.between(247800000, 247900000) & (st9.pos != LEAD[1])].copy()
ser = reg[["Protein coding gene", "cis/trans", "Variant ID", "OA", "EA", "EAF", "BETA", "LOG10P", "ID LD-proxy",
           "LD proxy"]].copy()
ser["platform"] = "MS"
# TRIM58 by Olink at rs10749636 (ST14), with MS at the same variant
o = st14[(st14.chr == "1") & (st14.pos == 247857146) & (st14["Affinity ID"].str.startswith("TRIM58"))]
assert len(o) == 1
o = o.iloc[0]
extra = pd.DataFrame([{"Protein coding gene": "TRIM58", "cis/trans": "cis", "Variant ID": o["ID"], "EA": o["EA"],
                       "EAF": o["EAF.affinity"], "BETA": o["BETA.affinity"], "LOG10P": o["LOG10P.affinity"],
                       "platform": "Olink"},
                      {"Protein coding gene": "TRIM58", "cis/trans": "cis", "Variant ID": o["ID"], "EA": o["EA"],
                       "EAF": o["EAF.affinity"], "BETA": o["BETA.mass.spec"], "LOG10P": o["LOG10P.mass.spec"],
                       "platform": "MS (look-up)"}])
ser = pd.concat([ser, extra], ignore_index=True)
ser["LD proxy"] = pd.to_numeric(ser["LD proxy"])


def max_r2_repulsion(pa, pb):
    """Largest r2 possible if allele a (freq pa) and allele b (freq pb) were in repulsion (D < 0)."""
    d = min(pa * pb, (1 - pa) * (1 - pb))   # |D| when the two alleles share haplotypes as rarely as their frequencies allow
    return d * d / (pa * (1 - pa) * pb * (1 - pb))


cis = ser[(ser["Protein coding gene"] == "TRIM58") & (ser.platform == "MS")].iloc[0]
ser["max_r2_if_on_other_haplotype"] = [max_r2_repulsion(e, cis.EAF) if (pid == cis["Variant ID"]) else np.nan
                                       for e, pid in zip(ser.EAF, ser["ID LD-proxy"])]
# rows on the TRIM58-raising haplotype: TRIM58 itself and rows the source table tags with the TRIM58 cis lead
ser["on_trim58_haplotype"] = (ser["Protein coding gene"] == "TRIM58") | (ser["ID LD-proxy"] == cis["Variant ID"])
write(ser.sort_values(["Protein coding gene", "platform"]), "allelic_series.tsv")
# fine-mapping posterior inclusion probabilities of the dynein rows on the TRIM58-raising haplotype
pp = reg[reg["Protein coding gene"].isin(DYNEIN1) & (reg["ID LD-proxy"] == cis["Variant ID"])]
write(pp[["Protein coding gene", "Variant ID", "PIP", "Credible set", "Variants in CS"]].sort_values("Protein coding gene"),
      "allelic_series_pip.tsv")

# ------------------------------------------------------------------ 9. TRIM58 domains from UniProt (figure panel A)
up = json.load(open(DL / "uniprot_Q8NG06.json"))
feat = {(f["type"], f.get("description", "")): (f["location"]["start"]["value"], f["location"]["end"]["value"])
        for f in up["features"] if f["type"] in ("Zinc finger", "Coiled coil", "Domain")}
v322 = [f for f in up["features"] if f["type"] == "Natural variant" and "rs1339847" in f.get("description", "")]
if len(v322) != 1 or v322[0]["alternativeSequence"] != {"originalSequence": "V", "alternativeSequences": ["I"]}:
    raise ValueError("UniProt Q8NG06: expected one V>I natural variant for rs1339847")
dom = [("length", 1, up["sequence"]["length"]), ("ring", *feat[("Zinc finger", "RING-type")]),
       ("bbox", *feat[("Zinc finger", "B box-type")]), ("coiled_coil", *feat[("Coiled coil", "")]),
       ("pry_spry", *feat[("Domain", "B30.2/SPRY")]),
       ("rs1339847_residue", v322[0]["location"]["start"]["value"], v322[0]["location"]["end"]["value"])]
write(pd.DataFrame(dom, columns=["feature", "start", "end"]), "trim58_uniprot.tsv")
