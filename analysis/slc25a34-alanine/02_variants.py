"""Step 02: single-variant evidence for SLC25A34 R233W (rs150136696, GRCh38 1:15738693 C>T) and the common
alanine-raising variant rs3817269 (1:15729869 G>A).

Writes
  results/exwas_variants.tsv      rare SLC25A34 variants in the UK Biobank exome-wide alanine file, with VEP class
  results/exwas_classes.tsv       inverse-variance-weighted mean effect per variant class
  results/region_alanine.tsv      alanine association across chr1:15.60-15.90 Mb, UK Biobank and the meta-analysis
  results/r233w_metabolites.tsv   R233W in UK Biobank burden context, the meta-analysis, and METSIM, by measure
  results/r233w_freq.tsv          R233W allele frequency by gnomAD exome population
  results/finngen.tsv             R233W in 12 FinnGen endpoints, rs3817269 in type 2 diabetes, Pan-UKB T2D
  results/variants_summary.json   values used by 05_numbers.py
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
DL = DATA / "slc25a34-alanine" / "dl"
RES = HERE / "results"
RES.mkdir(exist_ok=True)
R233W = "1_15738693_C_T"
COMMON = "1_15729869_G_A"  # rs3817269; A is the effect (alternate) allele
GENE = (15736258, 15741392)  # SLC25A34 exons span (GRCh38) used to keep gene variants
summary = {}


def ssf(path):
    """Read a harmonized GWAS-SSF region file; return chr_pos_ref_alt id, beta, se, p, eaf oriented to the alt."""
    d = pd.read_csv(path, sep="\t", dtype=str)
    if len(d) == 0:
        raise RuntimeError(f"empty {path}")
    if "hm_variant_id" in d.columns and d["hm_variant_id"].notna().any():
        vid = d["hm_variant_id"]
    else:
        vid = d["chromosome"] + "_" + d["base_pair_location"] + "_" + d["other_allele"] + "_" + d["effect_allele"]
    out = pd.DataFrame({"vid": vid, "pos": d["base_pair_location"].astype(int),
                        "beta": d["beta"].astype(float), "se": d["standard_error"].astype(float),
                        "eaf": pd.to_numeric(d.get("effect_allele_frequency"), errors="coerce")})
    if "n" in d.columns:
        out["n"] = pd.to_numeric(d["n"], errors="coerce")
    if "p_value" in d.columns:
        out["p"] = pd.to_numeric(d["p_value"], errors="coerce")
    else:
        out["p"] = 10 ** -pd.to_numeric(d["neg_log_10_p_value"], errors="coerce")
    ea_is_alt = d["effect_allele"] == out.vid.str.split("_").str[3]
    if ea_is_alt.mean() < 0.95:
        raise RuntimeError(f"effect allele is not the alt allele for most rows of {path}")
    out = out[ea_is_alt].copy()
    out["z"] = out.beta / out.se
    out["mlog10p"] = -np.log10(out.p.clip(lower=1e-300))
    return out.drop_duplicates("vid").reset_index(drop=True)


# ------------------------------------------------------------------ UK Biobank exome-wide single variants, by class
ex = ssf(DL / "gwascat" / "GCST90497090_exwas_alanine.tsv")
ex = ex[(ex.pos >= GENE[0]) & (ex.pos <= GENE[1])].copy()
vep = json.load(open(DL / "ensembl" / "vep_exwas.json"))
ann = {}
for a in vep:
    tc = [t for t in a.get("transcript_consequences", []) if t.get("gene_symbol") == "SLC25A34" and t.get("canonical") == 1]
    if not tc:
        continue
    t = tc[0]
    am = t.get("alphamissense") if isinstance(t.get("alphamissense"), dict) else {}
    ann[a["id"]] = {"csq": ",".join(t.get("consequence_terms", [])), "aa": t.get("amino_acids"),
                    "prot_pos": t.get("protein_start"), "sift": t.get("sift_prediction"),
                    "polyphen": t.get("polyphen_prediction"), "am_class": am.get("am_class"),
                    "am_score": am.get("am_pathogenicity")}
A = pd.DataFrame.from_dict(ann, orient="index")
ex = ex.join(A, on="vid")
LOF = ("stop_gained", "frameshift_variant", "splice_donor_variant", "splice_acceptor_variant", "start_lost")


def cls(r):
    c = str(r.csq)
    if r.vid == R233W:
        return "R233W"
    if any(x in c for x in LOF):
        return "pLoF"
    if "missense_variant" in c:
        dam = str(r.sift).startswith("deleterious") or str(r.polyphen) in ("probably_damaging", "possibly_damaging")
        return "missense_damaging" if dam else "missense_benign"
    if "synonymous_variant" in c:
        return "synonymous"
    return "other"


ex["cls"] = ex.apply(cls, axis=1)
rare = ex[ex.eaf < 0.01].copy()
rare = rare.sort_values("pos").reset_index(drop=True)
rare.to_csv(RES / "exwas_variants.tsv", sep="\t", index=False, float_format="%.6g")


def ivw(x):
    w = 1 / x.se ** 2
    b = float((w * x.beta).sum() / w.sum())
    se = float(1 / np.sqrt(w.sum()))
    return {"n_var": int(len(x)), "beta": b, "se": se, "z": b / se, "p": float(2 * stats.norm.sf(abs(b / se))),
            "carriers_approx": float(2 * (x.eaf * x.n).sum())}   # per-variant n from the exome-wide file


cl = {k: ivw(g) for k, g in rare.groupby("cls")}
cl["missense_damaging_with_R233W"] = ivw(rare[rare.cls.isin(["missense_damaging", "R233W"])])
C = pd.DataFrame(cl).T.reset_index().rename(columns={"index": "class"}).sort_values("class")
C.to_csv(RES / "exwas_classes.tsv", sep="\t", index=False, float_format="%.6g")
summary["exwas_classes"] = cl
r = ex[ex.vid == R233W].iloc[0]
summary["ukb_exwas_r233w"] = {"beta": r.beta, "se": r.se, "p": r.p, "eaf": r.eaf, "n": int(r.n), "sift": r.sift,
                              "polyphen": r.polyphen,
                              "am_score": r.am_score, "am_class": r.am_class}
summary["n_rare_variants"] = int(len(rare))

# ------------------------------------------------------------------ alanine across the region
ukb = ssf(DL / "gwascat" / "GCST90497095_gwas_alanine.tsv")
meta = ssf(DL / "gwascat" / "GCST90301943_meta_alanine.tsv")
reg = pd.concat([ukb.assign(study="ukb_gwas"), meta.assign(study="meta")])
reg = reg.sort_values(["study", "pos", "vid"])
reg.to_csv(RES / "region_alanine.tsv", sep="\t", index=False, float_format="%.6g")
for name, d in [("ukb_gwas", ukb), ("meta", meta)]:
    lead = d.loc[d.mlog10p.idxmax()]
    rw = d[d.vid == R233W]
    cm = d[d.vid == COMMON]
    summary[f"region_{name}"] = {
        "n_variants": int(len(d)), "lead_vid": lead.vid, "lead_mlog10p": float(lead.mlog10p),
        "lead_beta": float(lead.beta), "lead_eaf": float(lead.eaf),
        "r233w": {k: float(rw.iloc[0][k]) for k in ["beta", "se", "p", "eaf", "z"]} if len(rw) else None,
        "common": {k: float(cm.iloc[0][k]) for k in ["beta", "se", "p", "eaf", "z"]} if len(cm) else None}
    # rank of R233W among variants by p
    if len(rw):
        summary[f"region_{name}"]["r233w_rank"] = int((d.mlog10p > rw.iloc[0].mlog10p).sum() + 1)


def r2_max(p1, p2):
    """Upper bound on r^2 between two biallelic variants with minor-allele frequencies p1 < p2."""
    p1, p2 = sorted([min(p1, 1 - p1), min(p2, 1 - p2)])
    return p1 * (1 - p2) / ((1 - p1) * p2)


# R233W is rare and absent from the imputed UK Biobank file, so its UK Biobank frequency comes from the exome file
summary["r2_max_ukb"] = r2_max(summary["ukb_exwas_r233w"]["eaf"], summary["region_ukb_gwas"]["common"]["eaf"])
summary["r2_max_meta"] = r2_max(summary["region_meta"]["r233w"]["eaf"], summary["region_meta"]["common"]["eaf"])

# ------------------------------------------------------------------ R233W across measures: burden, meta, METSIM
TRAITS = ["alanine", "pyruvate", "lactate", "glutamine", "glycine", "citrate", "3-hydroxybutyrate", "acetone",
          "glucose", "creatinine", "histidine", "isoleucine", "leucine", "valine"]
BURDEN_NAME = {"alanine": "Alanine levels", "pyruvate": "Pyruvate levels", "lactate": "Lactate levels",
               "glutamine": "Glutamine levels", "glycine": "Glycine levels", "citrate": "Citrate levels",
               "3-hydroxybutyrate": "3-Hydroxybutyrate levels", "acetone": "Acetone levels",
               "glucose": "Glucose levels", "creatinine": "Creatinine levels", "histidine": "Histidine levels",
               "isoleucine": "Isoleucine levels", "leucine": "Leucine levels", "valine": "Valine levels"}
bt = pd.read_csv(RES / "burden_by_trait.tsv", sep="\t").set_index("trait")
metsim = json.load(open(DL / "metsim" / "r233w.json"))
if metsim["pos"] != 15738693 or metsim["alt"] != "T":
    raise RuntimeError("unexpected METSIM variant")
ph = pd.DataFrame(metsim["phenos"])
ph["name"] = ph.phenostring.str.lower()
rows = []
for t in TRAITS:
    row = {"trait": t}
    b = bt.loc[BURDEN_NAME[t]]
    row.update({"ukb_burden_beta": b["beta_M4b.0.005"], "ukb_burden_se": b["se_M4b.0.005"],
                "ukb_burden_z": b["z_M4b.0.005"], "ukb_burden_p": 10 ** -b["mlog10p_M4b.0.005"]})
    if t == "alanine":
        m = meta[meta.vid == R233W]
    else:
        f = next((DL / "gwascat").glob(f"*_meta_{t}.tsv"))
        m = ssf(f)
        m = m[m.vid == R233W]
    if len(m) != 1:
        raise RuntimeError(f"meta-analysis row for R233W missing for {t}")
    m = m.iloc[0]
    row.update({"meta_beta": m.beta, "meta_se": m.se, "meta_z": m.z, "meta_p": m.p, "meta_eaf": m.eaf})
    hit = ph[ph.name == t]
    if t == "3-hydroxybutyrate":
        hit = ph[ph.name.str.startswith("3-hydroxybutyrate")]
    if len(hit):
        h = hit.iloc[0]
        row.update({"metsim_beta": h.beta, "metsim_se": h.sebeta, "metsim_p": h.pval, "metsim_n": h.num_samples,
                    "metsim_name": h.phenostring})
    rows.append(row)
M = pd.DataFrame(rows)
M.to_csv(RES / "r233w_metabolites.tsv", sep="\t", index=False, float_format="%.6g")
top = ph.sort_values("pval").head(5)
summary["metsim_top"] = top[["phenostring", "beta", "sebeta", "pval", "num_samples"]].to_dict(orient="records")
summary["metsim_n_measures"] = int(len(ph))
summary["metsim_alanine_rank"] = int((ph.pval < float(ph[ph.name == "alanine"].pval.iloc[0])).sum() + 1)
# metabolites in METSIM the carrier is proposed to move (descriptive)
for nm in ["phosphoenolpyruvate", "oxaloacetate", "aspartate", "alpha-ketoglutarate", "malate"]:
    h = ph[ph.name == nm]
    summary[f"metsim_{nm}"] = None if len(h) == 0 else {"beta": float(h.beta.iloc[0]), "p": float(h.pval.iloc[0])}

# ------------------------------------------------------------------ allele frequency by gnomAD exome population
v = json.load(open(DL / "ensembl" / "rs150136696.json"))
fr = [{"population": p["population"], "frequency": p["frequency"], "allele_count": p["allele_count"]}
      for p in v["populations"] if p["population"].startswith("gnomADe:") and p["allele"] == "T"]
F = pd.DataFrame(fr).sort_values("population").reset_index(drop=True)
F.to_csv(RES / "r233w_freq.tsv", sep="\t", index=False, float_format="%.6g")
fq = dict(zip(F.population, F.frequency))
summary["gnomad"] = {"fin": fq["gnomADe:fin"], "nfe": fq["gnomADe:nfe"], "all": fq["gnomADe:ALL"],
                     "fin_over_nfe": fq["gnomADe:fin"] / fq["gnomADe:nfe"]}

# ------------------------------------------------------------------ FinnGen R12 and Pan-UKB
man = pd.read_csv(DL / "finngen" / "finngen_R12_manifest.tsv", sep="\t").set_index("phenocode")
fg = []
for f in sorted((DL / "finngen").glob("*_r233w.tsv")):
    ep = f.name[:-len("_r233w.tsv")]
    d = pd.read_csv(f, sep="\t", dtype=str)
    d = d[(d["ref"] == "C") & (d["alt"] == "T")]
    if len(d) != 1:
        raise RuntimeError(f"FinnGen {ep}: {len(d)} rows for R233W")
    x = d.iloc[0]
    b, se = float(x.beta), float(x.sebeta)
    fg.append({"endpoint": ep, "name": man.loc[ep, "phenotype"], "n_cases": int(man.loc[ep, "num_cases"]),
               "n_controls": int(man.loc[ep, "num_controls"]), "af": float(x.af_alt), "beta": b, "se": se,
               "p": float(x.pval), "OR": math.exp(b), "OR_lo": math.exp(b - 1.96 * se), "OR_hi": math.exp(b + 1.96 * se)})
FG = pd.DataFrame(fg).sort_values("p").reset_index(drop=True)
d = pd.read_csv(DL / "finngen" / "T2D_rs3817269.tsv", sep="\t", dtype=str)
d = d[(d["ref"] == "G") & (d["alt"] == "A")].iloc[0]
summary["finngen_t2d_rs3817269"] = {"beta": float(d.beta), "se": float(d.sebeta), "p": float(d.pval), "af": float(d.af_alt)}
pu = pd.read_csv(DL / "panukb" / "phecode-250.2_r233w.tsv", sep="\t", dtype=str)
pu = pu[(pu["ref"] == "C") & (pu["alt"] == "T")].iloc[0]
summary["panukb_t2d"] = {"beta": float(pu.beta_EUR), "se": float(pu.se_EUR), "af_cases": float(pu.af_cases_EUR),
                         "af_controls": float(pu.af_controls_EUR),
                         "p": float(10 ** -float(pu.neglog10_pval_EUR))}
FG.to_csv(RES / "finngen.tsv", sep="\t", index=False, float_format="%.6g")
summary["finngen_n_endpoints"] = int(len(FG))
json.dump(summary, open(RES / "variants_summary.json", "w"), indent=1, sort_keys=True, default=float)
print(C.to_string(index=False))
print(M[["trait", "ukb_burden_z", "meta_beta", "meta_p", "metsim_beta", "metsim_p"]].to_string(index=False))
print(FG[["endpoint", "n_cases", "OR", "OR_lo", "OR_hi", "p"]].to_string(index=False))
print(json.dumps({k: summary[k] for k in ["region_ukb_gwas", "region_meta", "r2_max_ukb", "r2_max_meta", "gnomad",
                                          "finngen_t2d_rs3817269", "panukb_t2d"]}, indent=1, default=float))
