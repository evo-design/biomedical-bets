"""Citrate and glucose effects of citrate-lowering variation near FAM234A and at ANKH.

Reads the files fetched by fetch_data.sh (DATA/citrate-glucose-split/dl/) and writes results/:
  variants.tsv          per-allele effects on glucose, HbA1c, MCH and type 2 diabetes (Pan-UK Biobank, European
                        ancestry), fasting and two-hour glucose (MAGIC, European) and citrate (fine-mapping and exome
                        GWAS), each oriented to the citrate-lowering allele
  burden.tsv            gene burden results (Genebass pLoF; All of Us pLoF, meta-analysis, maximum allele frequency 1%)
                        for FAM234A, ANKH and SLC13A5 on glucose, HbA1c and red-cell traits, with citrate burden
                        effects from the supplementary gene-burden table
  scan_family.tsv       the fine-mapped citrate signals in the three regions examined (the multiple-testing family)
  summary.json          derived values (difference tests, ranks, sample sizes)
"""
import json
import sys
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
RES.mkdir(exist_ok=True)
DL = DATA / "citrate-glucose-split" / "dl"

# variant: (label, chrom, GRCh37 position, ref, alt, citrate-lowering allele)
VAR = {"rs190196077": ("FAM234A region (intron)", "16", 306160, "G", "A", "A"),
       "rs17250977": ("ANKH (intron)", "5", 14753745, "A", "G", "G"),
       "rs146886108": ("ANKH p.Arg187Gln", "5", 14751305, "C", "T", "T")}
PANUKB = {"glucose": "biomarkers-30740-both_sexes-irnt", "hba1c": "biomarkers-30750-both_sexes-irnt",
          "mch": "continuous-30050-both_sexes-irnt", "t2d_e11": "icd10-E11-both_sexes"}
S = {}
rows = []


def add(rs, source, trait, b, se, p, n=np.nan, af=np.nan, note=""):
    rows.append(dict(rsid=rs, label=VAR[rs][0], source=source, trait=trait, beta=b, se=se, p=p, n=n, eaf=af,
                     note=note))


# ---------------------------------------------------------------- Pan-UK Biobank, European ancestry (GRCh37)
for trait, f in PANUKB.items():
    d = pd.read_csv(DL / "panukb" / f"{f}.regions.tsv", sep="\t", dtype={"chr": str}, na_values=["NA"])
    for rs, (lab, ch, pos, ref, alt, low) in VAR.items():
        r = d[(d.chr == ch) & (d.pos == pos) & (d.ref == ref) & (d.alt == alt)]
        if len(r) != 1:
            raise RuntimeError(f"Pan-UKB {trait} {rs}: {len(r)} rows")
        r = r.iloc[0]
        if pd.isna(r.beta_EUR):
            raise RuntimeError(f"Pan-UKB {trait} {rs}: no European estimate")
        sign = 1 if low == alt else -1
        af = r.af_EUR if "af_EUR" in d else r.af_controls_EUR
        add(rs, "Pan-UKB EUR", trait, sign * r.beta_EUR, r.se_EUR, 10 ** -r.neglog10_pval_EUR,
            af=af if sign == 1 else 1 - af, note=f"low_confidence={r.low_confidence_EUR}")

# ---------------------------------------------------------------- MAGIC 2021, European (GRCh37)
for trait, f in [("fasting_glucose", "FG_points.tsv"), ("glucose_2h", "2hGlu_points.tsv")]:
    d = pd.read_csv(DL / "magic" / f, sep="\t")
    for rs, (lab, ch, pos, ref, alt, low) in VAR.items():
        r = d[d.variant == rs]
        if len(r) != 1:
            raise RuntimeError(f"MAGIC {trait} {rs}: {len(r)} rows")
        r = r.iloc[0]
        if {r.effect_allele, r.other_allele} != {ref, alt}:
            raise RuntimeError(f"MAGIC {trait} {rs}: alleles {r.effect_allele}/{r.other_allele}")
        sign = 1 if r.effect_allele == low else -1
        add(rs, "MAGIC EUR", trait, sign * r.beta, r.standard_error, r.p_value, n=r.sample_size,
            af=r.effect_allele_frequency if sign == 1 else 1 - r.effect_allele_frequency)

# ---------------------------------------------------------------- citrate: fine-mapping table (Supplementary Table 5)
wb = openpyxl.load_workbook(DL / "supp" / "41588_2025_2355_MOESM4_ESM.xlsx", read_only=True)
st5 = None
glu_signal = None
cit_all = []  # every fine-mapped citrate signal in ST5: (region, rsid, chrom, GRCh37 position, pip)
for i, row in enumerate(wb["ST5"].iter_rows(values_only=True)):
    if i == 2:
        hdr = list(row)
        continue
    if i < 3:
        continue
    rec = dict(zip(hdr, row))
    if rec["pheno"] == "Citrate":
        cit_all.append((rec["region"], rec["rsid"], int(str(rec["chrom"])), int(rec["genpos"]), float(rec["pip"])))
    if rec["pheno"] == "Citrate" and rec["rsid"] in VAR:
        rs = rec["rsid"]
        lab, ch, pos, ref, alt, low = VAR[rs]
        if (str(rec["chrom"]), int(rec["genpos"])) != (ch, pos) or rec["allele1"] != alt:
            raise RuntimeError(f"ST5 {rs}: unexpected position or allele {rec}")
        sign = 1 if low == alt else -1
        add(rs, "fine-mapping (ST5)", "citrate", sign * rec["beta_marginal"], rec["se_marginal"],
            10 ** -rec["pval_marginal"], af=rec["a1freq"], note=f"pip={rec['pip']:.6g}")
        if rs == "rs190196077":
            S["st5_fam_pip"] = float(rec["pip"])
            S["st5_fam_region"] = rec["region"]
    if rec["pheno"] == "Glucose" and str(rec["chrom"]) == "16" and 200000 <= int(rec["genpos"]) <= 400000:
        glu_signal = rec
if glu_signal is None:
    raise RuntimeError("no fine-mapped glucose signal in chr16:200-400 kb in ST5")
S.update(st5_glucose_id=glu_signal["rsid"], st5_glucose_pos=int(glu_signal["genpos"]),
         st5_glucose_pip=float(glu_signal["pip"]), st5_glucose_beta=float(glu_signal["beta_marginal"]),
         st5_glucose_region=glu_signal["region"])

# Multiple-testing family for the opposed-direction test: every pair of fine-mapped citrate signals in ST5 within the
# three regions examined (each region is the ST5 fine-mapping region holding the anchor variant), times the ten
# outcomes looked up for them. The family does not count the choice of regions.
SCAN_ANCHORS = {"FAM234A region": "rs190196077", "SLC13A5": "rs218690", "ANKH": "rs17250977"}
SCAN_OUTCOMES = ["Pan-UKB glucose", "Pan-UKB HbA1c", "Pan-UKB mean corpuscular hemoglobin",
                 "Pan-UKB mean corpuscular volume", "Pan-UKB alanine aminotransferase", "Pan-UKB type 2 diabetes (E11)",
                 "MAGIC fasting glucose", "MAGIC two-hour glucose", "MAGIC fasting insulin", "MAGIC HbA1c"]
cit = pd.DataFrame(cit_all, columns=["region", "rsid", "chrom", "pos_grch37", "pip"])
scan_regions = {}
for name, rs in SCAN_ANCHORS.items():
    r = cit[cit.rsid == rs]
    if len(r) != 1:
        raise RuntimeError(f"ST5: {len(r)} citrate rows for scan anchor {rs}")
    scan_regions[r.region.iloc[0]] = name
fam = cit[cit.region.isin(scan_regions)].copy()
fam.insert(0, "region_name", fam.region.map(scan_regions))
fam = fam.sort_values(["chrom", "pos_grch37"]).reset_index(drop=True)
fam.to_csv(RES / "scan_family.tsv", sep="\t", index=False, float_format="%.6g")
n_scan = len(fam)
S.update(scan_n_variants=n_scan, scan_n_pairs=n_scan * (n_scan - 1) // 2, scan_outcomes=SCAN_OUTCOMES,
         scan_n_outcomes=len(SCAN_OUTCOMES), scan_factor=n_scan * (n_scan - 1) // 2 * len(SCAN_OUTCOMES))

# citrate burden (Supplementary Table 8, PGS-adjusted estimate of the strongest mask)
burden_citrate = {}
for i, row in enumerate(wb["ST8"].iter_rows(values_only=True)):
    if i == 2:
        hdr8 = list(row)
        continue
    if i < 3:
        continue
    rec = dict(zip(hdr8, row))
    if rec["NMR measure"] == "Citrate" and rec["GENE"] in ("FAM234A", "ANKH", "SLC13A5"):
        burden_citrate[rec["GENE"]] = dict(beta=float(rec["BETA.pgs"]), se=float(rec["SE.pgs"]),
                                           log10p=float(rec["LOG10P.pgs.mask"]), mask=rec["Strongest mask"],
                                           effector=rec["candidate.gene.classifier"])
wb.close()
if set(burden_citrate) != {"FAM234A", "ANKH", "SLC13A5"}:
    raise RuntimeError(f"ST8 citrate rows found: {sorted(burden_citrate)}")

# citrate: exome-wide GWAS (ANKH p.Arg187Gln)
d = pd.read_csv(DL / "gwascat" / "GCST90497196_points.tsv", sep="\t")
r = d[d.rsid == "rs146886108"]
if len(r) != 1:
    raise RuntimeError("GCST90497196: rs146886108 row missing")
r = r.iloc[0]
if (r.effect_allele, r.other_allele) != ("T", "C"):
    raise RuntimeError("GCST90497196: unexpected alleles")
add("rs146886108", "exome GWAS (GCST90497196)", "citrate", r.beta, r.standard_error, r.p_value, n=r.n,
    af=r.effect_allele_frequency)

V = pd.DataFrame(rows)
V.to_csv(RES / "variants.tsv", sep="\t", index=False, float_format="%.6g")
print(V.drop(columns="label").to_string())


def get(rs, source, trait):
    r = V[(V.rsid == rs) & (V.source.str.startswith(source)) & (V.trait == trait)]
    if len(r) != 1:
        raise RuntimeError(f"missing {rs} {source} {trait}")
    return r.iloc[0]


for trait, src in [("glucose", "Pan-UKB"), ("hba1c", "Pan-UKB"), ("fasting_glucose", "MAGIC")]:
    a, b = get("rs190196077", src, trait), get("rs17250977", src, trait)
    z = (a.beta - b.beta) / np.hypot(a.se, b.se)
    S[f"diff_{trait}_z"] = float(z)
    S[f"diff_{trait}_p"] = float(2 * norm.sf(abs(z)))
    S[f"iu_{trait}_p"] = float(max(a.p, b.p)) if np.sign(a.beta) != np.sign(b.beta) else 1.0
S["iu_glucose_p_corrected"] = min(1.0, S["scan_factor"] * S["iu_glucose_p"])

# ---------------------------------------------------------------- gene burden: Genebass and All of Us
GENES = ["FAM234A", "ANKH", "SLC13A5"]
meta = json.loads((DL / "api" / "aou_analyses_meta.json").read_text())
meta = pd.DataFrame(meta["data"] if isinstance(meta, dict) else meta)
meta["analysis_id"] = meta.analysis_id.astype(str)
desc = meta.set_index("analysis_id").description.to_dict()
ncase = meta.set_index("analysis_id").n_cases.to_dict()
AOU = {"glucose": "3004501", "hba1c": "3004410", "mcv": "3023599", "mch": "3012030"}
for k, v in AOU.items():
    S[f"aou_desc_{k}"] = desc[v]
S["aou_n_glucose"] = int(ncase[AOU["glucose"]])
S["aou_n_hba1c"] = int(ncase[AOU["hba1c"]])

brows = []
for g in GENES:
    gb = pd.DataFrame(json.loads((DL / "api" / f"genebass_phewas_{g}_pLoF.json").read_text())["phewas"])
    for trait, code in [("glucose", "30740"), ("hba1c", "30750"), ("mcv", "30040"), ("mch", "30050")]:
        r = gb[(gb.phenocode.astype(str) == code) & (gb.modifier == "irnt") & (gb.pheno_sex == "both_sexes")]
        if len(r) != 1:
            raise RuntimeError(f"Genebass {g} {trait}: {len(r)} rows")
        r = r.iloc[0]
        brows.append(dict(gene=g, source="Genebass pLoF", trait=trait, p=r.Pvalue_Burden,
                          direction="positive" if r.BETA_Burden > 0 else "negative", beta=r.BETA_Burden,
                          n_variants=int(r.total_variants), mac=np.nan))
    if g == "FAM234A":
        gs = gb.dropna(subset=["Pvalue_Burden"]).sort_values("Pvalue_Burden").reset_index(drop=True)
        S["gb_fam_n_tests"] = int(len(gs))
        top = gs.iloc[0]
        S["gb_fam_top_trait"] = f"{top.trait_type}-{top.phenocode}-{top.modifier}"
        S["gb_fam_glucose_rank"] = int(gs.index[(gs.phenocode.astype(str) == "30740") & (gs.modifier == "irnt")][0]) + 1
    aou = pd.DataFrame(json.loads((DL / "api" / f"aou_phewas_{g}.json").read_text())["data"])
    aou["analysis_id"] = aou.analysis_id.astype(str)
    for ann in ["pLoF", "synonymous"]:
        for trait, aid in AOU.items():
            if ann == "synonymous" and g != "FAM234A":
                continue
            r = aou[(aou.annotation == ann) & (aou.ancestry_group == "meta") & (aou.analysis_id == aid) &
                    (aou.max_maf == 0.01)]
            if len(r) != 1:
                raise RuntimeError(f"AoU {g} {ann} {trait}: {len(r)} rows")
            r = r.iloc[0]
            brows.append(dict(gene=g, source=f"All of Us {ann}", trait=trait, p=r.pvalue_burden,
                              direction=r.burden_direction, beta=np.nan, n_variants=np.nan, mac=int(r.mac)))
B = pd.DataFrame(brows)
B["z"] = norm.isf(B.p / 2) * np.where(B.direction == "positive", 1, -1)
for g, c in burden_citrate.items():
    B = pd.concat([B, pd.DataFrame([dict(gene=g, source="Citrate burden (ST8)", trait="citrate",
                                         p=10 ** -c["log10p"], direction="positive" if c["beta"] > 0 else "negative",
                                         beta=c["beta"], z=c["beta"] / c["se"])])], ignore_index=True)
    S[f"st8_{g}_mask"] = c["mask"]
    S[f"st8_{g}_effector"] = c["effector"]
B.to_csv(RES / "burden.tsv", sep="\t", index=False, float_format="%.6g")
print(B.to_string())

(RES / "summary.json").write_text(json.dumps(S, indent=1, sort_keys=True) + "\n")
print(json.dumps(S, indent=1, sort_keys=True))
