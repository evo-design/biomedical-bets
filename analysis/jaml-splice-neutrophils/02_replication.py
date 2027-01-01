"""Step 2. Replication and allele checks outside UK Biobank.

  MVP (Million Veteran Program, European ancestry; GWAS Catalog harmonised summary statistics): neutrophil count
    (minimum, GCST90475532, the primary file; mean, GCST90475529) for the splice-acceptor allele rs141143931 and
    for Arg119His. Expected z if the true effect were half the UK Biobank single-variant estimate: 0.5 x |beta_UKB| / SE.
  FinnGen R12 (neutrophils 3013650, white cells 3010813): the frameshift rs776782688 (the JAML truncating allele looked
    up there; other rows of the region file are not annotated), its expected z under the same halving rule applied to
    the burden (0.5 x 25 x |burden beta| / SE, where 25 converts the burden beta to a per-copy effect), and whether
    rs141143931 is present at all. The factor 25 is
    checked against the data: the splice allele's per-copy neutrophil beta over the neutrophil pLoF burden beta must lie
    within 0.5 of it.
  Ensembl VEP (LOFTEE, gnomAD v4 exome frequencies) for the three alleles; the JAML canonical transcript (exon sizes,
  frame); UniProt topology; Human Protein Atlas blood-lineage RNA.

Outputs (results/): mvp.tsv, burden_scaling.tsv, finngen.tsv, finngen_coverage.tsv, allele_annotation.tsv,
  jaml_exons.tsv, uniprot_features.tsv, hpa_blood_lineage.tsv
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, RES, write_tsv  # noqa: E402

named = pd.read_csv(RES / "ukb_named_variants.tsv", sep="\t").set_index("variant_id")
burden = pd.read_csv(RES / "ukb_burden.tsv", sep="\t", dtype={"phenocode": str})
pl = burden[burden["mask"] == "pLoF"].set_index("phenocode")

ALLELES = {"rs141143931": dict(gb="11-118196822-C-G", pos=118196822, ref="C", alt="G", label="splice acceptor"),
           "rs143034248": dict(gb="11-118210555-C-T", pos=118210555, ref="C", alt="T", label="Arg119His"),
           "rs776782688": dict(gb="11-118194372-CA-C", pos=118194372, ref="CA", alt="C", label="FinnGen frameshift")}

# ------------------------------------------------------------------ MVP
rows = []
for gcst, stat in (("GCST90475532", "minimum"), ("GCST90475529", "mean")):
    m = pd.read_csv(DL / "mvp" / f"{gcst}_JAML.tsv", sep="\t", dtype={"chromosome": str})
    for rs in ("rs141143931", "rs143034248"):
        a = ALLELES[rs]
        r = m[(m.base_pair_location == a["pos"]) & (((m.effect_allele == a["alt"]) & (m.other_allele == a["ref"]))
                                                   | ((m.effect_allele == a["ref"]) & (m.other_allele == a["alt"])))]
        if len(r) != 1:
            raise RuntimeError(f"{len(r)} MVP rows for {rs} in {gcst}")
        r = r.iloc[0]
        sign = 1 if r.effect_allele == a["alt"] else -1     # express per copy of the minor (alt) allele
        b, se = sign * float(r.beta), float(r.standard_error)
        eaf = float(r.effect_allele_frequency) if sign == 1 else 1 - float(r.effect_allele_frequency)
        ukb_b = float(named.loc[a["gb"], "beta_neut"])
        rows.append(dict(gcst=gcst, statistic=stat, rsid=rs, allele=a["label"], beta=b, se=se, z=b / se,
                         p=float(r.p_value), p_one_sided_ukb_direction=float(norm.sf(np.sign(ukb_b) * b / se)),
                         alt_freq=eaf, n=int(r.n), imputation_r2=float(r.r2), ukb_beta=ukb_b,
                         expected_z_half=0.5 * abs(ukb_b) / se))
mvp = pd.DataFrame(rows)
write_tsv(mvp, RES / "mvp.tsv")

# ------------------------------------------------------------------ burden-to-allele factor
# The FinnGen expected z scales the UK Biobank neutrophil burden beta by 25 (burden beta to per-copy effect).
# Check it against the data: splice allele per-copy beta / pLoF burden beta, neutrophil count.
BURDEN_FACTOR = 25
spl_b = float(named.loc[ALLELES["rs141143931"]["gb"], "beta_neut"])
bur_b = float(pl.loc["30140", "beta_burden"])
ratio = spl_b / bur_b
if abs(ratio - BURDEN_FACTOR) > 0.5:
    raise RuntimeError(f"splice/burden beta ratio {ratio:.3f} is not within 0.5 of the factor {BURDEN_FACTOR}")
write_tsv(pd.DataFrame([dict(trait="neut", splice_beta=spl_b, burden_beta=bur_b, ratio=ratio,
                             factor_used=BURDEN_FACTOR)]), RES / "burden_scaling.tsv")

# ------------------------------------------------------------------ FinnGen
rows = []
for ph, code, trait in (("3013650", "30140", "neut"), ("3010813", "30000", "wbc")):
    f = pd.read_csv(DL / "finngen" / f"finngen_R12_{ph}_JAML.tsv", sep="\t", dtype={"#chrom": str})
    for rs, a in ALLELES.items():
        r = f[(f.pos == a["pos"]) & (f.ref == a["ref"]) & (f.alt == a["alt"])]
        if len(r) > 1:
            raise RuntimeError(f"duplicate FinnGen rows for {rs}")
        if len(r) == 0:
            rows.append(dict(fg_pheno=ph, trait=trait, rsid=rs, allele=a["label"], present=False))
            continue
        r = r.iloc[0]
        d = dict(fg_pheno=ph, trait=trait, rsid=rs, allele=a["label"], present=True, beta=float(r.beta),
                 se=float(r.sebeta), z=float(r.beta / r.sebeta), p=float(r.pval), af=float(r.af_alt))
        if rs == "rs776782688":   # signed: negative where the UK Biobank burden lowers the count
            d["expected_z_half_burden"] = (0.5 * BURDEN_FACTOR * float(pl.loc[code, "beta_burden"])
                                           / float(r.sebeta))
        rows.append(d)
fg = pd.DataFrame(rows)
write_tsv(fg, RES / "finngen.tsv")
# rows within 1 kb of the splice allele, to show that the region is covered
cov = []
for ph in ("3013650", "3010813"):
    f = pd.read_csv(DL / "finngen" / f"finngen_R12_{ph}_JAML.tsv", sep="\t")
    cov.append(dict(fg_pheno=ph, n_rows_region=len(f), n_rows_within_1kb_of_splice=int((abs(f.pos - 118196822) <= 1000).sum())))
write_tsv(pd.DataFrame(cov), RES / "finngen_coverage.tsv")

# ------------------------------------------------------------------ VEP annotation and gnomAD frequencies
rows = []
for rs, a in ALLELES.items():
    o = json.load(open(DL / "ensembl" / f"vep_{rs}.json"))
    if len(o) != 1:
        raise RuntimeError(f"unexpected VEP output for {rs}")
    o = o[0]
    tc = [t for t in o.get("transcript_consequences", []) if t.get("mane_select")]
    if len(tc) != 1:
        raise RuntimeError(f"no unique MANE consequence for {rs}")
    tc = tc[0]
    co = [c for c in o.get("colocated_variants", []) if c.get("id") == rs]
    if len(co) != 1:
        raise RuntimeError(f"{rs} not among colocated variants")
    fr = list(co[0]["frequencies"].values())[0]
    rows.append(dict(rsid=rs, allele=a["label"], transcript=tc["transcript_id"],
                     consequence=",".join(tc["consequence_terms"]), hgvsc=tc.get("hgvsc", ""),
                     hgvsp=tc.get("hgvsp", ""), lof=tc.get("lof", ""), lof_filter=tc.get("lof_filter", ""),
                     gnomade_fin=fr.get("gnomade_fin", np.nan), gnomade_nfe=fr.get("gnomade_nfe", np.nan),
                     gnomadg_fin=fr.get("gnomadg_fin", np.nan), gnomadg_nfe=fr.get("gnomadg_nfe", np.nan)))
ann = pd.DataFrame(rows)
write_tsv(ann, RES / "allele_annotation.tsv")

# ------------------------------------------------------------------ canonical transcript: exons, frame
lk = json.load(open(DL / "ensembl" / "lookup_JAML.json"))
tx = [t for t in lk["Transcript"] if t.get("is_canonical") == 1]
if len(tx) != 1 or tx[0]["strand"] != -1:
    raise RuntimeError("expected one canonical JAML transcript on the minus strand")
tx = tx[0]
ts, te = tx["Translation"]["start"], tx["Translation"]["end"]
rows, done = [], 0
for i, e in enumerate(sorted(tx["Exon"], key=lambda e: -e["end"]), start=1):
    lo, hi = max(e["start"], ts), min(e["end"], te)
    ncod = hi - lo + 1 if lo <= hi else 0
    rows.append(dict(exon=i, start=e["start"], end=e["end"], length=e["end"] - e["start"] + 1, coding_nt=ncod,
                     cds_first=done + 1 if ncod else np.nan, cds_last=done + ncod if ncod else np.nan,
                     codon_first=done // 3 + 1 if ncod else np.nan, codon_last=(done + ncod - 1) // 3 + 1 if ncod else np.nan,
                     in_frame_if_skipped=bool(ncod and ncod == e["end"] - e["start"] + 1 and ncod % 3 == 0)))
    done += ncod
ex = pd.DataFrame(rows)
ex.insert(0, "transcript", tx["id"])
ex["protein_length"] = tx["Translation"]["length"]
write_tsv(ex, RES / "jaml_exons.tsv")

# ------------------------------------------------------------------ UniProt topology (Q86YT9)
u = pd.read_csv(DL / "uniprot" / "Q86YT9.tsv", sep="\t").iloc[0]
feat = []
for col, kind in (("Signal peptide", "SIGNAL"), ("Topological domain", "TOPO_DOM"), ("Transmembrane", "TRANSMEM"),
                  ("Domain [FT]", "DOMAIN")):
    for m in re.finditer(kind + r" (\d+)\.\.(\d+)(?:; /note=\"([^\"]+)\")?", str(u[col])):
        feat.append(dict(feature=kind, start=int(m.group(1)), end=int(m.group(2)), note=m.group(3) or kind.lower()))
feat = pd.DataFrame(feat)
if not ((feat.note == "Cytoplasmic").any() and (feat.note == "Extracellular").any()):
    raise RuntimeError("UniProt topology not parsed")
feat["length"] = int(u.Length)
write_tsv(feat, RES / "uniprot_features.tsv")

# ------------------------------------------------------------------ HPA blood lineage RNA
h = json.load(open(DL / "hpa" / "ENSG00000160593.json"))
hp = pd.DataFrame([dict(lineage=k, nTPM=float(v)) for k, v in h["RNA blood lineage specific nTPM"].items()])
hp["specificity"] = h["RNA blood lineage specificity"]
write_tsv(hp.sort_values("nTPM", ascending=False), RES / "hpa_blood_lineage.tsv")

print(mvp.round(5).to_string(), flush=True)
print(fg.round(5).to_string(), flush=True)
print(ann.to_string(), flush=True)
print(ex.to_string(), flush=True)
