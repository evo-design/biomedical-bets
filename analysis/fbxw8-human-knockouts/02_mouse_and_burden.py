"""Step 2: the IMPC Fbxw8 viability colony, the gnomAD v4.1 FBXW8 loss-of-function variant list, the Genebass
UK Biobank pLoF burden tests for FBXW8, and the Ensembl FBXW8 transcripts that contain or skip the exon carrying the
frameshift.

Outputs (results/): impc_viability.tsv, gnomad_fbxw8_hc_plof.tsv, gnomad_variant_consequences.tsv, genebass_fbxw8_plof.tsv, ensembl_transcripts.tsv
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from scipy.stats import binom, binomtest  # noqa: E402
from common import VID, load, write_tsv  # noqa: E402

# ------------------------------------------------------------------ IMPC viability (procedure IMPC_VIA)
docs = load("impc_fbxw8_viability.json")["response"]["docs"]
vals = {d["parameter_name"]: d.get("data_point") for d in docs if d.get("data_point") is not None}
cats = {d["parameter_name"]: d.get("category") for d in docs if d.get("category")}
need = ["Total pups", "Total pups WT", "Total pups heterozygous", "Total pups homozygous", "Total female pups",
        "Total female homozygous"]
missing = [k for k in need if k not in vals]
if missing:
    raise SystemExit(f"IMPC viability parameters missing: {missing}")
tot, wt, het, hom = (int(vals[k]) for k in need[:4])
if wt + het + hom != tot:
    raise SystemExit("IMPC genotype counts do not add up")
colony = sorted({d.get("colony_id") for d in docs if d.get("colony_id")})
allele = sorted({d.get("allele_symbol") for d in docs if d.get("allele_symbol")})
center = sorted({d.get("phenotyping_center") for d in docs if d.get("phenotyping_center")})
outcome = [c for k, c in cats.items() if "outcome" in k.lower()]
rows = [dict(genotype="wild type", observed=wt, expected=tot / 4), dict(genotype="heterozygous", observed=het,
        expected=tot / 2), dict(genotype="homozygous", observed=hom, expected=tot / 4)]
I = pd.DataFrame(rows)
I["total"] = tot
I["females"] = int(vals["Total female pups"])
I["female_hom"] = int(vals["Total female homozygous"])
I["p_hom_le_obs"] = binom.cdf(hom, tot, 0.25)
I["wt_fraction_nonhom"] = wt / (wt + het)
I["p_wt_vs_third"] = binomtest(wt, wt + het, 1 / 3).pvalue
I["colony"] = ";".join(colony)
I["allele"] = ";".join(allele)
I["center"] = ";".join(center)
I["outcome"] = ";".join(sorted(set(outcome)))
print(I.to_string(), flush=True)
write_tsv(I, "impc_viability.tsv")

# ------------------------------------------------------------------ gnomAD v4.1 FBXW8 high-confidence pLoF variants
g = load("gnomad_r4_fbxw8_gene.json")["data"]["gene"]
rows = []
for v in g["variants"]:
    if v["lof"] != "HC":
        continue
    e, s = v["exome"] or {}, v["genome"] or {}
    rows.append(dict(variant_id=v["variant_id"], consequence=v["consequence"], hgvsp=v["hgvsp"],
                     lof_flags=v["lof_flags"] or "", ac=e.get("ac", 0) + s.get("ac", 0),
                     hom=e.get("homozygote_count", 0) + s.get("homozygote_count", 0)))
G = pd.DataFrame(rows).sort_values(["hom", "ac"], ascending=False)
tc = load("gnomad_r4_variant.json")["data"]["variant"]["transcript_consequences"]
write_tsv(pd.DataFrame(tc), "gnomad_variant_consequences.tsv")
if VID not in set(G.variant_id):
    raise SystemExit(f"{VID} is not among the high-confidence pLoF variants")
c = g["gnomad_constraint"]
G["gene_oe_lof"] = c["oe_lof"]
G["gene_oe_lof_upper"] = c["oe_lof_upper"]
G["gene_obs_lof"] = c["obs_lof"]
G["gene_exp_lof"] = c["exp_lof"]
write_tsv(G, "gnomad_fbxw8_hc_plof.tsv")

# ------------------------------------------------------------------ Genebass pLoF burden, UK Biobank exomes
ph = pd.DataFrame(load("genebass_fbxw8_plof.json")["phewas"])
if (ph.annotation != "pLoF").any() or (ph.gene_symbol != "FBXW8").any():
    raise SystemExit("unexpected Genebass rows")
LAB = {("continuous", "30740", "irnt"): "glucose", ("continuous", "30750", "irnt"): "HbA1c",
       ("categorical", "2443", ""): "diabetes diagnosed by doctor", ("continuous", "50", "irnt"): "standing height",
       ("continuous", "21001", "irnt"): "body mass index"}
ph["label"] = [LAB.get((t, str(p), m), "") for t, p, m in zip(ph.trait_type, ph.phenocode, ph.modifier.fillna(""))]
for k, lab in LAB.items():
    if (ph.label == lab).sum() != 1:
        raise SystemExit(f"Genebass: expected one row for {lab}")
ph = ph.sort_values("Pvalue_Burden")
write_tsv(ph[["trait_type", "phenocode", "coding", "modifier", "pheno_sex", "label", "Pvalue", "Pvalue_Burden",
              "Pvalue_SKAT", "BETA_Burden", "total_variants"]], "genebass_fbxw8_plof.tsv")

# ------------------------------------------------------------------ Ensembl transcripts at the frameshift
POS = int(VID.split("-")[1])
ens = load("ensembl_fbxw8_lookup.json")
rows = []
for t in ens["Transcript"]:
    if not (t["start"] < POS < t["end"]):
        continue
    ex = sorted(t["Exon"], key=lambda e: e["start"])
    hit = [i + 1 for i, e in enumerate(ex) if e["start"] <= POS + 2 and e["end"] >= POS]
    rows.append(dict(transcript=t["id"], biotype=t["biotype"], canonical=bool(t.get("is_canonical")), n_exons=len(ex),
                     exon_with_variant=hit[0] if hit else 0, protein_length=t.get("Translation", {}).get("length"),
                     exon_length=(ex[hit[0] - 1]["end"] - ex[hit[0] - 1]["start"] + 1) if hit else 0))
E = pd.DataFrame(rows).sort_values(["biotype", "transcript"])
write_tsv(E, "ensembl_transcripts.tsv")
