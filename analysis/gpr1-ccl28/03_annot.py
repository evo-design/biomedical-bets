"""Annotation of the GPR1 variants: fine-mapping (Open Targets), GTEx eQTLs, VEP, and the Fenland SomaScan row.

Writes results/credible_sets.tsv (UKB-PPP CCL28 credible sets at the GPR1 and CMKLR1 loci, all member variants),
results/gtex_eqtl.tsv (GTEx v10 eQTLs of rs3732083 and rs4673345, NES for the alternative allele), results/vep.tsv,
results/fenland.tsv (catalogued Fenland association and its LD with rs3732083), and results/genes.tsv (protein-coding
genes of chr2:205.8-206.6 Mb from Ensembl)."""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DL, acc_of, at, load, read_json, write_tsv

# Open Targets credible sets of UKB-PPP CCL28 at chr2:205.8-206.6 Mb and chr12:108.2-108.4 Mb
d = read_json(DL / "opentargets" / "ccl28_credsets.json")
rows = []
for cs in d["study"]["credibleSets"]["rows"]:
    ch, pos = cs["variant"]["id"].split("_")[:2]
    pos = int(pos)
    if not ((ch == "2" and 205800000 <= pos <= 206600000) or (ch == "12" and 108200000 <= pos <= 108400000)):
        continue
    for v in cs["locus"]["rows"]:
        rows.append(dict(set_lead=cs["variant"]["id"], set_lead_rsid=";".join(cs["variant"]["rsIds"] or []),
                         set_size=cs["locus"]["count"], method=cs["finemappingMethod"],
                         variant=v["variant"]["id"], rsid=";".join(v["variant"]["rsIds"] or []),
                         pip=v["posteriorProbability"]))
cs = pd.DataFrame(rows).sort_values(["set_lead", "pip", "variant"], ascending=[True, False, True]).reset_index(drop=True)
cs["release"] = f"{d['meta']['dataVersion']['year']}.{d['meta']['dataVersion']['month']}"
write_tsv(cs, "credible_sets.tsv")
print(cs.groupby("set_lead").head(4).to_string(index=False))

# GTEx v10 eQTLs (NES is the effect of the alternative allele: C for rs3732083, G for rs4673345)
rows = []
for rs in ["rs3732083", "rs4673345"]:
    for r in read_json(DL / "gtex" / f"{rs}.json")["data"]:
        rows.append(dict(variant=rs, gene=r["geneSymbol"], tissue=r["tissueSiteDetailId"], nes=r["nes"],
                         p=r["pValue"]))
gt = pd.DataFrame(rows).sort_values(["variant", "gene", "tissue"]).reset_index(drop=True)
write_tsv(gt, "gtex_eqtl.tsv")
print(gt.groupby(["variant", "gene"]).agg(n=("tissue", "size"), nes_min=("nes", "min"), nes_max=("nes", "max")))

# VEP (canonical transcript)
rows = []
for rs in ["rs3732083", "rs138365581"]:
    seen = set()
    for rec in read_json(DL / "ensembl" / f"vep_{rs}.json"):
        for t in rec.get("transcript_consequences", []):
            if not t.get("canonical") or t["transcript_id"] in seen:
                continue
            seen.add(t["transcript_id"])
            rows.append(dict(variant=rs, gene=t["gene_symbol"], transcript=t["transcript_id"],
                             change=f"{t['amino_acids'].split('/')[0]}{t['protein_start']}{t['amino_acids'].split('/')[1]}",
                             allele=t["variant_allele"], sift=t.get("sift_prediction"), sift_score=t.get("sift_score"),
                             polyphen=t.get("polyphen_prediction"), polyphen_score=t.get("polyphen_score")))
vep = pd.DataFrame(rows).sort_values(["variant", "transcript"]).reset_index(drop=True)
write_tsv(vep, "vep.tsv")
print(vep.to_string(index=False))

# Fenland (Pietzner et al. 2021): catalogued SomaScan CCL28 association of rs7584901, and its LD with rs3732083
a = read_json(DL / "gwascat" / "assoc_rs7584901.json")
a = [x for x in a if "chemokine 28" in " ".join(x["reported_trait"]).lower()]
if len(a) != 1:
    raise SystemExit(f"expected one Fenland CCL28 association, got {len(a)}")
ld = read_json(DL / "ensembl" / "ld_rs3732083_rs7584901.json")[0]
rec = read_json(DL / "gwascat" / "study_records.json")[a[0]["accession_id"]]
ukb = at(load(acc_of("loya", "CCL28", "gpr1wide"), "2"), 206165754, a[0]["snp_allele"][0]["effect_allele"])
fen = pd.DataFrame([dict(ukb_beta_same_allele=ukb["beta"], ukb_p_same_allele=ukb["p"], acc=a[0]["accession_id"], rsid="rs7584901", allele=a[0]["snp_allele"][0]["effect_allele"],
                         beta=float(a[0]["beta"].split(" ")[0]), p=a[0]["p_value"], pubmed=a[0]["pubmed_id"],
                         n=int(rec["initial_sample_size"].split(" ")[0].replace(",", "")),
                         r2_with_rs3732083=float(ld["r2"]), dprime=float(ld["d_prime"]))])
write_tsv(fen, "fenland.tsv")
ld2 = read_json(DL / "ensembl" / "ld_rs4673345_rs76854079.json")[0]
write_tsv(pd.DataFrame([dict(variant1="rs4673345", variant2="rs76854079", r2=float(ld2["r2"]),
                             dprime=float(ld2["d_prime"]))]), "ld_second_signal.tsv")
print(fen.to_string(index=False))

# Protein-coding genes of chr2:205.8-206.6 Mb (Ensembl), for the ADAM23 distance and the figure's gene track
genes = pd.DataFrame(read_json(DL / "ensembl" / "genes_chr2_205800000_206600000.json"))
genes = genes[["external_name", "id", "biotype", "start", "end", "strand"]].sort_values("start").reset_index(drop=True)
write_tsv(genes, "genes.tsv")
