"""The human allele and its site: ClinVar records, population frequency, predictors, and per-position context.

- ClinVar VCV 3028102 (p.Arg793Gly) and VCV 1998511 (p.Arg793Lys): classification, review status, submissions.
- ClinVar variant_summary: RP1 missense variants classified pathogenic or likely pathogenic (GRCh38 rows).
- gnomAD v4.1, v2.1.1, and ExAC; Ensembl VEP predictors (SIFT, PolyPhen-2, CADD, REVEL, AlphaMissense).
- AlphaFold DB pLDDT per residue; AlphaMissense mean score per position (all 19 substitutions); phyloP447way per
  coding base of the MANE transcript (codon mean), for the whole protein.

Outputs: results/variant_summary.json, results/rp1_positions.tsv (per residue), results/rp1_missense_plp.tsv, and two
small extracts for 06_numbers.py and 07_fig1.py: results/alphamissense_used.tsv (AlphaMissense scores of the
pathogenic or likely pathogenic missense variants and of every change at 793) and results/uniprot_P56715.json
(protein length and domain coordinates).
"""
import gzip
import hashlib
import json
import re
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
import pyBigWig

from common import CHR, DL, POS38, PUBLIC, RES, SITE, WORK

out = {}

# ---------------- ClinVar records
def vcv(path):
    root = ET.parse(path).getroot()
    va = root.find("VariationArchive")
    g = va.find(".//Classifications/GermlineClassification")
    subs = []
    for ca in va.findall(".//ClinicalAssertionList/ClinicalAssertion"):
        c = ca.find("Classification")
        meth = [m.text for m in ca.findall(".//Method/MethodType")]
        com = " ".join((x.text or "") for x in c.findall("Comment"))
        subs.append(dict(classification=c.findtext("GermlineClassification"), review=c.findtext("ReviewStatus"),
                         date_evaluated=c.get("DateLastEvaluated"), method=";".join(meth), comment=com.strip()))
    return dict(name=va.get("VariationName"), accession=va.get("Accession"), updated=va.get("DateLastUpdated"),
                classification=g.findtext("Description"), review=g.findtext("ReviewStatus"),
                date_evaluated=g.find("Description").get("DateLastEvaluated"),
                n_submissions=int(va.get("NumberOfSubmissions")),
                conditions=sorted({e.text for e in g.findall(".//Trait/Name/ElementValue[@Type='Preferred']")}),
                submissions=subs)


r793g = vcv(DL / "clinvar" / "vcv_3028102.xml")
r793k = vcv(DL / "clinvar" / "vcv_1998511.xml")
assert r793g["classification"] == "Likely pathogenic" and r793g["review"] == "criteria provided, single submitter"
quote = "The lysine amino acid residue is found in multiple mammalian species"
r793k["mammal_note_present"] = any(quote in s["comment"] for s in r793k["submissions"])
for d in (r793g, r793k):
    for s in d["submissions"]:
        s["comment"] = s["comment"][:400]
out["clinvar_R793G"] = r793g
out["clinvar_R793K"] = r793k

# ---------------- ClinVar: RP1 missense P/LP (one row per variation, GRCh38)
cols = ["VariationID", "Type", "Name", "GeneSymbol", "ClinicalSignificance", "ReviewStatus", "Assembly", "NumberSubmitters"]
vs = pd.read_csv(PUBLIC / "raw" / "clinvar_variant_summary.txt.gz", sep="\t", usecols=cols, dtype=str)
vs = vs[(vs.GeneSymbol == "RP1") & (vs.Assembly == "GRCh38") & (vs.Type == "single nucleotide variant")]
pat = re.compile(r"NM_006269\.\d+\(RP1\):c\.\S+ \(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)$")
rows = []
for _, r in vs.iterrows():
    m = pat.search(r.Name)
    if not m or m.group(3) == "Ter" or m.group(1) == m.group(3):
        continue
    rows.append(dict(VariationID=r.VariationID, name=r.Name, pos=int(m.group(2)), ref=m.group(1), alt=m.group(3),
                     significance=r.ClinicalSignificance, review=r.ReviewStatus, n_submitters=int(r.NumberSubmitters)))
mis = pd.DataFrame(rows).drop_duplicates("VariationID")
plp = mis[mis.significance.isin(["Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"])]
plp = plp.sort_values(["pos", "alt"]).reset_index(drop=True)
plp.to_csv(RES / "rp1_missense_plp.tsv", sep="\t", index=False)
uni = json.load(open(DL / "uniprot" / "P56715.json"))
dcx = [(f["location"]["start"]["value"], f["location"]["end"]["value"]) for f in uni["features"]
       if f["type"] == "Domain" and f["description"].startswith("Doublecortin")]
in_dcx = plp.pos.apply(lambda p: any(a <= p <= b for a, b in dcx))
out["clinvar_missense"] = dict(n_missense=int(len(mis)), n_plp=int(len(plp)), n_plp_in_dcx=int(in_dcx.sum()),
                               dcx_domains=dcx, dcx_span=[dcx[0][0], dcx[-1][1]],
                               plp_positions=plp.pos.tolist(), plp_reviews=plp.review.tolist())

# ---------------- population frequency
g4 = json.load(open(DL / "gnomad" / "gnomad_r4_8-54626259-A-G.json"))
g2 = json.load(open(DL / "gnomad" / "gnomad_r2_1_8-55538819-A-G.json"))
ex = json.load(open(DL / "gnomad" / "exac_8-55538819-A-G.json"))
out["gnomad"] = dict(v4_found=g4["data"]["variant"] is not None, v2_found=g2["data"]["variant"] is not None,
                     exac_ac=ex["data"]["variant"]["exome"]["ac"], exac_an=ex["data"]["variant"]["exome"]["an"])
assert not out["gnomad"]["v4_found"] and not out["gnomad"]["v2_found"]

# ---------------- predictors (VEP, MANE Select transcript)
vep = json.load(open(DL / "vep" / "rp1_c2377AG_vep.json"))[0]
t = next(x for x in vep["transcript_consequences"] if x.get("mane_select"))
assert t["amino_acids"] == "R/G" and t["protein_start"] == SITE
out["predictors"] = dict(transcript=t["transcript_id"], mane=t["mane_select"], sift=t["sift_score"],
                         sift_pred=t["sift_prediction"], polyphen=t["polyphen_score"], polyphen_pred=t["polyphen_prediction"],
                         cadd_phred=t["cadd_phred"], revel=t["revel"], alphamissense=t["alphamissense"]["am_pathogenicity"],
                         alphamissense_class=t["alphamissense"]["am_class"])

# ---------------- per-position context
conf = json.load(open(DL / "alphafold" / "AF-P56715-F1-confidence_v6.json"))
plddt = pd.Series(conf["confidenceScore"], index=conf["residueNumber"], name="plddt")
am = pd.read_csv(DL / "alphafold" / "AF-P56715-F1-aa-substitutions.csv")
am["pos"] = am.protein_variant.str[1:-1].astype(int)
am_mean = am.groupby("pos").am_pathogenicity.mean().rename("am_mean")
am_r793g = float(am.loc[am.protein_variant == f"R{SITE}G", "am_pathogenicity"].iloc[0])
three = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
         "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V"}
plp_variants = {f"{three[r.ref]}{r.pos}{three[r.alt]}" for r in plp.itertuples()}
am[am.protein_variant.isin(plp_variants) | (am.pos == SITE)][["protein_variant", "am_pathogenicity"]].to_csv(
    RES / "alphamissense_used.tsv", sep="\t", index=False)
json.dump(dict(length=uni["sequence"]["length"],
               domains=[[f["location"]["start"]["value"], f["location"]["end"]["value"]]
                        for f in uni["features"] if f["type"] == "Domain"]),
          open(RES / "uniprot_P56715.json", "w"), indent=1)

# phyloP per coding base of ENST00000220676 (GENCODE v44 CDS), averaged per codon
bw_path = DL / "ucsc" / "hg38.phyloP447way.bw"
md5_ref = dict(l.split()[::-1] for l in open(DL / "ucsc" / "phyloP447way_md5sum.txt"))["hg38.phyloP447way.bw"]
stamp = WORK / "phyloP447way.md5"
if not stamp.exists():
    h = hashlib.md5()
    with open(bw_path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 24), b""):
            h.update(b)
    stamp.parent.mkdir(parents=True, exist_ok=True)
    stamp.write_text(h.hexdigest() + "\n")
assert stamp.read_text().strip() == md5_ref, "phyloP bigWig does not match the UCSC md5"
cds = []
with gzip.open(PUBLIC / "raw" / "gencode_v44_annotation.gtf.gz", "rt") as fh:
    for line in fh:
        if 'transcript_id "ENST00000220676' in line:
            f = line.split("\t")
            if f[2] == "CDS":
                cds.append((int(f[3]), int(f[4])))
cds = sorted(set(cds))
bases = [p for a, b in cds for p in range(a, b + 1)]   # plus strand
assert len(bases) == 3 * 2156, len(bases)
bw = pyBigWig.open(str(bw_path))
vals = []
for a, b in cds:
    vals.extend(bw.values(CHR, a - 1, b))
vals = np.array(vals, float)
codon = vals.reshape(-1, 3)
assert bases[3 * (SITE - 1)] == POS38, (bases[3 * (SITE - 1)], POS38)
pp = pd.DataFrame({"pos": np.arange(1, 2157), "phylop_codon_mean": codon.mean(1), "phylop_b1": codon[:, 0],
                   "phylop_b2": codon[:, 1], "phylop_b3": codon[:, 2]}).set_index("pos")
pos = pp.join(plddt).join(am_mean)
pos.index.name = "pos"
pos.round(4).to_csv(RES / "rp1_positions.tsv", sep="\t")

s = pos.loc[SITE]
out["site"] = dict(plddt=float(s.plddt), am_mean_site=float(s.am_mean), am_r793g=am_r793g,
                   phylop_bases=[float(s.phylop_b1), float(s.phylop_b2), float(s.phylop_b3)],
                   phylop_codon_mean=float(s.phylop_codon_mean),
                   phylop_codon_pct=float((pos.phylop_codon_mean < s.phylop_codon_mean).mean()),
                   am_mean_pct=float((pos.am_mean < s.am_mean).mean()),
                   plddt_pct=float((pos.plddt < s.plddt).mean()))
in_dcx_pos = pos.index.to_series().apply(lambda p: any(a <= p <= b for a, b in dcx))
out["domains"] = dict(plddt_dcx_mean=float(pos.plddt[in_dcx_pos].mean()), plddt_rest_mean=float(pos.plddt[~in_dcx_pos].mean()),
                      am_dcx_mean=float(pos.am_mean[in_dcx_pos].mean()), am_rest_mean=float(pos.am_mean[~in_dcx_pos].mean()),
                      phylop_dcx_mean=float(pos.phylop_codon_mean[in_dcx_pos].mean()),
                      phylop_rest_mean=float(pos.phylop_codon_mean[~in_dcx_pos].mean()))
json.dump(out, open(RES / "variant_summary.json", "w"), indent=1, sort_keys=True)
print(json.dumps({k: v for k, v in out.items() if k not in ("clinvar_R793G", "clinvar_R793K")}, indent=1))
print("R793G:", r793g["classification"], r793g["review"], r793g["date_evaluated"], r793g["conditions"],
      [(x["method"], x["classification"]) for x in r793g["submissions"]])
print("R793K:", r793k["classification"], [(x["classification"], x["date_evaluated"]) for x in r793k["submissions"]],
      "mammal note:", r793k["mammal_note_present"])
