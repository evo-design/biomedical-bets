"""Step 1: the PMIS2 c.69del allele in gnomAD v4.1 and what it does to the protein.

gnomAD: allele frequency and homozygote counts by genetic ancestry group (exome, genome, and joint = summed counts;
the Amish group is in genomes only),
and Hardy-Weinberg expected homozygotes (n q^2 with n = AN / 2) in East Asian exomes and genomes.
Protein: both coding transcripts (Ensembl CDS) are translated with and without the deleted T (c.69, the last base of
codon 23); transmembrane segments are the UniProt A0A1W2PS18 features. The ancestral allele comes from Ensembl.
Outputs (results/): gnomad_by_ancestry.tsv, hwe.tsv, protein_products.tsv, variant_facts.json
"""
import json

import pandas as pd
from scipy.stats import chi2

from common import DL, RES, load_json, write_tsv

v = load_json(DL / "gnomad" / "v4_19-35586327-CT-C.json")["data"]["variant"]
ex, ge = v["exome"], v["genome"]
NAMES = {"afr": "African", "ami": "Amish", "amr": "Admixed American", "asj": "Ashkenazi Jewish", "eas": "East Asian",
         "fin": "Finnish", "mid": "Middle Eastern", "nfe": "Non-Finnish European", "sas": "South Asian",
         "remaining": "Remaining"}


def pops(s):
    return {p["id"]: p for p in s["populations"]}


pe, pg = pops(ex), pops(ge)
rows = []
for k, name in NAMES.items():
    r = {"group": k, "name": name}
    for tag, p in (("exome", pe), ("genome", pg)):
        x = p.get(k)
        r[f"{tag}_ac"], r[f"{tag}_an"], r[f"{tag}_hom"] = (x["ac"], x["an"], x["homozygote_count"]) if x else (0, 0, 0)
        r[f"{tag}_af"] = r[f"{tag}_ac"] / r[f"{tag}_an"] if r[f"{tag}_an"] else float("nan")
        xy = p.get(f"{k}_XY")
        r[f"{tag}_hom_xy"] = xy["homozygote_count"] if xy else 0
    r["joint_ac"] = r["exome_ac"] + r["genome_ac"]
    r["joint_an"] = r["exome_an"] + r["genome_an"]
    r["joint_af"] = r["joint_ac"] / r["joint_an"]
    r["joint_hom"] = r["exome_hom"] + r["genome_hom"]
    r["joint_hom_xy"] = r["exome_hom_xy"] + r["genome_hom_xy"]
    rows.append(r)
anc = pd.DataFrame(rows).sort_values("joint_af", ascending=False)
write_tsv(anc, "gnomad_by_ancestry.tsv")

hwe = []
for tag, p in (("gnomAD exomes", pe), ("gnomAD genomes", pg)):
    x = p["eas"]
    q, n = x["ac"] / x["an"], x["an"] / 2
    exp = n * q * q
    het_exp, ref_exp = 2 * n * q * (1 - q), n * (1 - q) ** 2
    hom = x["homozygote_count"]
    het = x["ac"] - 2 * hom
    ref = n - het - hom
    stat = sum((o - e) ** 2 / e for o, e in ((hom, exp), (het, het_exp), (ref, ref_exp)))
    hwe.append({"set": tag, "group": "East Asian", "n": n, "af": q, "hom_obs": hom, "hom_exp": exp,
                "chi2_p": chi2.sf(stat, 1)})
write_tsv(pd.DataFrame(hwe), "hwe.tsv")

# protein products
up = load_json(DL / "uniprot" / "A0A1W2PS18.json")
tm = [(f["location"]["start"]["value"], f["location"]["end"]["value"]) for f in up["features"]
      if f["type"] == "Transmembrane"]
CODON = {}
bases = "TCAG"
aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
i = 0
for a in bases:
    for b in bases:
        for c in bases:
            CODON[a + b + c] = aas[i]
            i += 1


def translate(s):
    p = ""
    for k in range(0, len(s) - 2, 3):
        x = CODON[s[k:k + 3]]
        if x == "*":
            break
        p += x
    return p


prows = []
for t in ("ENST00000640449", "ENST00000646476"):
    cds = (DL / "ensembl" / f"{t}.cds.txt").read_text().strip()
    assert cds[66:69] == "CCT", f"{t}: codon 23 is {cds[66:69]}, expected CCT"
    ref = translate(cds)
    pep = (DL / "ensembl" / f"{t}.pep.txt").read_text().strip()
    assert ref == pep, f"{t}: translation differs from Ensembl protein"
    mut = translate(cds[:68] + cds[69:])
    native = next(k for k in range(len(mut)) if mut[k] != ref[k])
    mets = [k + 1 for k, a in enumerate(ref) if a == "M" and k + 1 > len(mut)]
    prows.append({"transcript": t, "ref_len": len(ref), "mut_len": len(mut), "native_aa": native,
                  "frameshift_aa": len(mut) - native, "first_met_after_stop": mets[0] if mets else None,
                  "reinit_len": len(ref) - mets[0] + 1 if mets else 0,
                  "reinit_pct": 100 * (len(ref) - mets[0] + 1) / len(ref) if mets else 0,
                  "is_uniprot_isoform": ref == up["sequence"]["value"], "mutant": mut})
prot = pd.DataFrame(prows)
write_tsv(prot, "protein_products.tsv")
canon = prot[prot.is_uniprot_isoform].iloc[0]
tm_in_mut = [s for s in tm if s[0] <= canon.mut_len]
tm_in_reinit = [s for s in tm if s[0] >= canon.first_met_after_stop]

# distance from the new stop codon to the only exon junction (canonical transcript, plus strand)
gene_j = load_json(DL / "ensembl" / "gene.json")
tx = next(t for t in gene_j["Transcript"] if t["id"] == "ENST00000640449")
assert gene_j["strand"] == 1 and len(tx["Exon"]) == 2
ex1_end = sorted(e["end"] for e in tx["Exon"])[0]
cds_start = tx["Translation"]["start"]
stop_last_nt = cds_start + 3 * (int(canon.mut_len) + 1)  # last base of the new stop codon (one base deleted upstream)
ptc_to_junction = ex1_end - stop_last_nt

var = load_json(DL / "ensembl" / "rs144944215.json")
m = var["mappings"][0]
pex = pe["eas"]
facts = {
    "rsid": var["name"], "ancestral_allele": m["ancestral_allele"], "allele_string": m["allele_string"],
    "uniprot_tm": tm, "uniprot_pe": up["proteinExistence"], "uniprot_len": up["sequence"]["length"],
    "tm_in_mutant": len(tm_in_mut), "ptc_to_junction_nt": ptc_to_junction, "n_exons": len(tx["Exon"]), "tm_in_reinit": len(tm_in_reinit),
    "overall_joint_ac": ex["ac"] + ge["ac"], "overall_joint_an": ex["an"] + ge["an"],
    "overall_joint_af": (ex["ac"] + ge["ac"]) / (ex["an"] + ge["an"]),
    "overall_exome_an": ex["an"],
    "hom_xy_joint": pe["XY"]["homozygote_count"] + pg["XY"]["homozygote_count"],
    "hom_xx_joint": pe["XX"]["homozygote_count"] + pg["XX"]["homozygote_count"],
    "loftee": sorted({c["lof"] for c in v["transcript_consequences"]}),
    "loftee_flags": sorted({c["lof_flags"] for c in v["transcript_consequences"] if c.get("lof_flags")}),
    "hgvsp": sorted({c["hgvsp"] for c in v["transcript_consequences"]}),
}
json.dump(facts, open(RES / "variant_facts.json", "w"), indent=1)
print(anc[["name", "exome_af", "genome_af", "joint_af", "joint_hom", "joint_hom_xy"]].to_string(index=False))
print(pd.DataFrame(hwe).to_string(index=False))
print(prot.drop(columns="mutant").to_string(index=False))
print(facts)
