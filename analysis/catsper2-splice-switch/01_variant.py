"""Step 1: the CATSPER2 c.1179-2A>T allele (rs7169097, GRCh38 15-43632936-T-A) in gnomAD v4.1, its ancestral state,
and the transcripts that use each exon 11 acceptor.

gnomAD: alternate (A, "null") allele frequency by genetic ancestry group in exomes and genomes, homozygotes, and the
homozygote observed / expected ratio, expected = sum over groups and data sets of (AN / 2) * (AC / AN)^2.
Ancestral state: the Ensembl variation ancestral allele and the bases at the site in the EPO alignments.
Transcripts: Ensembl CATSPER2 transcripts whose exon ends at 43632934 (MANE acceptor) or 43632928 (acceptor 6 nt
downstream). Protein: the MANE protein against the protein of an alternative-acceptor transcript, placed on UniProt Q96P56 topology.
Outputs (results/): gnomad_by_ancestry.tsv, epo_bases.tsv, transcripts_by_acceptor.tsv, uniprot_topology.tsv,
variant_facts.json
"""
import json

import pandas as pd

from common import ALT_INTRON_START, DL, MANE_INTRON_START, RES, VPOS, load_json, write_tsv

v = load_json(DL / "gnomad" / "v4_15-43632936-T-A.json")["data"]["variant"]
GROUPS = {"afr": "African", "mid": "Middle Eastern", "asj": "Ashkenazi Jewish", "sas": "South Asian",
          "eas": "East Asian", "amr": "Admixed American", "nfe": "Non-Finnish European", "fin": "Finnish",
          "ami": "Amish", "remaining": "Remaining"}
rows, O, E = [], 0, 0.0
for tag in ("exome", "genome"):
    for p in v[tag]["populations"]:
        if p["id"] not in GROUPS or not p["an"]:
            continue
        O += p["homozygote_count"]
        E += (p["an"] / 2) * (p["ac"] / p["an"]) ** 2
        rows.append({"set": tag, "group": p["id"], "name": GROUPS[p["id"]], "ac": p["ac"], "an": p["an"],
                     "af": p["ac"] / p["an"], "hom": p["homozygote_count"]})
anc = pd.DataFrame(rows)
joint = anc.groupby(["group", "name"], as_index=False)[["ac", "an", "hom"]].sum()
joint["af"] = joint.ac / joint.an
joint["set"] = "joint"
anc = pd.concat([anc, joint]).sort_values(["set", "af"], ascending=[True, False])
write_tsv(anc, "gnomad_by_ancestry.tsv")

# ancestral state
var = load_json(DL / "ensembl" / "rs7169097.json")
m = next(x for x in var["mappings"] if x["start"] == VPOS)
ep = []
for tag in ("primates", "mammals"):
    for blk in load_json(DL / "ensembl" / f"epo_{tag}.json"):
        h = next(a for a in blk["alignments"] if a["species"] == "homo_sapiens")
        assert h["strand"] == 1
        k, pos = 0, h["start"]
        for i, ch in enumerate(h["seq"]):      # column of the variant in the human row
            if ch != "-":
                if pos == VPOS:
                    k = i
                    break
                pos += 1
        for a in blk["alignments"]:
            ep.append({"set": tag, "species": a["species"], "base_plus_strand": a["seq"][k]})
epo = pd.DataFrame(ep)
write_tsv(epo, "epo_bases.tsv")

# transcripts by acceptor
g = load_json(DL / "ensembl" / "CATSPER2_gene.json")
assert g["strand"] == -1
trows = []
for t in g["Transcript"]:
    ends = {e["end"] for e in t["Exon"]}
    acc = "MANE acceptor" if MANE_INTRON_START - 1 in ends else ("alternative acceptor" if ALT_INTRON_START - 1 in ends
                                                                  else "neither")
    trows.append({"transcript": t["id"], "name": t.get("display_name"), "biotype": t["biotype"],
                  "canonical": bool(t.get("is_canonical")), "acceptor": acc})
tx = pd.DataFrame(trows)
write_tsv(tx, "transcripts_by_acceptor.tsv")

seq = (DL / "ensembl" / "region_43632900_43632970.txt").read_text().strip()   # minus strand, 43632970 down to 43632900
off = lambda pos: 43632970 - pos  # noqa: E731  index of a genomic position in the minus-strand string
mane_ag = seq[off(MANE_INTRON_START + 1):off(MANE_INTRON_START) + 1]
alt_ag = seq[off(ALT_INTRON_START + 1):off(ALT_INTRON_START) + 1]
refseq_note = "alternate in-frame splice site" in (DL / "refseq" / "NM_001282309.3.gb").read_text()
mane = next(c for c in v["transcript_consequences"] if c["is_mane_select"])
cv = load_json(DL / "clinvar" / "402497.json")["result"]["402497"]
assert "c.1179-2A>T" in cv["title"]
clinvar = {"title": cv["title"], "classification": cv["germline_classification"]["description"],
           "review_status": cv["germline_classification"]["review_status"]}

# protein made from each acceptor: MANE (ENST00000396879) and an alternative-acceptor transcript (ENST00000321596)
pa = load_json(DL / "ensembl" / "ENST00000396879_protein.json")["seq"]
pb = load_json(DL / "ensembl" / "ENST00000321596_protein.json")["seq"]
i = next(k for k in range(len(pb)) if pa[k] != pb[k])
assert pa[i + len(pa) - len(pb):] == pb[i:], "proteins differ by more than one in-frame deletion"
lost = list(range(i + 1, i + 1 + len(pa) - len(pb)))      # 1-based MANE residues missing from the shorter protein
up = load_json(DL / "uniprot" / "Q96P56.json")
assert up["sequence"]["value"] == pa
feats = [(f["type"], f["location"]["start"]["value"], f["location"]["end"]["value"], f.get("description", ""))
         for f in up["features"] if f["type"] in ("Transmembrane", "Intramembrane", "Topological domain", "Region")]
covering = [ft for ft in feats if ft[1] <= lost[0] and lost[-1] <= ft[2]]
membrane_end = max(ft[2] for ft in feats if ft[0] in ("Transmembrane", "Intramembrane"))
iso2 = [f for f in up["features"] if f["type"] == "Alternative sequence" and "isoform 2" in f.get("description", "")]
protein = {"mane_len": len(pa), "alt_len": len(pb), "lost_first": lost[0], "lost_last": lost[-1],
           "lost_residues": "".join(pa[k - 1] for k in lost), "covering_features": covering,
           "last_membrane_residue": membrane_end, "n_membrane_segments": sum(ft[0] == "Transmembrane" for ft in feats),
           "uniprot_isoform2_deletion": [iso2[0]["location"]["start"]["value"], iso2[0]["location"]["end"]["value"]]}
write_tsv(pd.DataFrame(feats, columns=["type", "start", "end", "description"]), "uniprot_topology.tsv")
j = anc[anc.set == "joint"].set_index("group")
facts = {
    "rsid": v["rsids"], "flags": v["flags"], "exome_filters": v["exome"]["filters"],
    "genome_filters": v["genome"]["filters"], "mane": mane["transcript_id"], "hgvsc": mane["hgvsc"],
    "lof": mane["lof"], "ancestral_allele": m["ancestral_allele"], "allele_string": m["allele_string"],
    "hom_total": int(O), "hom_exp": E, "hom_oe": O / E,
    "afr_exome_af": anc[(anc.set == "exome") & (anc.group == "afr")].af.iloc[0],
    "afr_genome_af": anc[(anc.set == "genome") & (anc.group == "afr")].af.iloc[0],
    "joint_af_all": (v["exome"]["ac"] + v["genome"]["ac"]) / (v["exome"]["an"] + v["genome"]["an"]),
    "joint_af_min_group": j.af.min(), "joint_af_max_nonafr": j.drop(index="afr").af.max(),
    "mane_acceptor_ref_minus": mane_ag, "alt_acceptor_minus": alt_ag, "shift_nt": MANE_INTRON_START - ALT_INTRON_START,
    "n_tx_mane_acceptor": int((tx.acceptor == "MANE acceptor").sum()),
    "n_tx_alt_acceptor": int((tx.acceptor == "alternative acceptor").sum()),
    "n_pc_tx_alt_acceptor": int(((tx.acceptor == "alternative acceptor") & (tx.biotype == "protein_coding")).sum()),
    "refseq_alt_inframe_note": refseq_note, "protein": protein, "clinvar": clinvar,
    "region_seq_minus_43632970_43632900": seq,   # for Fig. 1A
}
json.dump(facts, open(RES / "variant_facts.json", "w"), indent=1, default=float)
print(anc[anc.set == "joint"].to_string(index=False))
print(epo.to_string(index=False))
print(tx.to_string(index=False))
print(facts)
