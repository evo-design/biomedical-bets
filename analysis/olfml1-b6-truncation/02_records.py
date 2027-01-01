#!/usr/bin/env python3
"""Public records around the Olfml1 frameshift and three other C57BL/6J coding lesions (Acbd4, Hyi, Abhd1).

  - Mouse Genomes Project genotypes (EVA study PRJEB53906) at the four lesion sites in 52 strains, the eight founder
    strains of the Diversity Outbred and Collaborative Cross panels, and agreement with the Olfml1 assembly calls.
  - Olfml1 mRNAs: which allele (seven or six T) each GenBank cDNA and the RefSeq mRNA carries, and its protein length.
  - How each gene is annotated: RefSeq notes and attributes, MGI marker type, Ensembl canonical biotype and length,
    UniProt mouse Olfml1 entries, and MGI alleles with phenotype annotations.
  - Acbd4: the 5-nt deletion and the exon that the C57BL/6J cDNAs skip (measured against the FVB/N cDNA), and the interval deleted by the IMPC
    knockout line against the GRCm39 Acbd4 exons.

Writes results/mgp_genotypes.tsv, results/olfml1_cdnas.tsv, and results/records.json.
"""
import csv
import html
import json
from collections import Counter
import re
import sys
from pathlib import Path

from Bio import SeqIO

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
RES = HERE / "results"
D = DATA / "olfml1-b6-truncation"
O = json.loads((RES / "olfml1.json").read_text())
calls = {r["label"]: r for r in csv.DictReader(open(RES / "strain_calls.tsv"), delimiter="\t")}
GENES = ["Olfml1", "Acbd4", "Hyi", "Abhd1"]

# --- Mouse Genomes Project -----------------------------------------------------------------------------------------
SITES = {  # gene -> (expected record type, meaning of the alternate allele)
    "Olfml1": "DEL", "Abhd1": "DEL", "Hyi": "INS", "Acbd4": "INS"}
mgp = {}
sites = {}
for g in GENES:
    eva = json.loads((D / "eva" / f"{g.lower()}.json").read_text())
    recs = []
    for r in eva["response"][0]["result"]:
        if r["type"] != SITES[g] or len(r["reference"]) + len(r["alternate"]) < 1:
            continue
        for v in r["sourceEntries"].values():
            if v["studyId"] == "PRJEB53906":
                recs.append(dict(start=r["start"], ref=r["reference"], alt=r["alternate"], samples=v["samplesData"]))
    assert recs, f"{g}: no Mouse Genomes Project indel record at the site"
    sites[g] = [dict(start=x["start"], ref=x["ref"], alt=x["alt"], indel_len=len(x["ref"]) + len(x["alt"]))
                for x in recs]
    strains = sorted(set().union(*[set(x["samples"]) for x in recs]))
    for s in strains:
        alt = any("1" in x["samples"][s]["GT"] for x in recs if s in x["samples"])
        het = any(x["samples"][s]["GT"] in ("0/1", "1/0") for x in recs if s in x["samples"])
        ref = all(x["samples"][s]["GT"] == "0/0" for x in recs if s in x["samples"])
        # every record is an indel relative to GRCm39 (C57BL/6J); a strain whose records all give 0/0 is B6-like,
        # and any other genotype without the alternate allele (for example a missing call) is left uncalled
        mgp.setdefault(s, {})[g] = (("intact, heterozygous" if het else "intact") if alt
                                    else "B6-like" if ref else "no call")
assert [x["start"] for x in sites["Olfml1"]] == [O["frameshift"]["grcm39_run_start"]], \
    f"Olfml1: Mouse Genomes Project deletion record not at the T-run start: {sites['Olfml1']}"
strains = sorted(mgp)
with open(RES / "mgp_genotypes.tsv", "w") as f:
    f.write("strain\t" + "\t".join(GENES) + "\n")
    for s in strains:
        f.write(s + "\t" + "\t".join(mgp[s].get(g, "no call") for g in GENES) + "\n")
b6like = {g: sorted(s for s in strains if mgp[s].get(g) == "B6-like") for g in GENES}
called = {g: sum(1 for s in strains if g in mgp[s]) for g in GENES}
FOUNDERS = ["A_J", "129S1_SvImJ", "NOD_ShiLtJ", "NZO_HlLtJ", "CAST_EiJ", "PWK_PhJ", "WSB_EiJ"]  # plus C57BL/6J
founders_b6like = {g: ["C57BL/6J"] + [s for s in FOUNDERS if mgp[s].get(g) == "B6-like"] for g in GENES}
name = {"129S1/SvImJ": "129S1_SvImJ", "A/J": "A_J", "AKR/J": "AKR_J", "BALB/cJ": "BALB_cJ", "C3H/HeJ": "C3H_HeJ",
        "CBA/J": "CBA_J", "C57BL/6NJ": "C57BL_6NJ", "DBA/2J": "DBA_2J", "FVB/NJ": "FVB_NJ", "LP/J": "LP_J",
        "NOD/ShiLtJ": "NOD_ShiLtJ", "NZO/HlLtJ": "NZO_HlLtJ", "CAST/EiJ": "CAST_EiJ", "PWK/PhJ": "PWK_PhJ",
        "WSB/EiJ": "WSB_EiJ", "M. spretus (SPRET/EiJ)": "SPRET_EiJ"}
conc = [(lab, calls[lab]["b6_frameshift"] == "yes", mgp[n]["Olfml1"] == "B6-like") for lab, n in name.items()
        if n in mgp and "Olfml1" in mgp[n]]
agree = sum(1 for _, a, b in conc if a == b)

# --- Olfml1 mRNAs --------------------------------------------------------------------------------------------------
ctx = O["frameshift"]["context_b6"]
run = O["frameshift"]["b6_t_run"]
left = ctx[: ctx.index("T" * run)]
right = ctx[ctx.index("T" * run) + run:]
probe7, probe6 = left[-12:] + "T" * run + right[:12], left[-12:] + "T" * (run - 1) + right[:12]
cdnas = []
for acc in ["AK032948", "AK140277", "BC047207", "NM_172907"]:
    rec = SeqIO.read(D / "ncbi" / f"{acc}.gb", "genbank")
    s = str(rec.seq).upper()
    src = [f for f in rec.features if f.type == "source"][0].qualifiers
    cds = [f for f in rec.features if f.type == "CDS"][0].qualifiers
    has7, has6 = probe7 in s, (probe6 in s) and not (probe7 in s)
    assert has7 != has6, f"{acc}: neither or both alleles found at the frameshift site"
    # BC047207 has no /strain qualifier; its /tissue_type names the strain ("... neonatal mouse, C57Bl/6")
    cdnas.append(dict(accession=acc, strain=src.get("strain", ["not given"])[0],
                      tissue_type=" ".join(src.get("tissue_type", [""])[0].split()),
                      library=src.get("clone_lib", src.get("tissue_type", [""]))[0],
                      allele=f"T{run}" if has7 else f"T{run - 1}", protein_len=len(cds["translation"][0]),
                      protein_equals_b6_canonical=cds["translation"][0] == open(RES / "proteins.fa").read()
                      .split(">C57BL/6J\n")[1].split("\n")[0]))
with open(RES / "olfml1_cdnas.tsv", "w") as f:
    f.write("accession\tstrain\ttissue_type\tlibrary\tallele\tprotein_len\tequals_C57BL6J_canonical\n")
    for c in cdnas:
        f.write(f"{c['accession']}\t{c['strain']}\t{c['tissue_type']}\t{c['library']}\t{c['allele']}\t{c['protein_len']}\t"
                f"{c['protein_equals_b6_canonical']}\n")
nm_comment = SeqIO.read(D / "ncbi" / "NM_172907.gb", "genbank").annotations.get("comment", "")

# --- annotation status of the four genes ---------------------------------------------------------------------------
REFSEQ = {"Olfml1": "NM_172907", "Acbd4": "NM_025988", "Hyi": "NM_026601", "Abhd1": "NM_021304"}
refseq = {}
for g, acc in REFSEQ.items():
    rec = SeqIO.read(D / "ncbi" / f"{acc}.gb", "genbank")
    com = re.sub(r"\s+", " ", rec.annotations.get("comment", ""))
    sent = [x.strip().rstrip(".") + "." for x in com.split(". ") if "frameshift" in x]
    raw = (D / "ncbi" / f"{acc}.gb").read_text()
    src = [f for f in rec.features if f.type == "source"][0].qualifiers
    refseq[g] = dict(accession=acc, version=rec.id, strain=src.get("strain", [""])[0],
                     protein_len=len([f for f in rec.features if f.type == "CDS"][0].qualifiers["translation"][0]),
                     frameshift_note=sent[0] if sent else "",
                     polymorphic_pseudogene_attribute="polymorphic pseudogene ::" in raw)
mgi_type = {}
for line in open(D / "mgi" / "MRK_List2.rpt", errors="replace"):
    p = line.rstrip("\n").split("\t")
    if len(p) > 10 and p[6] in GENES and p[7] == "O":
        mgi_type[p[6]] = p[10]
ensembl = {}
for g in GENES:
    lx = json.loads((D / "ensembl" / f"lookupx_{g}.json").read_text())
    c = [t for t in lx["Transcript"] if t.get("is_canonical")][0]
    ensembl[g] = dict(gene=lx["id"], canonical=c["id"], biotype=c["biotype"],
                      protein_len=(c.get("Translation") or {}).get("length"))
alleles = {g: [] for g in GENES}
for line in open(D / "mgi" / "MGI_PhenotypicAllele.rpt", errors="replace"):
    p = line.rstrip("\n").split("\t")
    if len(p) > 7 and p[7] in GENES:
        alleles[p[7]].append(dict(allele=p[1], type=p[3], attribute=p[4], pubmed=p[5]))
pheno = {g: 0 for g in GENES}
for line in open(D / "mgi" / "MGI_PhenoGenoMP.rpt", errors="replace"):
    for g in GENES:
        if f"{g}<" in line:
            pheno[g] += 1
uni = [r for r in csv.DictReader(open(D / "uniprot" / "search_olfml1_mouse.tsv"), delimiter="\t")]

# --- Acbd4 -----------------------------------------------------------------------------------------------------------
reg = json.loads((D / "ensembl" / "acbd4_region.json").read_text())
rs = reg["seq"].upper()
r0 = int(reg["id"].split(":")[3])
lx = json.loads((D / "ensembl" / "lookupx_Acbd4.json").read_text())
canon = [t for t in lx["Transcript"] if t.get("is_canonical")][0]
cex = {(e["start"], e["end"]) for e in canon["Exon"]}
acbd4_site = [x for x in sites["Acbd4"]][0]
p5 = acbd4_site["start"]
b6_ctx = rs[p5 - r0 - 15: p5 - r0 + 15]
ACBD4_CDNAS = ["AK008243", "AK079604", "BC048371", "NM_025988"]
acbd4_seq = {acc: SeqIO.read(D / "ncbi" / f"{acc}.gb", "genbank") for acc in ACBD4_CDNAS}
# The skipped exon is measured from the cDNAs, not from the Ensembl models: in both C57BL/6J cDNAs the canonical exon
# that holds the lesion is joined directly to the preceding exon, whose last 20 bases are read there; the FVB/N cDNA
# carries extra sequence between those two, which is then located in the GRCm39 region.
lesion_exon = [e for e in sorted(cex) if e[0] <= p5 <= e[1]]
assert len(lesion_exon) == 1, f"Acbd4 lesion {p5} not in exactly one canonical exon: {lesion_exon}"
anchor = rs[lesion_exon[0][0] - r0: p5 - r0]          # lesion exon from its first base up to the lesion
assert len(anchor) >= 12, f"Acbd4 anchor too short: {anchor}"
ups = set()
for acc in ("AK008243", "AK079604"):
    s = str(acbd4_seq[acc].seq).upper()
    assert s.count(anchor) == 1, f"{acc}: Acbd4 lesion-exon anchor not found exactly once"
    ups.add(s[s.find(anchor) - 20: s.find(anchor)])
assert len(ups) == 1, f"C57BL/6J Acbd4 cDNAs disagree on the exon before the lesion exon: {ups}"
up20 = ups.pop()
s = str(acbd4_seq["BC048371"].seq).upper()
assert s.count(up20) == 1 and s.count(anchor) == 1, "BC048371: Acbd4 flanking exon anchors not found exactly once"
sk_seq = s[s.find(up20) + 20: s.find(anchor)]
assert sk_seq and rs.count(sk_seq) == 1, f"BC048371 insert ({len(sk_seq)} nt) not found once in the GRCm39 region"
sk = (r0 + rs.find(sk_seq), r0 + rs.find(sk_seq) + len(sk_seq) - 1)
sk_models = sorted(t["id"] for t in lx["Transcript"] if any((e["start"], e["end"]) == sk for e in t["Exon"]))
assert sk not in cex and sk_models, f"Acbd4 skipped exon {sk} not an exon of a non-canonical Ensembl model"
acbd4_cdnas = []
for acc in ACBD4_CDNAS:
    rec = acbd4_seq[acc]
    s = str(rec.seq).upper()
    src = [f for f in rec.features if f.type == "source"][0].qualifiers
    i = s.find(b6_ctx[:15])
    assert i >= 0, f"{acc}: Acbd4 lesion context not found"
    has5 = s[i + 15: i + 20] != b6_ctx[15:20]
    acbd4_cdnas.append(dict(accession=acc, strain=src.get("strain", [""])[0], has_121nt_exon=sk_seq in s,
                            has_5nt=has5, extra_bases=s[i + 15: i + 20] if has5 else "",
                            protein_len=len([f for f in rec.features if f.type == "CDS"][0]
                                            .qualifiers["translation"][0])))
page = re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", (D / "mgi" / "allele_MGI7730719.html")
                                                .read_text(errors="replace"))))
m = re.search(r"deletion\(s\) of (\d+) bp \(location: Chr11:(\d+)-(\d+); GRCm39\)", page)
assert m, "IMPC Acbd4 deletion interval not found on the MGI allele page"
ko_len, ko0, ko1 = int(m.group(1)), int(m.group(2)), int(m.group(3))
origin = re.search(r"Strain of Origin:\s*([^ ]+)", page).group(1)
ko_hits_canonical = [e for e in sorted(cex) if e[0] <= ko1 and e[1] >= ko0]

out = {
    "mgp_strains": len(strains), "mgp_called": called, "mgp_sites": sites,
    "mgp_b6like": b6like, "mgp_b6like_n": {g: len(v) for g, v in b6like.items()},
    "mgp_founders_b6like": founders_b6like,
    "olfml1_concordance": {"agree": agree, "n": len(conc), "pairs": conc},
    "olfml1_cdnas": cdnas, "nm_172907_comment_mentions_frameshift": "frameshift" in nm_comment,
    "refseq": refseq, "mgi_type": mgi_type, "ensembl": ensembl, "mgi_alleles": alleles, "mgi_pheno_rows": pheno,
    "uniprot_mouse_olfml1": uni,
    "acbd4": {"skipped_exon": list(sk), "skipped_exon_len": sk[1] - sk[0] + 1,
              "skipped_exon_models": sk_models,
              "skipped_exon_model_biotypes": sorted({t["biotype"] for t in lx["Transcript"] if t["id"] in sk_models}),
              "skipped_exon_model_biotype_counts": dict(sorted(Counter(t["biotype"] for t in lx["Transcript"]
                                                                       if t["id"] in sk_models).items())),
              "canonical": canon["id"], "canonical_len": canon["Translation"]["length"],
              "lesion_start": p5, "lesion_bases": acbd4_site["alt"], "cdnas": acbd4_cdnas,
              "ko_allele": "Acbd4<em1(IMPC)Kmpc>", "ko_deletion_len": ko_len, "ko_deletion": [ko0, ko1],
              "ko_origin": origin, "ko_contains_skipped_exon": ko0 <= sk[0] and sk[1] <= ko1,
              "ko_overlaps_canonical_exons": ko_hits_canonical},
}
(RES / "records.json").write_text(json.dumps(out, indent=1) + "\n")
print(json.dumps({k: out[k] for k in ("mgp_strains", "mgp_called", "mgp_b6like_n", "mgp_founders_b6like",
                                      "olfml1_concordance", "mgi_type", "mgi_pheno_rows")}, indent=None))
for c in cdnas:
    print(c)
print(json.dumps(out["acbd4"], indent=None))
print(json.dumps(refseq, indent=None)[:1500])
print(uni)
