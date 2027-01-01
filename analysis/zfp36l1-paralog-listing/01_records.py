"""Record trail of the GenCC ZFP36L1 assertion for oocyte maturation defect 13 (OMIM 620154, MONDO:0859330).

Reads the GenCC export, PanelApp Australia and Genomics England PanelApp records, PubMed records of the cited papers,
and the disease-gene tables of HPO, Orphanet, ClinGen, MedGen, Monarch, and the UCSC Genome Browser GenCC track.
Writes
  results/input_sha256.tsv          SHA-256 of every input file
  results/gencc_zfp36_rows.tsv      GenCC rows for ZFP36, ZFP36L1, and ZFP36L2
  results/gencc_oomd13_rows.tsv     every GenCC row for the disease
  results/cited_papers.tsv          cited PMIDs: title and counts of ZFP36L1 and ZFP36L2 names in title and abstract
  results/panelapp_trail.tsv        PanelApp Australia reviews and activity-log events for ZFP36L1 and ZFP36L2
  results/resource_matrix.tsv       for each resource and gene, whether it links the gene to the disease
  results/records_summary.json      counts used in numbers.json
"""
import hashlib
import html
import json
import re
import xml.etree.ElementTree as ET

import pandas as pd

from common import DATA, PUBLIC, RES, L1_ALIASES, L2_ALIASES

OOMD13 = {"MONDO:0859330", "OMIM:620154"}
out = {}

# ---------- input checksums
files = sorted(p for p in DATA.rglob("*") if p.is_file() and "samples" not in p.parts) + [PUBLIC / "raw" / "clinvar_variant_summary.txt.gz"]
rows = []
for p in files:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    rows.append({"file": str(p.relative_to(DATA)) if DATA in p.parents else "public/raw/" + p.name,
                 "bytes": p.stat().st_size, "sha256": h.hexdigest()})
pd.DataFrame(rows).sort_values("file").to_csv(RES / "input_sha256.tsv", sep="\t", index=False)

# ---------- GenCC
g = pd.read_csv(DATA / "gencc" / "gencc_submissions.tsv", sep="\t", dtype=str)
out["gencc_rows"] = len(g)
out["gencc_max_run_date"] = g.submitted_run_date.max()
cols = ["gene_symbol", "disease_curie", "disease_title", "disease_original_curie", "classification_title", "moi_title",
        "submitter_title", "submitted_as_disease_name", "submitted_as_date", "submitted_as_pmids", "submitted_run_date"]
z = g[g.gene_symbol.isin(["ZFP36", "ZFP36L1", "ZFP36L2"])][cols].sort_values(["gene_symbol", "disease_curie", "submitter_title"])
z.to_csv(RES / "gencc_zfp36_rows.tsv", sep="\t", index=False)
o = g[g.disease_curie.isin(OOMD13) | g.disease_original_curie.isin(OOMD13)][cols].sort_values(["gene_symbol", "submitter_title"])
o.to_csv(RES / "gencc_oomd13_rows.tsv", sep="\t", index=False)
print("GenCC rows for oocyte maturation defect 13:\n" + o[["gene_symbol", "classification_title", "submitter_title", "submitted_as_pmids"]].to_string(index=False))
l1 = o[o.gene_symbol == "ZFP36L1"]
assert len(l1) == 1, f"expected one ZFP36L1 row for the disease, found {len(l1)}"
l1 = l1.iloc[0]
out["gencc_l1_submitter"] = l1.submitter_title
out["gencc_l1_classification"] = l1.classification_title
out["gencc_l1_moi"] = l1.moi_title
out["gencc_l1_submitted_date"] = l1.submitted_as_date[:10]
out["gencc_l1_pmids"] = sorted(re.findall(r"\d+", l1.submitted_as_pmids))
out["gencc_oomd13_gene_rows"] = int(len(o))
out["gencc_oomd13_genes"] = sorted(o.gene_symbol.unique())
out["gencc_l2_rows_oomd13"] = int((o.gene_symbol == "ZFP36L2").sum())
out["gencc_l2_oomd13_submitters"] = sorted(o[o.gene_symbol == "ZFP36L2"].submitter_title)
pa = g[g.submitter_title == "PanelApp Australia"]
out["gencc_panelapp_aus_rows"] = int(len(pa))
out["gencc_panelapp_aus_top_date"] = pa.submitted_as_date.str[:10].value_counts().index[0]
out["gencc_panelapp_aus_rows_top_date"] = int(pa.submitted_as_date.str[:10].value_counts().iloc[0])
out["gencc_panelapp_aus_l2_rows"] = int((pa.gene_symbol == "ZFP36L2").sum())

# ---------- PubMed records of cited papers
alias_l1 = re.compile(r"(?<![A-Za-z0-9])(" + "|".join(re.escape(a) for a in L1_ALIASES) + r")(?![A-Za-z0-9])", re.I)
alias_l2 = re.compile(r"(?<![A-Za-z0-9])(" + "|".join(re.escape(a) for a in L2_ALIASES) + r")(?![A-Za-z0-9])", re.I)
atp_pb = re.compile(r"(?<![A-Za-z0-9])(ATP5PB|ATP5F1|PIG47)(?![A-Za-z0-9])", re.I)
atp_f1b = re.compile(r"(?<![A-Za-z0-9])(ATP5F1B|ATP5B|ATPMB|ATPSB)(?![A-Za-z0-9])", re.I)
root = ET.parse(DATA / "pubmed" / "cited_records.xml").getroot()
cp = []
for art in root.findall(".//PubmedArticle"):
    pm = art.findtext(".//MedlineCitation/PMID")
    title = "".join(art.find(".//ArticleTitle").itertext())
    ab = " ".join("".join(a.itertext()) for a in art.findall(".//Abstract/AbstractText"))
    t = title + " " + ab
    cp.append({"pmid": pm, "year": art.findtext(".//PubDate/Year") or art.findtext(".//ArticleDate/Year"), "title": title,
               "n_ZFP36L1_names": len(alias_l1.findall(t)), "n_ZFP36L2_names": len(alias_l2.findall(t)),
               "n_ATP5PB_names": len(atp_pb.findall(t)), "n_ATP5F1B_names": len(atp_f1b.findall(t))})
cp = pd.DataFrame(cp).sort_values("pmid")
cp.to_csv(RES / "cited_papers.tsv", sep="\t", index=False)
print(cp.drop(columns="title").to_string(index=False))
c2 = cp[cp.pmid.isin(out["gencc_l1_pmids"])]
assert len(c2) == 2
out["cited_l1_mentions"] = int(c2.n_ZFP36L1_names.sum())
out["cited_l2_mentions"] = int(c2.n_ZFP36L2_names.sum())
out["cited_l2_mentions_by_pmid"] = {r.pmid: int(r.n_ZFP36L2_names) for r in c2.itertuples()}
atp = cp[cp.pmid == "36239646"].iloc[0]
out["atp_paper_atp5pb_mentions"] = int(atp.n_ATP5PB_names)
out["atp_paper_atp5f1b_mentions"] = int(atp.n_ATP5F1B_names)

# ---------- PanelApp Australia
def page_text(path):
    s = open(path, encoding="utf-8", errors="replace").read()
    s = re.sub(r"<script.*?</script>|<style.*?</style>", " ", s, flags=re.S)
    return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", s)))

au = {}
for gname in ["ZFP36L1", "ZFP36L2", "ATP5PB", "ATP5F1B"]:
    au[gname] = json.load(open(DATA / "panelapp" / f"aus_genes_{gname}.json"))["results"]
l1rec = [r for r in au["ZFP36L1"] if r["panel"]["id"] == 137]
assert len(au["ZFP36L1"]) == 1 and len(l1rec) == 1, "ZFP36L1 is expected on the Mendeliome only"
l1rec = l1rec[0]
out["pa_l1_panels"] = [r["panel"]["name"] for r in au["ZFP36L1"]]
out["pa_l1_confidence"] = int(l1rec["confidence_level"])
out["pa_l1_phenotypes"] = l1rec["phenotypes"]
out["pa_l1_publications"] = sorted(l1rec["publications"])
out["pa_mendeliome_version"] = l1rec["panel"]["version"]
out["pa_l2_panels"] = sorted(f'{r["panel"]["name"]} ({r["confidence_level"]})' for r in au["ZFP36L2"])
ev = json.load(open(DATA / "panelapp" / "aus_137_ZFP36L1_evaluations.json"))["results"]
out["pa_l1_reviews"] = sorted([{"date": e["created"][:10], "rating": e["rating"], "publications": e["publications"],
                                "phenotypes": e["phenotypes"]} for e in ev], key=lambda x: x["date"])
txt = page_text(DATA / "panelapp" / "aus_137_gene_ZFP36L1.html")
m = re.search(r"(Two women reported with bi-allelic variants in this gene.*?Mouse model supports gene-disease association\.)", txt)
assert m, "review text of the 2022 ZFP36L1 review not found on the PanelApp page"
out["pa_l1_review_2022_text"] = m.group(1)
m = re.search(r"(Some descriptions of association with cancer.*?no patients with germline disease identified\.)", txt)
assert m, "2021 review text not found"
out["pa_l1_review_2021_text"] = m.group(1)
atxt = page_text(DATA / "panelapp" / "aus_137_gene_ATP5PB.html")
m = re.search(r"(Identical twins reported with a de novo missense variant in this gene[^.]*\.)", atxt)
assert m, "ATP5PB review text not found"
out["pa_atp5pb_review_text"] = m.group(1)
atp_rec = [r for r in au["ATP5PB"] if r["panel"]["id"] == 137][0]
out["pa_atp5pb_confidence"] = int(atp_rec["confidence_level"])
out["pa_atp5pb_phenotypes"] = atp_rec["phenotypes"]
out["pa_atp5pb_publications"] = atp_rec["publications"]
out["pa_atp5f1b_phenotypes"] = sorted({p for r in au["ATP5F1B"] for p in r["phenotypes"]})
act = json.load(open(DATA / "panelapp" / "aus_137_activities.json"))
out["pa_mendeliome_activity_entries"] = len(act)
trail = [{"date": a["created"][:10], "gene": a["entity_name"], "text": a["text"].split("\n")[0][:160]}
         for a in act if a.get("entity_name") in ("ZFP36L1", "ZFP36L2")]
trail = pd.DataFrame(trail).sort_values(["gene", "date", "text"])
trail.to_csv(RES / "panelapp_trail.tsv", sep="\t", index=False)
t1 = trail[trail.gene == "ZFP36L1"]
t2 = trail[trail.gene == "ZFP36L2"]
out["pa_l1_first_activity"] = t1.date.min()
out["pa_l1_last_nonmigration_activity"] = t1[~t1.text.str.contains("gene set migration")].date.max()
out["pa_l2_first_activity_mendeliome"] = t2.date.min()
print(trail.to_string(index=False))

# ---------- other resources: does each link ZFP36L1 / ZFP36L2 to the disease (or to any reproductive phenotype)?
REPRO = re.compile(r"infertil|oocyte|ovum|zygot|embryo.*arrest|preimplantation|maturation arrest|fertili[sz]ation failure", re.I)
mat = []
DIS_RX = re.compile(r"620154|MONDO:0859330")  # the disorder's MIM and MONDO identifiers
ORPHA_DIS = "ORPHA:488191"  # Orphanet has no entry for this subtype; its broader entry is used
def add(resource, gene, links, repro, note):
    mat.append({"resource": resource, "gene": gene, "links_disease": bool(links), "links_reproductive": bool(repro), "note": note})

for gname in ["ZFP36L1", "ZFP36L2"]:
    r = o[o.gene_symbol == gname]
    add("GenCC", gname, len(r) > 0, len(r) > 0, "; ".join(f"{x.submitter_title} ({x.classification_title})" for x in r.itertuples()))
    recs = au[gname]
    add("PanelApp Australia", gname, any("620154" in " ".join(x["phenotypes"]) for x in recs), any("620154" in " ".join(x["phenotypes"]) for x in recs),
        "; ".join(f'{x["panel"]["name"]} confidence {x["confidence_level"]}' for x in recs))
    e = json.load(open(DATA / "panelapp" / f"england_genes_{gname}.json"))
    if e["count"] != len(e["results"]):
        raise SystemExit(f"Genomics England PanelApp {gname}: paged result")
    add("Genomics England PanelApp", gname, any(DIS_RX.search(" ".join(x.get("phenotypes", []))) for x in e["results"]),
        e["count"] > 0, f'{e["count"]} panel records')
# HPO
h = pd.read_csv(DATA / "resources" / "hpo_genes_to_disease.txt", sep="\t", dtype=str)
for gname in ["ZFP36L1", "ZFP36L2"]:
    r = h[h.gene_symbol == gname]
    add("HPO annotations", gname, (r.disease_id == "OMIM:620154").any(), len(r) > 0, ";".join(sorted(r.disease_id)))
out["hpo_620154_genes"] = sorted(h[h.disease_id == "OMIM:620154"].gene_symbol)
# Orphanet
orx = ET.parse(DATA / "resources" / "orphanet_en_product6.xml").getroot()
orpha = {"ZFP36L1": [], "ZFP36L2": []}
for d in orx.iter("Disorder"):
    name = d.findtext("Name")
    num = d.findtext("OrphaCode")
    for gnode in d.iter("Gene"):
        s = gnode.findtext("Smb")
        if s in orpha:
            orpha[s].append(f"ORPHA:{num} {name}")
for gname, lst in orpha.items():
    add("Orphanet", gname, any(x.startswith(ORPHA_DIS + " ") for x in lst), any(REPRO.search(x) for x in lst), "; ".join(sorted(lst)))
out["orphanet"] = {k: sorted(v) for k, v in orpha.items()}
# ClinGen gene-disease validity
cg = pd.read_csv(DATA / "resources" / "clingen_gene_validity.csv", skiprows=[0, 1, 2, 3, 5], dtype=str)
for gname in ["ZFP36L1", "ZFP36L2"]:
    r = cg[cg["GENE SYMBOL"] == gname]
    add("ClinGen gene validity", gname, r["DISEASE ID (MONDO)"].astype(str).str.contains(DIS_RX).any(), len(r) > 0,
        f"{len(r)} curations")
out["clingen_rows_total"] = int(len(cg))
# MedGen (OMIM disease record)
mg = json.load(open(DATA / "resources" / "medgen_1824041.json"))["result"]["1824041"]
mgenes = re.findall(r'<Gene gene_id="\d+"[^>]*>([^<]+)</Gene>', mg["conceptmeta"])
for gname in ["ZFP36L1", "ZFP36L2"]:
    add("MedGen (OMIM)", gname, gname in mgenes, gname in mgenes, "genes of MedGen 1824041: " + ",".join(mgenes))
out["medgen_genes"] = mgenes
# Monarch
mo = json.load(open(DATA / "resources" / "monarch_MONDO_0859330.json"))["items"]
mon = [i["subject_label"] for i in mo]
mh = json.load(open(DATA / "resources" / "monarch_HGNC_1107.json"))
mh_dis = [i for i in mh["items"] if "Disease" in i["category"] or i["object"].startswith("MONDO:")]
assert mh["total"] <= 500, "Monarch ZFP36L1 associations exceed one page"
for gname in ["ZFP36L1", "ZFP36L2"]:
    add("Monarch", gname, gname in mon, gname in mon or (gname == "ZFP36L1" and len(mh_dis) > 0),
        f"disease subjects: {','.join(mon)}; ZFP36L1 disease associations: {len(mh_dis)}")
out["monarch_disease_genes"] = mon
out["monarch_l1_disease_associations"] = len(mh_dis)
# UCSC Genome Browser GenCC track at the ZFP36L1 locus
for gname in ["ZFP36L1", "ZFP36L2"]:
    uc = json.load(open(DATA / "resources" / f"ucsc_hg38_genCC_{gname}.json"))["genCC"]
    ucg = [i for i in uc if i["gene_symbol"] == gname]
    hit = any(i["disease_curie"] in OOMD13 for i in ucg)
    add("UCSC Genome Browser GenCC track", gname, hit, hit,
        "; ".join(f'{i["disease_title"]} {i["classification_title"]} {i["submitter_title"]}' for i in ucg))
    out[f"ucsc_{gname}_items"] = sorted([{k: i[k] for k in ("disease_title", "classification_title", "submitter_title", "sgc_id")}
                                         for i in ucg], key=lambda d: d["sgc_id"])
M = pd.DataFrame(mat)
M.to_csv(RES / "resource_matrix.tsv", sep="\t", index=False)
print(M.to_string(index=False))
ind = M[(M.gene == "ZFP36L1") & ~M.resource.isin(["GenCC", "PanelApp Australia", "UCSC Genome Browser GenCC track"])]
out["independent_resources_checked"] = sorted(ind.resource)
out["independent_resources_linking_l1"] = int(ind.links_reproductive.sum())
json.dump(out, open(RES / "records_summary.json", "w"), indent=1, sort_keys=True)
print("01_records.py done")
