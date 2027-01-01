"""Step 5: verify, in today's copies of the published documents, where the legacy names are printed for these reagents.

Each document (full-text XML, Supplementary Data workbooks, Word supplements, GWAS Catalog study records) is searched
with fixed patterns for the reagent IDs (10569-28, 6373-54, 9275-2 in any separator form), the legacy and measured
gene names, and the instruments. Every matching table row or sentence is written to results/documents.tsv with its
location. Instruments are placed on GRCh38 with the Ensembl variant records and compared with the measured gene's
transcription start site (GENCODE v44) and the reagent's Iceland pQTL lead. Classification rule:
  definite  - the legacy name is printed together with the reagent ID, or with an instrument within 1 Mb of the
              measured gene;
  probable  - the legacy name is printed for a protein measured with SomaScan v4 data (no reagent ID or instrument
              shown); no SomaScan v4-or-later reagent maps to the legacy gene (step 2), so it can only be this reagent;
  current   - the measured gene's name is printed with the reagent ID.
Also summarises the version and correction status of each record (results/record_versions.tsv) and the registry
records for clinical-stage agents (results/trials.tsv). Outputs: results/documents.tsv, results/papers.tsv.
"""
import html
import json
import math
import re
import sys
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import openpyxl  # noqa: E402
from common import CONFLICT, DL, RES, TAB, WINDOW, read_tsv, write_tsv  # noqa: E402

P = DL / "papers"
ID = {"10569_28": r"10569[-_.]28", "6373_54": r"6373[-_.]54", "9275_2": r"9275[-_.]2(?![0-9])"}
LEGACY = {"SCGB1A1": "10569_28", "SEMG2": "6373_54", "CTSL": "9275_2"}
MEASURED = {"MFAP2": "10569_28", "DLK1": "6373_54", "SIGLEC5": "9275_2"}
ANY_ID = re.compile("|".join(ID.values()))
ANY_NAME = re.compile(r"\b(SCGB1A1|SEMG2|CTSL|CC16)\b|[Ss]emenogelin|[Uu]teroglobin|[Cc]athepsin L\b")


def squash(s):
    return re.sub(r"\s+", " ", html.unescape(s)).strip()


def xml_rows(path):
    s = open(path, encoding="utf-8").read()
    for r in re.findall(r"<tr[^>]*>(.*?)</tr>", s, flags=re.S):
        cells = [squash(re.sub(r"<[^>]+>", "", c)) for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", r, flags=re.S)]
        yield " | ".join(cells)


def xml_sentences(path):
    s = open(path, encoding="utf-8").read()
    s = re.sub(r"<table-wrap.*?</table-wrap>", " ", s, flags=re.S)
    for para in re.findall(r"<p[^>]*>(.*?)</p>", s, flags=re.S):
        t = squash(re.sub(r"<[^>]+>", "", para))
        for sent in re.split(r"(?<=[.;])\s+(?=[A-Z(])", t):
            yield sent


def docx_rows(path):
    x = zipfile.ZipFile(path).read("word/document.xml").decode("utf-8")
    for r in re.findall(r"<w:tr[ >].*?</w:tr>", x, flags=re.S):
        cells = []
        for c in re.findall(r"<w:tc>.*?</w:tc>", r, flags=re.S):
            c = re.sub(r"<w:instrText[^>]*>.*?</w:instrText>", "", c, flags=re.S)   # drop reference-manager field codes
            cells.append(squash(re.sub(r"<[^>]+>", "", c)))
        yield " | ".join(cells)


def xlsx_rows(path):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    for ws in wb.worksheets:
        title = None
        for r in ws.iter_rows(values_only=True):
            vals = ["" if v is None else squash(str(v)) for v in r]
            if title is None:
                title = " ".join(v for v in vals if v)[:120]
            yield ws.title, title, " | ".join(vals).rstrip(" |")
    wb.close()


# instrument positions on GRCh38 and distances
gencode_tss = {}
for r in read_tsv(RES / "pqtl_sweep.tsv"):
    if r["class"] == "conflict":
        gencode_tss[r["measured_gene"]] = (r["measured_chr"], int(r["measured_TSS"]))
lead = {}
for r in read_tsv(RES / "olink_line.tsv"):
    if r["role"] == "measured":
        c, pos = r["reagent_lead"].split(":")
        lead[r["SeqId"]] = (c, int(pos))
variant = {}
for f in sorted((DL / "ensembl").glob("rs*.json")):
    d = json.load(open(f))
    m = next(x for x in d["mappings"] if x["assembly_name"] == "GRCh38" and re.fullmatch(r"[0-9XY]+", x["seq_region_name"]))
    variant[d["name"]] = ("chr" + m["seq_region_name"], int(m["start"]))


def place(rsid, sid):
    """GRCh38 position of an instrument, distance to the measured gene TSS and to the reagent's Iceland lead."""
    if rsid not in variant:
        return {}
    c, pos = variant[rsid]
    gene = next(g for s, _, g in CONFLICT if s == sid)
    tc, tss = gencode_tss[gene]
    lc, lp = lead[sid]
    return {"instrument": rsid, "instrument_grch38": f"{c}:{pos}",
            "dist_to_measured_tss": abs(pos - tss) if c == tc else "other chromosome",
            "within_1mb_measured": c == tc and abs(pos - tss) <= WINDOW,
            "dist_to_reagent_lead": abs(pos - lp) if c == lc else "other chromosome"}


ev = []


def add(paper, doc, where, text, sid, printed, **kw):
    row = {"paper": paper, "document": doc, "location": where, "reagent": sid, "name_printed": printed,
           "instrument": "", "instrument_grch38": "", "dist_to_measured_tss": "", "within_1mb_measured": "",
           "dist_to_reagent_lead": "", "text": text[:400]}
    row.update(kw)
    ev.append(row)


def ids_in(text):
    return [sid for sid, pat in ID.items() if re.search(pat, text)]


# 1. Gudjonsson et al. 2022 (AGES-Reykjavik): every workbook row that carries one of the three reagent IDs, and the
# signal rows (Supplementary Data 3) of the separate reagent for each measured protein (from step 4), which show whether
# the measured protein is also reported under its current name
SEPARATE = {r["separate_reagent"]: (r["SeqId"], r["measured_gene"]) for r in read_tsv(RES / "pair_overlap.tsv")}
SEP_ID = re.compile(r"\b(" + "|".join(SEPARATE) + r")_\d+\b")
for f in sorted((P / "PMC8789779").glob("*.xlsx"), key=lambda p: int(re.search(r"MOESM(\d+)", p.name).group(1))):
    for sheet, title, line in xlsx_rows(f):
        sids = ids_in(line)
        sep = SEP_ID.search(line)
        if not sids and sep and title.startswith("Supplementary Data 3 "):
            sid, gene = SEPARATE[sep.group(1)]
            if re.search(rf"\b{gene}\b", line):
                add("Gudjonsson 2022", f.name, f"{title.split(' - ')[0]} ({sheet}), separate reagent {sep.group(1)}",
                    line, sid, gene)
            continue
        if not sids:
            continue
        sid = sids[0]
        names = [n for n in LEGACY if re.search(rf"\b{n}\b", line)] + [n for n in MEASURED if re.search(rf"\b{n}\b", line)]
        rs = re.findall(r"\brs\d+\b", line)
        kw = place(rs[0], sid) if rs and rs[0] in variant else {}
        add("Gudjonsson 2022", f.name, f"{title.split(' - ')[0]} ({sheet})", line, sid, "|".join(names), **kw)
# Supplementary Data 6: cis-signal counts per protein (rows keyed by the legacy gene name)
for sheet, title, line in xlsx_rows(P / "PMC8789779" / "41467_2021_27850_MOESM8_ESM.xlsx"):
    first = line.split(" | ")[0]
    if first in LEGACY:
        add("Gudjonsson 2022", "41467_2021_27850_MOESM8_ESM.xlsx", f"{title.split(' - ')[0]} ({sheet})", line,
            LEGACY[first], first, n_signals=line.split(" | ")[1], n_cis=line.split(" | ")[3])

# 2. GWAS Catalog study records of the AGES summary statistics, and the Fenland records for comparison
for f in sorted((DL / "gwascat").glob("GCST*.json")):
    d = json.load(open(f))
    m = re.search(r"protein (\S+)$", d["disease_trait"])
    name = m.group(1) if m else d["disease_trait"]
    sid = LEGACY.get(name, "")
    add("GWAS Catalog", f.name, f"study {d['accession_id']} (PMID {d['pubmed_id']})",
        f"{d['accession_id']} | {d['disease_trait']} | {d['initial_sample_size']} | summary statistics: {d['full_summary_stats_available']}",
        sid, name if sid else "")

# 3. Considine et al. 2021 (Gynecol Oncol), 4. Kaiser et al. 2023 (NPJ Parkinson's Dis), 5. Ikelaar et al. 2025
for paper, pmc in (("Considine 2021", "PMC7855757"), ("Kaiser 2023", "PMC9922273"), ("Ikelaar 2025", "PMC12518512")):
    f = P / pmc / f"{pmc}.1.xml"
    for line in xml_rows(f):
        names = [n for n in list(LEGACY) + list(MEASURED) if re.search(rf"\b{n}\b", line)]
        sids = ids_in(line)
        rs = [x for x in re.findall(r"\brs\d+\b", line) if x in variant]
        if (sids or rs) and names:
            sid = sids[0] if sids else (LEGACY.get(names[0]) or MEASURED.get(names[0]))
            add(paper, f.name, "table row", line, sid, "|".join(names), **(place(rs[0], sid) if rs else {}))
    for sent in xml_sentences(f):
        if re.search(r"SEMG2 is encoded|SEMG2 and DLK1|SEMG2 \(Semenogelin-2\)", sent):
            add(paper, f.name, "main text", sent, "6373_54", "SEMG2")

# 6. Axelsson et al. 2024 (Respir Res): Additional file 6 rows and the main-text sentence
f = P / "PMC10797790" / "12931_2023_2587_MOESM6_ESM.docx"
for line in docx_rows(f):
    if ids_in(line):
        add("Axelsson 2024", f.name, "Additional file 6, Table S2", line, ids_in(line)[0],
            "|".join(n for n in ("CC16", "SCGB1A1") if n in line))
for sent in xml_sentences(P / "PMC10797790" / "PMC10797790.1.xml"):
    if "SCGB1A1 (β" in sent or "SCGB1A1 (β" in sent.replace(" ", " "):
        add("Axelsson 2024", "PMC10797790.1.xml", "main text", sent, "10569_28", "SCGB1A1")

# 7. Wen et al. 2025 (J Cachexia Sarcopenia Muscle): instruments (Table S4), tiers (Table S28), main-text table
UNI = {"P11684": "10569_28", "Q02383": "6373_54", "P07711": "9275_2"}
UNI_NAME = {"P11684": "SCGB1A1", "Q02383": "SEMG2", "P07711": "CTSL"}
for sheet, title, line in xlsx_rows(P / "PMC11825984" / "JCSM-16-e13720-s002.xlsx"):
    cells = line.split(" | ")
    if sheet == "Table S4" and len(cells) > 11 and cells[11] in UNI:
        sid = UNI[cells[11]]
        add("Wen 2025", "JCSM-16-e13720-s002.xlsx", "Table S4 (instruments)", line, sid, UNI_NAME[cells[11]],
            source=cells[0], cis_trans=cells[10], **place(cells[1], sid))
    if sheet in ("Table S19", "Table S28") and any(u in cells for u in UNI):
        u = next(u for u in UNI if u in cells)
        add("Wen 2025", "JCSM-16-e13720-s002.xlsx", sheet, line, UNI[u], UNI_NAME[u])
    if sheet == "Table S28" and "P80370" in cells:
        add("Wen 2025", "JCSM-16-e13720-s002.xlsx", sheet, line, "6373_54", "DLK1")
for line in xml_rows(P / "PMC11825984" / "PMC11825984.1.xml"):
    if "Q02383" in line:
        add("Wen 2025", "PMC11825984.1.xml", "main-text table", line, "6373_54", "SEMG2")

# 8. Wei et al. 2025 (Front Neurol) and its correction; 9. Qian et al. 2024 (J Prev Alzheimers Dis)
for paper, pmc, pat, sid, name in (("Wei 2025", "PMC12545141", r"\bSEMG2\b", "6373_54", "SEMG2"),
                                   ("Wei 2025 correction", "PMC12646169", r"\bSEMG2\b", "6373_54", "SEMG2"),
                                   ("Qian 2024", "PMC11573867", r"cathepsin L \(CTSL\)", "9275_2", "CTSL")):
    f = P / pmc / f"{pmc}.1.xml"
    for sent in xml_sentences(f):
        if re.search(pat, sent) or re.search(r"deCODE|Decode Genetics|35,559|4,907", sent):
            add(paper, f.name, "main text", sent, sid, name if re.search(pat, sent) else "")
f = P / "PMC11573867" / "42414_2024_355_MOESM1_ESM.docx"
for line in docx_rows(f):
    if re.search(r"\bCTSL\b", line):
        add("Qian 2024", f.name, "supplementary table", line, "9275_2", "CTSL",
            instrument="none shown" if not re.search(r"\brs\d+", line) else re.findall(r"\brs\d+", line)[0])

write_tsv(RES / "documents.tsv", ev)

# per-paper classification
papers = [
    ("Considine 2021", 2021, "Gynecologic Oncology", "PMC7855757", "INTERVAL"),
    ("Gudjonsson 2022", 2022, "Nature Communications", "PMC8789779", "AGES-Reykjavik"),
    ("Kaiser 2023", 2023, "NPJ Parkinson's Disease", "PMC9922273", "own cerebrospinal fluid SomaScan data"),
    ("Axelsson 2024", 2024, "Respiratory Research", "PMC10797790", "AGES-Reykjavik"),
    ("Qian 2024", 2024, "Journal of Prevention of Alzheimer's Disease", "PMC11573867", "deCODE"),
    ("Wen 2025", 2025, "Journal of Cachexia, Sarcopenia and Muscle", "PMC11825984", "AGES-Reykjavik; INTERVAL"),
    ("Wei 2025", 2025, "Frontiers in Neurology", "PMC12545141", "deCODE"),
    ("Ikelaar 2025", 2025, "Nature Communications", "PMC12518512", "own SomaScan data"),
]
out = []
for key, year, journal, pmc, data in papers:
    rows = [e for e in ev if e["paper"] in (key, key + " correction")]
    legacy_with_id = [e for e in rows if any(n in e["name_printed"].split("|") for n in list(LEGACY) + ["CC16"]) and ids_in(e["text"])]
    legacy_with_instr = [e for e in rows if any(n in e["name_printed"].split("|") for n in LEGACY) and e["within_1mb_measured"] is True]
    legacy_any = [e for e in rows if any(n in e["name_printed"].split("|") for n in list(LEGACY) + ["CC16"])]
    current = [e for e in rows if any(n in e["name_printed"].split("|") for n in MEASURED) and ids_in(e["text"])
               and not any(n in e["name_printed"].split("|") for n in LEGACY)]
    if legacy_with_id or legacy_with_instr:
        cls = "definite"
    elif legacy_any:
        cls = "probable"
    elif current:
        cls = "current name"
    else:
        cls = "not found"
    names = sorted({n for e in legacy_any for n in e["name_printed"].split("|") if n in LEGACY})
    out.append({"paper": key, "year": year, "journal": journal, "pmcid": pmc, "data_source": data, "class": cls,
                "legacy_names": "|".join(names), "rows_with_reagent_id": len(legacy_with_id),
                "rows_with_instrument_at_measured_gene": len(legacy_with_instr), "evidence_rows": len(rows)})
write_tsv(RES / "papers.tsv", out)
for o in out:
    print(o)

# record versions and corrections (bucket listings and Crossref, saved by fetch_data.sh)
ver = []
for f in sorted((DL / "versions").glob("*_s3_listing.xml")):
    pmc = f.name.split("_")[0]
    versions = sorted(set(re.findall(rf"<Key>{pmc}\.(\d+)/", f.read_text())), key=int)
    cr = json.load(open(DL / "versions" / f"{pmc}_crossref.json"))["message"]
    upd = cr.get("updated-by") or []
    ver.append({"pmcid": pmc, "doi": cr["DOI"], "pmc_versions": "|".join(versions),
                "corrections": "|".join(f"{u['type']} {u['DOI']} {u['updated']['date-time'][:10]}" for u in upd) or "none"})
write_tsv(RES / "record_versions.tsv", ver)
for v in ver:
    print(v)

# registry records for the agents named on the page
tr = []
for f in sorted((DL / "ctgov").glob("NCT*.json")):
    d = json.load(open(f))["protocolSection"]
    ints = d.get("armsInterventionsModule", {}).get("interventions", [])
    tr.append({"nct": d["identificationModule"]["nctId"], "title": d["identificationModule"].get("briefTitle", ""),
               "phases": "|".join(d.get("designModule", {}).get("phases", [])),
               "status": d["statusModule"]["overallStatus"],
               "interventions": "|".join(i.get("name", "") for i in ints),
               "intervention_text": " ".join(i.get("description", "") for i in ints)[:300],
               "conditions": "|".join(d.get("conditionsModule", {}).get("conditions", []))})
write_tsv(RES / "trials.tsv", tr)
for t in tr:
    print(t)

# intervention-field searches for the proteins with no known agent
qs = []
for f in sorted((DL / "ctgov").glob("query_intr_*.json")):
    d = json.load(open(f))
    qs.append({"query": f.stem.replace("query_intr_", "").replace("_", " "), "studies": len(d.get("studies", []))})
write_tsv(RES / "trial_searches.tsv", qs)
print(qs)

# The same protein reported under two names: paired estimates for a legacy-named reagent and the separate reagent for
# the measured protein, within one paper (Wang 2026 step-3 betas; Considine 2021 odds ratios; Wei 2025 odds ratios)
pairs, s38 = [], {}
for r in read_tsv(TAB / "wang_S38.tsv"):
    s38[(r["Protein"].split("_")[0] + "_" + r["Protein"].split("_")[1], r["Metabolic trait"], r["Disease"])] = r
for r in read_tsv(RES / "rows_three.tsv"):
    if r["pair_in_separate_reagent"] != "True":
        continue
    o = s38[(r["separate_reagent"], r["metabolic_trait"], r["disease_code"])]
    pairs.append({"paper": "Wang 2026", "class": "definite", "measured_gene": r["measured_gene"], "legacy_reagent": r["SeqId"],
                  "pair": f"{r['metabolic_trait']} -> {r['disease_code']}", "scale": "beta (step 3)",
                  "legacy_estimate": float(r["beta_step3"]), "measured_estimate": float(o["beta_step3"])})
row = next(e for e in ev if e["paper"] == "Considine 2021" and e["location"] == "table row" and e["text"].startswith("SEMG2"))
row_d = next(e for e in ev if e["paper"] == "Considine 2021" and e["location"] == "table row" and e["text"].startswith("DLK1"))
c_s, c_d = row["text"].split(" | "), row_d["text"].split(" | ")
pairs.append({"paper": "Considine 2021", "class": "definite", "measured_gene": "DLK1", "legacy_reagent": "6373_54",
              "pair": "ovarian cancer (odds ratio)", "scale": "log odds ratio",
              "legacy_estimate": math.log(float(c_s[8])), "measured_estimate": math.log(float(c_d[8])),
              "legacy_printed": f"{c_s[8]} ({c_s[9]} to {c_s[10]})", "measured_printed": f"{c_d[8]} ({c_d[9]} to {c_d[10]})",
              "p_printed": c_s[11]})
wei = " ".join(xml_sentences(P / "PMC12545141" / "PMC12545141.1.xml"))
est = {}
for g in ("DLK1", "SEMG2"):
    m = re.search(rf"{g} ?\(p = ([0-9.]+), 95% CI = ([0-9.]+) \[([0-9.]+)[–-]([0-9.]+)\]\)", wei)
    if not m:
        raise ValueError(f"Wei 2025: no estimate found for {g}")
    est[g] = m.groups()
pairs.append({"paper": "Wei 2025", "class": "probable", "measured_gene": "DLK1", "legacy_reagent": "6373_54",
              "pair": "postherpetic neuralgia (odds ratio)", "scale": "log odds ratio",
              "legacy_estimate": math.log(float(est["SEMG2"][1])), "measured_estimate": math.log(float(est["DLK1"][1])),
              "legacy_printed": f"{est['SEMG2'][1]} ({est['SEMG2'][2]} to {est['SEMG2'][3]}), p {est['SEMG2'][0]}",
              "measured_printed": f"{est['DLK1'][1]} ({est['DLK1'][2]} to {est['DLK1'][3]}), p {est['DLK1'][0]}"})
write_tsv(RES / "paired_estimates.tsv", pairs)
for p_ in pairs:
    print(p_)

# Does the 2026 study's main text mention any of the six genes? (full-text XML with the reference list removed;
# tables and captions are kept, so a count of 0 also covers the main text)
x = open(DL / "wang2026" / "PMC13443626.1.xml", encoding="utf-8").read()
body = re.sub(r"<ref-list.*?</ref-list>", " ", x, flags=re.S)
body = re.sub(r"<[^>]+>", " ", body)
mention = [{"gene": g, "mentions": len(re.findall(rf"\b{g}\b", body))} for g in list(LEGACY)[:3] + list(MEASURED)]
write_tsv(RES / "wang_maintext_mentions.tsv", mention)
print(mention)
