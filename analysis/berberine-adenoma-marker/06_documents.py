"""Check the statements this analysis quotes from public documents.

- The article (main PDF and Supporting Information, text extracted with poppler's pdftotext): the stated sample
  numbers, the test named in the figure legends and in the Methods, and the abstract total.
- Crossref and PubMed records of the article: any correction, erratum, comment or update notice; the file list of the
  open-access package and the content of its "Supplemental Table 1".
- The parent trial's abstract (Europe PMC) and two citing reviews (open-access full text).
- ClinicalTrials.gov NCT02226185 (API v2) and its uploaded protocol and statistical analysis plan: whether a tissue or
  NNMT/DNMT1 substudy is mentioned.

Every quoted string must be found (the script stops otherwise). Writes results/documents.json.
"""
import json
import re
import subprocess

from common import RAW, RES, write_json


def pdf_text(name):
    t = subprocess.run(["pdftotext", str(RAW / name), "-"], check=True, capture_output=True, text=True).stdout
    t = t.replace("\ufb01", "fi").replace("\ufb00", "ff").replace("\ufb03", "ffi").replace("\ufb04", "ffl").replace("\u2010", "-").replace("\u2011", "-")
    return re.sub(r"\s+", " ", t)


main = pdf_text("PMC9811437.1.pdf")
supp = pdf_text("ADVS-10-2202642-s001.pdf")
prot = pdf_text("NCT02226185_Prot_SAP_001.pdf")
s002 = pdf_text("ADVS-10-2202642-s002.pdf")
trial = json.load(open(RAW / "epmc_31926918.json"))["resultList"]["result"][0]["abstractText"]


def xml_text(name):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", open(RAW / name).read()))


rev1, rev2 = xml_text("PMC12109476.xml"), xml_text("PMC13039528.xml")

QUOTES = {
    "abstract_62": (main, "the retrospective study of 62 tumor samples from a clinical trial"),
    "abstract_claim": (main, "reduces the tumor recurrence rate of NNMTlow /DNMT1high but not NNMThigh /DNMT1low colorectal adenomas"),
    "text_berberine_15_15": (main, "15 recurrent CRA samples and 15 nonrecurrent CRA samples in Berberine treated group were available and selected"),
    "text_placebo_16_16": (main, "we randomly selected 16 recurrent and 16 nonrecurrent CRA samples in placebo-treated group"),
    "text_all_32": (main, "a strong negative correlation across all 32 CRA samples"),
    "text_conclusion": (main, "it is the NNMTlow /DNMT1high CRAs that are sensitive to Berberine treatment"),
    "legend_6A_30": (main, "30 CRA samples from patients with nonrecurrent (15 samples) or recurrent (15 samples) tumors"),
    "legend_6B_paired": (main, "after Berberine treatment. The p value was calculated by paired t-test (B)"),
    "legend_6C_paired": (main, "P value was calculated by paired t-test (C)"),
    "legend_6EF_16": (main, "E,F) 16 CRA samples from patients with non-recurrent or recurrent tumors after placebo treatment"),
    "legend_6EF_paired": (main, "placebo treatment. The p value was calculated by paired t-test."),
    "methods_unpaired": (main, "Two-tailed unpaired t-test or Wilcox test was used for the comparison between the two groups"),
    "methods_prism": (main, "Data analysis was performed by GraphPad Prism or R Studio"),
    "discussion_prediction": (main, "demonstrates a promising prediction of CRA patients responding to the reagent of Berberine"),
    "specimens_site": (main, "Paraffin-embedded patient samples were obtained from the Western Campus of Renji Hospital"),
    "trial_rates": (main, "recurrence rate is 47% in placebo-treated group while 36% in Berberine treated group"),
    "s6m_legend_32": (supp, "Scatter plot shows the negative correlation between NNMT and DNMT1 expression in 32 CRAs as described in (Figure 6E, 6F)"),
    "protocol_final": (prot, "Final Version (Dec. 22, 2018)"),
    "protocol_feces": (prot, "The feces specimens are preserved for"),
    "protocol_old_tissue": (prot, "The tests of gut microbiota in the tissue and feces specimens"),
    "protocol_new_feces": (prot, "The tests of gut microbiota in feces specimens"),
    "protocol_subgroups": (prot, "We perform predefined subgroup analyses of"),
    "s002_cell_lines": (s002, "Table S1 Section I (Basic Information)"),
    "trial_fas": (trial, "The full analysis set consisted of 429 participants in the berberine group and 462 in the placebo group"),
    "trial_recurrence": (trial, "155 (36%) participants in the berberine group and 216 (47%) in the placebo group were found to have recurrent adenoma"),
    "trial_centres": (trial, "seven hospital centres"),
    "review1": (rev1, "in tumor samples from patients with recurrence, the NNMT expression was elevated while the DNMT1 expression was reduced, resulting in tumor cell resistance to oxidative phosphorylation inhibitors"),
    "review2": (rev2, "colorectal adenoma cells that are reliant on OXPHOS display elevated levels of DNA methyltransferase 1 and reduced levels of N-methyltransferase expression"),
}
found = {}
for k, (text, q) in QUOTES.items():
    if q not in text:
        raise SystemExit(f"quote not found ({k}): {q}")
    found[k] = q

out = {"quotes": found}
reg = json.load(open(RAW / "NCT02226185.json"))
s = json.dumps(reg).lower()
out["registry_term_counts"] = {t: s.count(t) for t in ("nnmt", "dnmt", "methyltransferase", "tissue", "biomarker",
                                                       "immunohisto")}
out["protocol_term_counts"] = {t: prot.lower().count(t) for t in ("nnmt", "dnmt", "methyltransferase", "immunohisto",
                                                                  "biomarker")}
out["registry_completion"] = reg["protocolSection"]["statusModule"]["completionDateStruct"]["date"]
out["registry_last_update"] = reg["protocolSection"]["statusModule"]["lastUpdatePostDateStruct"]["date"]
out["registry_n_locations"] = len(reg["protocolSection"].get("contactsLocationsModule", {}).get("locations", []))
cr = json.load(open(RAW / "crossref_10.1002_advs.202202642.json"))["message"]
out["crossref_update_to"] = cr.get("update-to")
out["crossref_updated_by"] = cr.get("updated-by")
out["crossref_relation"] = cr.get("relation")
pm = open(RAW / "pubmed_36382559.xml").read()
out["pubmed_comments_corrections"] = len(re.findall(r"<CommentsCorrections ", pm))
out["pubmed_title"] = re.search(r"<ArticleTitle>([^<]*)", pm).group(1)
keys = re.findall(r"<Key>([^<]*)", open(RAW / "pmc_oa_listing_PMC9811437.1.xml").read())
out["oa_package_files"] = sorted(k.split("/", 1)[1] for k in keys)
out["oa_package_n_files"] = len(keys)
out["s002_mentions"] = {t: s002.lower().count(t) for t in ("nnmt", "dnmt1", "adenoma", "recurren", "placebo")}
write_json(RES / "documents.json", out)
print(json.dumps({k: v for k, v in out.items() if k != "quotes"}, indent=1))
print(f"{len(found)} quotes found")
