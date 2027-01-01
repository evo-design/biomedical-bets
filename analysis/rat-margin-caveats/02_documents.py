#!/usr/bin/env python3
"""Read the labels and regulatory reviews: species-potency statements, label AUC multiples, and EMA's corrected margins.

Inputs: US structured product labels (DailyMed XML), EU product information and assessment reports (EMA PDFs), and FDA
pharmacology reviews (PDFs), all under DATA/rat-margin-caveats/dl/. PDF text is extracted with pdftotext -layout.
Outputs (results/):
  documents.tsv        each document: drug, region, kind, label version and effective date (US labels), sha256
  caveat_hits.tsv      every match of a potency or consequence statement, with 200 characters of context
  caveat_matrix.tsv    per document: number of potency statements, consequence statements, and a broad check
                       (the word "potency" or "potent" within 25 words of "rat", "rodent", or "species")
  label_multiples.tsv  the rat AUC multiples of the two US labels, each checked against its section text
  ema_table3.tsv       EMA's uncorrected and potency-corrected vibegron margins, checked against the report text
  section_checks.tsv   mentions of fetal cortisol or adrenal effects (osilodrostat) and of pregnancy advice
                       (vibegron) in the US labels' pregnancy and lactation sections
  quotes.tsv           exact passages quoted on the page, each checked against its document
"""
import hashlib
import re
import shutil
import subprocess
import xml.etree.ElementTree as ET

import pandas as pd

from common import (CONSEQUENCE_PATTERNS, DL, DOCS, EMA_TABLE3, EPAR_OSILO_HUMAN_ALT_NM, EPAR_OSILO_HUMAN_NM,
                    EPAR_OSILO_RAT_NM, POTENCY_PATTERNS, RES, TXT, US_MULTIPLES)

HL7 = "{urn:hl7-org:v3}"
TXT.mkdir(parents=True, exist_ok=True)
PDFTOTEXT = shutil.which("pdftotext")
if PDFTOTEXT is None:
    raise RuntimeError("pdftotext (poppler) is required on PATH")


def norm(s):
    s = s.replace("\u00a0", " ").replace("\u2010", "-").replace("\u2011", "-")
    return re.sub(r"\s+", " ", s).strip()


def spl(path):
    """Whole text, label sections keyed by number ('8.1'), version, and effective date of a DailyMed SPL."""
    root = ET.parse(path).getroot()
    version = root.find(f"{HL7}versionNumber").get("value")
    eff = root.find(f"{HL7}effectiveTime").get("value")
    body = root.find(f".//{HL7}structuredBody")
    sections = {}
    for sec in body.iter(f"{HL7}section"):
        t = sec.find(f"{HL7}title")
        title = norm("".join(t.itertext())) if t is not None else ""
        m = re.match(r"^(\d+\.\d+)\s", title)
        if m and m.group(1) not in sections:
            sections[m.group(1)] = norm(" ".join(sec.itertext()))
    return norm(" ".join(body.itertext())), sections, version, eff


def pdf(path, key):
    out = TXT / f"{key}.txt"
    subprocess.run([PDFTOTEXT, "-layout", str(path), str(out)], check=True)
    return norm(out.read_text(encoding="utf-8", errors="replace"))


texts, sections, meta = {}, {}, []
for key, (rel, drug, region, kind) in DOCS.items():
    path = DL / rel
    sha = hashlib.sha256(path.read_bytes()).hexdigest()
    if rel.endswith(".xml"):
        texts[key], sections[key], version, eff = spl(path)
    else:
        texts[key], version, eff = pdf(path, key), "", ""
    if len(texts[key]) < 5000:
        raise ValueError(f"{key}: only {len(texts[key])} characters extracted")
    meta.append(dict(document=key, drug=drug, region=region, kind=kind, file=rel, spl_version=version,
                     effective_date=eff, n_chars=len(texts[key]), sha256=sha))
pd.DataFrame(meta).to_csv(RES / "documents.tsv", sep="\t", index=False)

# --- statements of species potency and of their consequence ---
hits, matrix = [], []
BROAD = re.compile(r"(potency|potent)\W+(?:\w+\W+){0,25}?(rats?|rodents?|species)\b|"
                   r"\b(rats?|rodents?|species)\W+(?:\w+\W+){0,25}?(potency|potent)\b", re.I)
for key, txt in texts.items():
    row = dict(document=key, drug=DOCS[key][1], region=DOCS[key][2], kind=DOCS[key][3])
    for kind, pats in (("potency", POTENCY_PATTERNS), ("consequence", CONSEQUENCE_PATTERNS)):
        n = 0
        for pat in pats:
            for m in re.finditer(pat, txt, re.I):
                n += 1
                hits.append(dict(document=key, kind=kind, pattern=pat, match=m.group(0),
                                 context=txt[max(0, m.start() - 200):m.end() + 200]))
        row[f"n_{kind}"] = n
    row["n_broad"] = sum(1 for _ in BROAD.finditer(txt))
    matrix.append(row)
pd.DataFrame(hits).to_csv(RES / "caveat_hits.tsv", sep="\t", index=False)
mat = pd.DataFrame(matrix)
mat.to_csv(RES / "caveat_matrix.tsv", sep="\t", index=False)
print(mat.to_string(index=False))

# --- rat AUC multiples of the US labels ---
lab = {"vibegron": "us_vibegron_label", "osilodrostat": "us_osilodrostat_label"}
rows = []
for drug, studies in US_MULTIPLES.items():
    for study, sec, mult, anchor, effect in studies:
        s = sections[lab[drug]][sec]
        i = s.find(anchor)
        if i < 0:
            raise ValueError(f"{drug} {sec}: anchor not found: {anchor}")
        window = s[i:i + len(anchor) + 400]
        m = re.search(rf"(?<![\d.]){mult}(?![\d.])[^.]{{0,40}}?(fold|times)", window)
        if not m:
            raise ValueError(f"{drug} {sec}: {mult} not found after anchor {anchor!r}: {window}")
        rows.append(dict(drug=drug, study=study, section=sec, auc_multiple=mult, effect=effect,
                         context=window[:m.end() + 20]))
pd.DataFrame(rows).to_csv(RES / "label_multiples.tsv", sep="\t", index=False)

# --- EMA Table 3 (vibegron assessment report) ---
raw = (TXT / "eu_vibegron_epar.txt").read_text(encoding="utf-8")
lines = [ln for ln in raw.splitlines()]
start = next(i for i, ln in enumerate(lines) if "corrected safety margins considering" in ln)
block = lines[start:start + 30]
rows = []
for label, study, ratio, corrected in EMA_TABLE3:
    ln = next((x for x in block if label in x), None)
    if ln is None:
        raise ValueError(f"EMA Table 3 row not found: {label}")
    nums = re.findall(r"(?<![\w.])\d+(?:\.\d+)?(?![\w.])", ln.split(label, 1)[1])
    if len(nums) < 2 or float(nums[-2]) != ratio or float(nums[-1]) != corrected:
        raise ValueError(f"EMA Table 3 row {label!r} reads {nums}, expected ratio {ratio} and margin {corrected}")
    rows.append(dict(study=study, ema_row=label, ema_ratio=ratio, ema_corrected=corrected, line=norm(ln)))
pd.DataFrame(rows).to_csv(RES / "ema_table3.tsv", sep="\t", index=False)

# --- what the US pregnancy sections say about fetal cortisol (osilodrostat) and pregnancy use (vibegron) ---
rows = []
for key, sec, pat in [("us_osilodrostat_label", "8.1", r"cortisol|adrenal|corticosteron"),
                      ("us_osilodrostat_label", "8.2", r"cortisol|adrenal|corticosteron"),
                      ("us_vibegron_label", "8.1", r"not recommended|avoid|should be stopped|stop treatment")]:
    found = [m.group(0) for m in re.finditer(pat, sections[key].get(sec, ""), re.I)]
    rows.append(dict(document=key, section=sec, pattern=pat, n_matches=len(found), section_chars=len(sections[key].get(sec, ""))))
pd.DataFrame(rows).to_csv(RES / "section_checks.tsv", sep="\t", index=False)

# --- passages quoted on the page ---
QUOTES = [
    ("eu_vibegron_smpc", "Vibegron showed 9 and 78-times lower in vitro β3-AR potency for rabbits and rats, respectively, "
     "when compared to humans. Therefore, safety margins for potential β3-AR-mediated effects on development or "
     "reproduction are accordingly lower than for non-β3-AR-related effects."),
    ("eu_vibegron_smpc", "Vibegron is not recommended during pregnancy."),
    ("eu_vibegron_epar", "This resulted in no or low safety margins in rat studies"),
    ("eu_vibegron_rmp", "the safety margin for embryo-foetal toxicity based on the rat teratology study may be 78-times "
     "lower due to the lower potency of vibegron to the β3-AR for rats when compared to humans"),
    ("us_vibegron_review", "activity at the rat receptor was 100-fold less potent than in humans"),
    ("us_vibegron_review", "significantly high margins of exposure >450-fold the clinical dose"),
    ("eu_osilodrostat_epar", f"IC50 for recombinant rat CYP11B1 is {EPAR_OSILO_RAT_NM:g} nM showing that osilodrostat is "
     "considerably more potent at the human CYP11B1 compared with the rat"),
    ("eu_osilodrostat_epar", f"The IC50 value for osilodrostat of {EPAR_OSILO_HUMAN_NM:g} nM (RD-2007-51927) and "
     f"{EPAR_OSILO_HUMAN_ALT_NM:g} nM (RD-2014-00299)"),
    ("us_vibegron_label", "Developmental toxicity was observed in offspring at approximately 458-fold clinical exposure, "
     "in the presence of maternal toxicity."),
    ("us_vibegron_label", "General toxicity, decreased fecundity, and decreased fertility were observed in female rats at "
     "1000 mg/kg/day, associated with estimated systemic exposure 1867-fold higher"),
    ("us_vibegron_label", "Treatment with the high dose of 1000 mg/kg/day was discontinued due to maternal toxicity."),
    ("eu_osilodrostat_epar", "Any toxicity associated with low cortisol/corticosterone levels could therefore not be "
     "assessed in the toxicity studies"),
    ("us_osilodrostat_review", "LCI699 was more potent at inhibiting human CYP11B1 than that of other species"),
    ("us_osilodrostat_review", "Given the role of cortisol in human fetal development, fetal exposure to LCI699 may "
     "present a risk which will be addressed in labeling"),
    ("us_elagolix_label", "because elagolix binds poorly to the rat gonadotropin-releasing hormone (GnRH) receptor "
     "(~1000 fold less than to the human GnRH receptor), the rat study is unlikely to identify pharmacologically "
     "mediated effects of elagolix on embryofetal development"),
    ("us_osilodrostat_label", "These findings are likely rodent specific and considered not relevant to humans."),
    ("us_osilodrostat_review", "The ED50 for inhibiting the ACTH-stimulated corticosterone response was 73 mg/kg "
     "(EC50 = 36 µmol/L)."),
    ("us_osilodrostat_review", "The ED50 for inhibiting the Ang II-stimulated and ACTH-stimulated aldosterone responses "
     "were 0.6 mg/kg"),
    ("eu_osilodrostat_epar", "Cmax at therapeutic doses 233 ng/mL = 1 µM"),
    ("us_vibegron_review", "brown fat in white adipose tissue (rats and monkeys; a pharmacologic effect common to "
     "β-3-AR agonists in animals)"),
    ("us_vibegron_review", "rabbit is concluded to be an appropriate test species"),
    ("us_vibegron_review", "MK-4618 is approximately 8-fold more potent toward human β3-AR than rabbit β3-AR"),
    ("us_vibegron_review", "The monkey was shown to be pharmacologically similar in β3-AR activity compared to humans"),
    ("eu_vibegron_epar", "unbound fractions of 58% (CD- 1 mouse), 20% (SD rat)"),
    ("eu_vibegron_epar", "49% (human)"),
    ("us_osilodrostat_review", "As osilodrostat is also an inhibitor of aromatase (an important enzyme involved in the "
     "conversion of testosterone to estradiol), this pharmacologic activity may be the basis for the induction of some "
     "of the observed effects."),
    ("us_osilodrostat_label", "Genetic profiling studies support activation of hepatic constitutive androstane receptors"),
    ("us_osilodrostat_label", "at doses of 0.5, 5, 50 mg/kg"),
    ("eu_vibegron_epar", "The applicant argues that the low safety margins in rat studies has little relevance for "
     "humans"),
]
rows = []
for key, q in QUOTES:
    found = norm(q) in texts[key]
    if not found:
        raise ValueError(f"quote not found in {key}: {q}")
    rows.append(dict(document=key, quote=q))
pd.DataFrame(rows).to_csv(RES / "quotes.tsv", sep="\t", index=False)
print(f"{len(hits)} statement hits; {len(rows)} quotes verified")
