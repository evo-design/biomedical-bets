"""Read free fatty acid fold changes from the supplement of Coursen et al. 2024 (figshare 25511572 v2).

The supplement lists every metabolite for each cohort with the fold change of SSc-PAH over SSc without pulmonary
hypertension (PH): Supplemental Table S1 (JHSC, serum by venipuncture at routine visits; "proximate" samples within
12 months of PAH diagnosis, "distant" within 1-5 years of it), S4 (Michigan, the ST000763 data; borderline and overt PH
against low-risk SSc), S5 (JHPHP, blood collected during right heart catheterisation for every patient) and S6
(PVDOMICS; the paper does not state how cases and comparators were sampled). We read four free fatty acids and one
positive control, N2,N2-dimethylguanosine, a modified nucleoside reported higher in PAH by Rhodes et al. 2017.

Outputs (results/):
  coursen_values.tsv          cohort, comparison, metabolite as printed, fold change, p, q
  coursen_sampling_text.tsv   the supplement's sentence on how JHSC blood was drawn (checked to be present)
"""
import re
import zipfile

import pandas as pd

from common import RES, SUPP_DOCX, SUPP_XLSX

RES.mkdir(exist_ok=True)
x = pd.ExcelFile(SUPP_XLSX)
SHEETS = {"S1": "Supp Tab 1. JHSC", "S4": "Supp Tab 4. Michigan", "S5": "Supp Tab 5. JHPHP",
          "S6": "Supp Tab 6. PVDOMICS"}
# metabolite key -> name printed in each table (exact strings)
NAMES = {
    "FFA 20:1": {"S1": "eicosenoate (20:1)", "S4": "cs-Gondoic acid", "S5": "eicosenoate (20:1)",
                 "S6": "eicosenoate (20:1n9 or 1n11)"},
    "FFA 18:1": {"S1": "oleate/vaccenate (18:1)", "S4": "Oleic acid", "S5": "oleate/vaccenate (18:1)",
                 "S6": "oleate/vaccenate (18:1)"},
    "FFA 16:0": {"S1": "palmitate (16:0)", "S4": "Palmitic acid", "S5": "palmitate (16:0)",
                 "S6": "palmitate (16:0)"},
    "FFA 18:2": {"S1": "linoleate (18:2n6)", "S4": "Linoleic acid", "S5": "linoleate (18:2n6)",
                 "S6": "linoleate (18:2n6)"},
    "N2,N2-dimethylguanosine": {"S1": "N2,N2-dimethylguanosine", "S5": "N2,N2-dimethylguanosine",
                                "S6": "N2,N2-dimethylguanosine"},
}
# table -> list of (cohort label, comparison label, FC column, p column, q column)
COLS = {
    "S1": [("JHSC", "proximate", "Proximate: FC", "Proximate: p-value", "Proximate: q-value"),
           ("JHSC", "distant", "Distant: FC", "Distant: p-value", "Distant: q-value")],
    "S4": [("Michigan", "overt PH vs low-risk", "Overt PH: FC", "Overt PH: p-value", "Overt PH: q-value"),
           ("Michigan", "borderline vs low-risk", "Borderline PH: FC", "Borderline PH: p-value",
            "Borderline PH: q-value")],
    "S5": [("JHPHP", "PAH vs no PH", "FC", "p-value", "q-value")],
    "S6": [("PVDOMICS", "PAH vs no PH", "FC", "p-value", "q-value")],
}
rows = []
for tab, sheet in SHEETS.items():
    df = pd.read_excel(x, sheet, header=1)
    df["Metabolite"] = df["Metabolite"].astype(str).str.strip()
    for key, per_tab in NAMES.items():
        if tab not in per_tab:
            continue
        hit = df[df["Metabolite"] == per_tab[tab]]
        if len(hit) != 1:
            raise ValueError(f"{per_tab[tab]!r} found {len(hit)} times in {sheet}")
        h = hit.iloc[0]
        for cohort, comp, fc, p, q in COLS[tab]:
            rows.append({"table": tab, "cohort": cohort, "comparison": comp, "metabolite": key,
                         "name_in_table": per_tab[tab], "fc": float(h[fc]), "p": float(h[p]), "q": float(h[q])})
out = pd.DataFrame(rows).sort_values(["metabolite", "table", "comparison"]).reset_index(drop=True)
out.to_csv(RES / "coursen_values.tsv", sep="\t", index=False, float_format="%.10g")

# The supplement's description of the JHSC blood draw (docx text; tags stripped)
with zipfile.ZipFile(SUPP_DOCX) as z:
    xml = z.read("word/document.xml").decode("utf-8")
text = re.sub(r"<[^>]+>", "", re.sub(r"</w:p>", "\n", xml))
quotes = []
for pattern in (r"[^\n.]*simple venipuncture[^\n.]*\.",):
    m = re.search(pattern, text)
    if not m:
        raise ValueError(f"pattern {pattern!r} not found in the supplement text")
    quotes.append({"cohort": "JHSC", "source": "Supporting Information (docx), sample accessioning",
                   "text": " ".join(m.group(0).split())})
pd.DataFrame(quotes).to_csv(RES / "coursen_sampling_text.tsv", sep="\t", index=False)
print(out.to_string())
