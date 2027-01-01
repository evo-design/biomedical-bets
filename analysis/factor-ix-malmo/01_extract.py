"""Step 1 (SLURM): extract the rows this analysis needs from the two large inputs into small TSV files under
DATA/factor-ix-malmo/tables/.

Eldjarn et al. 2023 Supplementary Tables (144 MB workbook): every factor IX row of ST6 (same-person Olink-SomaScan
Spearman correlations, Iceland), ST19 (Iceland SomaScan pQTLs, SMP-normalized), ST25 (UK Biobank Olink pQTLs
replicated in Icelandic Olink data), ST30 (UK Biobank Olink pQTLs looked up in Icelandic SomaScan data) and ST31
(Icelandic SomaScan pQTLs looked up in UK Biobank Olink data). The header row is the first row with at least three
non-empty cells; column names are matched after collapsing spaces, line breaks and underscores.

Open Targets Platform 26.12 (parquet): (a) all variants of the credible sets of the UK Biobank Pharma Proteomics
Project (UKB-PPP) Olink factor IX study; (b) every credible set, of any study, that contains rs6048 or rs12008759,
with its study record; (c) the lead variant of every UKB-PPP credible set with its reported (marginal) beta, used to
check the allele coding of a published table. Run with python -I as a SLURM step (under 10 GB of memory).
"""
import csv
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import openpyxl  # noqa: E402
import pandas as pd  # noqa: E402
import pyarrow as pa  # noqa: E402
import pyarrow.compute as pc  # noqa: E402
import pyarrow.dataset as ds  # noqa: E402
from common import DL, RS2, RS6048, TAB, UKBPPP_F9, write_tsv  # noqa: E402

ELD = DL / "eldjarn2023" / "41586_2023_6563_MOESM3_ESM.xlsx"
OT = DL / "opentargets_26.12"


def to_df(tbl):
    """Arrow table to pandas, decoding dictionary-encoded columns (unsigned indices are not supported by pandas)."""
    cols = {n: (pc.cast(c, pa.large_string()) if pa.types.is_dictionary(c.type) else c)
            for n, c in zip(tbl.column_names, tbl.columns)}
    return pa.table(cols).to_pandas()


def clean(v):
    if v is None:
        return ""
    if isinstance(v, bool):          # alleles "T" were stored by the spreadsheet as the boolean TRUE
        return "T" if v else "F"
    if isinstance(v, float) and v.is_integer() and abs(v) < 1e15:
        return repr(v)
    return str(v).replace("\t", " ").replace("\r\n", " ").replace("\n", " ").strip()


def norm(h):
    return re.sub(r"[\s_]+", "_", h).strip("_")


def dump(wb, sheet, dest, keep):
    ws = wb[sheet]
    hdr, n, k = None, 0, 0
    with open(dest, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        for r in ws.iter_rows(values_only=True):
            vals = [clean(v) for v in r]
            if hdr is None:
                if sum(1 for v in vals if v) >= 3:
                    hdr = vals
                    while hdr and not hdr[-1]:
                        hdr.pop()
                    w.writerow([norm(h) for h in hdr])
                continue
            if not any(vals):
                continue
            n += 1
            row = dict(zip([norm(h) for h in hdr], vals))
            if keep(row):
                w.writerow(vals[:len(hdr)])
                k += 1
    if k == 0:
        raise RuntimeError(f"{sheet}: no rows kept out of {n}; header {[norm(h) for h in hdr]}")
    print(f"{sheet}: {n} rows read, {k} kept -> {dest.name}", flush=True)


TAB.mkdir(parents=True, exist_ok=True)

# ------------------------------------------------------------------ Eldjarn et al. 2023 workbook
wb = openpyxl.load_workbook(ELD, read_only=True, data_only=True)
print("sheets:", ", ".join(wb.sheetnames), flush=True)
dump(wb, "ST6_assay_correlations", TAB / "eld_ST6_f9.tsv", lambda r: r.get("gene_name") == "F9")
dump(wb, "ST19_somascan_pQTLs_smpnorm", TAB / "eld_ST19_f9.tsv", lambda r: r.get("gene_prot") == "F9")
dump(wb, "ST25_replication_olink_ukb_ice", TAB / "eld_ST25_f9.tsv",
     lambda r: r.get("Affected_Protein_Gene_name") == "F9")
dump(wb, "ST30_replication_olink_to_soma", TAB / "eld_ST30_f9.tsv", lambda r: r.get("gene_prot") == "F9")
dump(wb, "ST31_replication_soma_to_olink", TAB / "eld_ST31_f9.tsv", lambda r: r.get("gene_prot") == "F9")
wb.close()

# ------------------------------------------------------------------ Open Targets 26.12
cs = to_df(ds.dataset(OT / "credible_set").to_table(
    columns=["id", "studyId", "studyType", "leadVariantId", "fineMappingMethod", "chromosome", "locusStart",
             "locusEnd"]))
print(f"credible sets: {len(cs)}", flush=True)
csv_cols = ["credibleSetId", "variantId", "pValueMantissa", "pValueExponent", "effectAlleleFrequency", "sampleSize",
            "reportedBeta", "reportedStandardError", "posteriorProbability", "logBayesFactor", "conditionalBeta",
            "conditionalStandardError"]
cv = ds.dataset(OT / "credible_set_variant")

# (a) UKB-PPP factor IX credible sets
f9_ids = cs.loc[cs["studyId"] == UKBPPP_F9, "id"].tolist()
if not f9_ids:
    raise RuntimeError(f"no credible sets for {UKBPPP_F9}")
a = to_df(cv.to_table(columns=csv_cols, filter=pc.field("credibleSetId").isin(f9_ids)))
a = a.merge(cs[["id", "leadVariantId", "fineMappingMethod"]].rename(columns={"id": "credibleSetId"}), on="credibleSetId")
write_tsv(a.sort_values(["leadVariantId", "posteriorProbability"], ascending=[True, False]), TAB / "ot_ukbppp_f9_cs.tsv")

# (b) every credible set containing rs6048 or rs12008759, with study records
b = to_df(cv.to_table(columns=csv_cols, filter=pc.field("variantId").isin([RS6048["vid"], RS2["vid"]])))
b = b.merge(cs.rename(columns={"id": "credibleSetId"}), on="credibleSetId", how="left")
st = to_df(ds.dataset(OT / "study").to_table(
    columns=["studyId", "projectId", "studyType", "traitFromSource", "pubmedId", "publicationFirstAuthor",
             "publicationDate", "publicationJournal", "nCases", "nControls", "nSamples", "geneId"],
    filter=pc.field("studyId").isin(b["studyId"].dropna().unique().tolist())))
b = b.merge(st.drop(columns=["studyType"]), on="studyId", how="left")
write_tsv(b.sort_values(["variantId", "studyId", "credibleSetId"]), TAB / "ot_cs_at_f9_variants.tsv")

# (c) lead variant of every UKB-PPP credible set, with the reported (marginal) beta
u = cs[cs["studyId"].str.startswith("UKB_PPP_EUR_")][["id", "studyId", "leadVariantId"]]
print(f"UKB-PPP credible sets: {len(u)}", flush=True)
lv = to_df(cv.to_table(columns=["credibleSetId", "variantId", "reportedBeta", "reportedStandardError",
                                "pValueMantissa", "pValueExponent", "effectAlleleFrequency"],
                       filter=pc.field("credibleSetId").isin(u["id"].tolist())))
lv = lv.merge(u.rename(columns={"id": "credibleSetId"}), on="credibleSetId")
lv = lv[lv["variantId"] == lv["leadVariantId"]].drop(columns="leadVariantId")
if len(lv) < 1000:
    raise RuntimeError(f"only {len(lv)} UKB-PPP lead variants found")
write_tsv(lv.sort_values(["studyId", "variantId"]), TAB / "ot_ukbppp_leads.tsv")
