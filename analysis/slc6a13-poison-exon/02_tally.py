"""Step 2. Colocalisations (h4 >= 0.8) between metabolite GWAS signals (gamma-butyrobetaine/deoxycarnitine,
methylimidazoleacetate, 3-aminoisobutyrate) and SLC6A13 molecular QTLs, by feature, QTL project, and sign.
betaRatioSignAverage > 0 means the allele that raises the metabolite also raises the QTL feature.
Writes results/coloc_slc6a13_metabolites.tsv (oriented rows), results/coloc_sign_tally.tsv, results/numbers_02.json."""
import re

import pandas as pd

from common import EXON, GENE, MANE, NMD_TX, QTL_BIN, QTL_BIN_REST, QTL_BIN_RI, RES, write_json

# MANE exons 4 (upstream, 242,614-242,754) and 5 (downstream, 237,926-238,010) around the cassette exon; MAJIQ names the
# exon-4 local splice variation by the exon as quantified there (242,614-242,765)
UP_EXON_START, UP_EXON_END_MAJIQ = 242614, 242765
DOWN_EXON_START, DOWN_EXON_END = 237926, 238010

co = pd.read_csv(RES / "ot_coloc_slc6a13.tsv.gz", sep="\t", low_memory=False)
recs = []
for side, other in (("left", "right"), ("right", "left")):
    d = co[(co[side + "_studyType"] == "gwas") & (co[other + "_studyType"] != "gwas")].copy()
    recs.append(pd.DataFrame({
        "g_trait": d[side + "_traitFromSource"], "g_author": d[side + "_publicationFirstAuthor"],
        "g_study": d[side + "_studyId"], "g_lead": d[side + "_leadVariantId"],
        "q_type": d[other + "_studyType"], "q_pheno": d[other + "_traitFromSource"], "q_gene": d[other + "_geneId"],
        "q_tissue": d[other + "_biosampleFromSourceId"], "q_project": d[other + "_projectId"],
        "h4": d["h4"], "betaRatioSignAverage": d["betaRatioSignAverage"], "method": d["colocalisationMethod"]}))
a = pd.concat(recs, ignore_index=True)
met = re.compile(r"deoxycarnitine|butyrobetaine|methylimidazoleacet|methyl-4-imidazoleacet|aminoisobutyr", re.I)
a = a[a["g_trait"].astype(str).str.contains(met) & ~a["g_trait"].astype(str).str.contains("ratio", case=False)
      & (a["q_gene"] == GENE)].copy()
ex = f"{QTL_BIN[0]}_{QTL_BIN[1]}"   # the exon-level QTL bin that measures the cassette exon


def feature(p):
    p = str(p)
    if p.startswith(MANE):
        return "MANE transcript"
    if p.startswith(NMD_TX):
        return "NMD transcript"
    if re.fullmatch(GENE + r"(\.\d+)?", p):
        return "gene"
    if re.search(r"_12_" + ex + r"$", p):
        return "cassette exon"
    # splicing QTLs (LeafCutter clusters and MAJIQ local splice variations) measure the use of a junction relative to
    # the other junctions of its cluster: the two junctions that include the cassette exon (exon to MANE exon 5, and
    # MANE exon 4 to exon) and the junction that skips it (MANE exon 4 to exon 5)
    if (re.fullmatch(rf"12:{DOWN_EXON_END}:{EXON[0]}:clu_\d+_[+-]", p)
            or p == f"{GENE}:t:{DOWN_EXON_START}-{DOWN_EXON_END}:{DOWN_EXON_END}-{EXON[0]}"
            or p == f"{GENE}:s:{UP_EXON_START}-{UP_EXON_END_MAJIQ}:{EXON[1] + 1}-{UP_EXON_START - 1}"):
        return "inclusion junction"
    if re.fullmatch(rf"12:{DOWN_EXON_END}:{UP_EXON_START}:clu_\d+_[+-]", p):
        return "skipping junction"
    return None


a["feature"] = a["q_pheno"].map(feature)
a = a.sort_values(["feature", "q_project", "q_tissue", "g_study", "g_lead", "q_pheno", "h4"], na_position="last").reset_index(drop=True)
a.to_csv(RES / "coloc_slc6a13_metabolites.tsv", sep="\t", index=False, float_format="%.6g")
h = a[(a["h4"] >= 0.8) & a["feature"].notna()]


def tally(d):
    return dict(n=int(len(d)), same=int((d["betaRatioSignAverage"] > 0).sum()),
                opposite=int((d["betaRatioSignAverage"] < 0).sum()), na=int(d["betaRatioSignAverage"].isna().sum()),
                max_h4=float(d["h4"].max()) if len(d) else None)


rows, num = [], {"tally": {}}
for (f, pj), d in h.groupby(["feature", "q_project"]):
    t = tally(d)
    num["tally"][f"{f}::{pj}"] = t
    rows.append(dict(feature=f, project=pj, **t))
kid = h[h["q_tissue"] == "UBERON_0001225"]   # kidney cortex
for f, d in kid.groupby("feature"):
    t = tally(d)
    num["tally"][f"{f}::kidney cortex"] = t
    rows.append(dict(feature=f, project="GTEx kidney cortex", **t))
pd.DataFrame(rows).to_csv(RES / "coloc_sign_tally.tsv", sep="\t", index=False, float_format="%.6g")
# gamma-butyrobetaine x cassette exon in kidney cortex
gk = kid[(kid["feature"] == "cassette exon") & kid["g_trait"].str.contains("deoxycarnitine|butyrobetaine", case=False)]
num["gbb_exon_kidney_max_h4"] = float(gk["h4"].max())
num["gbb_exon_kidney_signs"] = sorted(set(gk["betaRatioSignAverage"].dropna().map(lambda x: int(x > 0) * 2 - 1)))
num["n_gwas_traits_exon"] = int(h.loc[h["feature"] == "cassette exon", "g_trait"].nunique())
num["n_gwas_studies_exon"] = int(h.loc[h["feature"] == "cassette exon", "g_study"].nunique())
num["exon_all_projects"] = tally(h[h["feature"] == "cassette exon"])
# opposite-sign rows that are urine butyrobetaine (lowered by the T allele, so a reversed sign is expected)
for f in ("cassette exon", "MANE transcript"):
    d = h[h["feature"] == f]
    key = "betaRatioSignAverage"
    odd = d[(d[key] > 0) if f == "MANE transcript" else (d[key] < 0)]
    num[f"{f}::odd_rows"] = int(len(odd))
    num[f"{f}::odd_rows_urine_gbb"] = int(odd["g_trait"].str.contains("Urine deoxycarnitine", case=False).sum())
# the two neighboring bins of the flattened exon model: the rest of the cassette exon, and the intronic part of the
# retained-intron transcript's first exon
for key, b in (("exon_rest_bin", QTL_BIN_REST), ("ri_only_bin", QTL_BIN_RI)):
    d = a[(a["h4"] >= 0.8) & a["q_pheno"].astype(str).str.contains(rf"_12_{b[0]}_{b[1]}$", regex=True)]
    num[key] = tally(d)
    num[key + "_projects"] = sorted(set(d["q_project"]))
    num[key + "_tissues"] = sorted(set(d["q_tissue"]))
# where the GTEx exon colocalizations come from: GTEx brain regions (cerebellum and cerebellar hemisphere share one
# UBERON code) and liver
GTEX_BRAIN = {"UBERON_0001870", "UBERON_0001873", "UBERON_0001874", "UBERON_0001876", "UBERON_0001882",
              "UBERON_0001898", "UBERON_0001954", "UBERON_0002037", "UBERON_0002038", "UBERON_0009834",
              "UBERON_0009835"}
gx = h[(h["feature"] == "cassette exon") & (h["q_project"] == "GTEx_v10")]
gs = gx[gx["betaRatioSignAverage"].notna()]
num["exon_gtex_signed_tissues"] = int(gs["q_tissue"].nunique())
num["exon_gtex_signed_brain"] = int(gs["q_tissue"].isin(GTEX_BRAIN).sum())
num["exon_gtex_signed_brain_regions"] = int(gs.loc[gs["q_tissue"].isin(GTEX_BRAIN), "q_tissue"].nunique())
num["exon_gtex_liver_rows"] = int((gx["q_tissue"] == "UBERON_0001114").sum())
# urine 3-aminoisobutyrate, which (unlike urine butyrobetaine) carries the plasma sign
num["exon_gtex_urine_baiba"] = tally(gx[gx["g_trait"].str.contains("Urine 3-aminoisobutyrate", case=False)])
# the single opposite-sign rows of the decay transcript and the gene in GTEx, by GWAS study
for f in ("NMD transcript", "gene"):
    d = h[(h["feature"] == f) & (h["q_project"] == "GTEx_v10") & (h["betaRatioSignAverage"] < 0)]
    num[f"{f}::gtex_odd_studies"] = sorted(set(d["g_study"]))
ex_odd = gx[(gx["betaRatioSignAverage"] < 0) & ~gx["g_trait"].str.contains("Urine deoxycarnitine", case=False)]
num["exon_gtex_odd_nonurine_studies"] = sorted(set(ex_odd["g_study"]))
num["n_coloc_rows_window"] = int(len(co))
# splicing QTLs of the junctions that include or skip the cassette exon, over all QTL sources
for f in ("inclusion junction", "skipping junction"):
    d = h[h["feature"] == f]
    urine_gbb = d["g_trait"].str.contains("Urine deoxycarnitine", case=False)
    odd = (d["betaRatioSignAverage"] < 0) if f == "inclusion junction" else (d["betaRatioSignAverage"] > 0)
    num[f"{f}::all"] = tally(d)
    num[f"{f}::phenotypes"] = sorted(set(d["q_pheno"]))
    num[f"{f}::tissues"] = sorted(set(d["q_tissue"]))
    num[f"{f}::kidney_or_liver_rows"] = int(d["q_tissue"].isin(["UBERON_0001225", "UBERON_0001114"]).sum())
    num[f"{f}::odd_rows_urine_gbb"] = int((odd & urine_gbb).sum())
    num[f"{f}::odd_other_studies"] = sorted(set(d.loc[odd & ~urine_gbb, "g_study"]))
num["mane_tissues"] = sorted(set(h.loc[h["feature"] == "MANE transcript", "q_tissue"]))
write_json(num, RES / "numbers_02.json")
print(pd.DataFrame(rows).to_string())
print(num["gbb_exon_kidney_max_h4"], num["gbb_exon_kidney_signs"], num["n_gwas_traits_exon"], num["n_gwas_studies_exon"])
