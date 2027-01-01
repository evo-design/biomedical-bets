"""Step 7: classify the Open Targets credible sets that contain the ADH1A alleles.

Each set from results/ot_sets_with_alleles.tsv is put in one class: gluconate, vitamin D, ADH1A protein, ADH1A
splicing in liver (GTEx v10 splicing QTL), or other. One study (Schlosser 2020, urine) has a generic trait name in
Open Targets; its metabolite is taken from the GWAS Catalog curated association for rs28364331 in that study.
Outputs: results/ot_classified.tsv, results/ot_summary.json.
"""
import io
import json
import sys
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
from common import DL, RES, write_tsv  # noqa: E402

GENERIC = "GCST009733"


def catalog_label(acc, rsid):
    z = zipfile.ZipFile(DL / "gwascat_20261208" / "gwas-catalog-associations_ontology-annotated-full.zip")
    with z.open(z.namelist()[0]) as f:
        a = pd.read_csv(io.TextIOWrapper(f, encoding="utf-8"), sep="\t", dtype=str,
                        usecols=["STUDY ACCESSION", "SNPS", "P-VALUE (TEXT)"])
    r = a[(a["STUDY ACCESSION"] == acc) & (a["SNPS"] == rsid)]
    if r.empty:
        raise SystemExit(f"no curated association for {rsid} in {acc}")
    return r["P-VALUE (TEXT)"].iloc[0].strip("() ")


def klass(row, generic_label):
    t = str(row["traitFromSource"]).lower()
    if row["studyType"] == "sqtl":
        return "ADH1A splicing (liver)"
    if row["studyId"] == GENERIC:
        t = generic_label.lower()
    if "glucon" in t:
        return "gluconate"
    if "vitamin d" in t:
        return "vitamin D"
    if "alcohol dehydrogenase 1a" in t:
        return "ADH1A protein"
    return "other"


def main():
    ot = pd.read_csv(RES / "ot_sets_with_alleles.tsv", sep="\t")
    lab = catalog_label(GENERIC, "rs28364331")
    ot["class"] = [klass(r, lab) for _, r in ot.iterrows()]
    ot["p"] = ot["p_mantissa"] * 10.0 ** ot["p_exponent"]
    write_tsv(ot, RES / "ot_classified.tsv")
    a = ot[ot["variantId"] == "4_99280138_A_G"]
    b = ot[ot["variantId"] == "4_99280228_C_A"]
    prot = a[a["class"] == "ADH1A protein"].iloc[0]
    sq = a[a["class"] == "ADH1A splicing (liver)"].sort_values("p").iloc[0]
    glu = a[a["class"] == "gluconate"]
    st = pd.read_csv(DL / "gwascat_20261208" / "gwas-catalog-download-studies-v1.0.3.1.tsv", sep="\t", dtype=str,
                     usecols=["STUDY ACCESSION", "PUBMED ID"]).drop_duplicates("STUDY ACCESSION")
    pmids = st.set_index("STUDY ACCESSION")["PUBMED ID"]
    missing = [s_ for s_ in glu["studyId"] if s_ not in pmids.index]
    if missing:
        raise SystemExit(f"gluconate studies missing from the GWAS Catalog study table: {missing}")
    summ = dict(
        generic_label=lab,
        splice_sets=int(len(a)), splice_by_class={k: int(v) for k, v in a.groupby("class").size().items()},
        splice_gluconate_studies=int(glu["studyId"].nunique()),
        splice_gluconate_publications=int(pmids.loc[list(glu["studyId"])].nunique()),
        splice_gluconate_min_p_exponent=int(glu["p_exponent"].min()),
        splice_gluconate_min_p_author=str(glu.sort_values("p").iloc[0]["publicationFirstAuthor"]),
        splice_gluconate_beta_range=[float(glu["beta"].min()), float(glu["beta"].max())],
        splice_vitd_beta_range=[float(a[a["class"] == "vitamin D"]["beta"].min()),
                                float(a[a["class"] == "vitamin D"]["beta"].max())],
        protein=dict(beta=float(prot["beta"]), p_mantissa=float(prot["p_mantissa"]), p_exponent=int(prot["p_exponent"]),
                     pip=float(prot["pip"]), n=int(prot["nSamples"]), author=str(prot["publicationFirstAuthor"])),
        sqtl=dict(beta=float(sq["beta"]), p_mantissa=float(sq["p_mantissa"]), p_exponent=int(sq["p_exponent"]),
                  trait=str(sq["traitFromSource"]), n=int(sq["nSamples"])),
        gly294_sets=int(len(b)), gly294_classes=sorted(b["class"].unique().tolist()),
        gly294=dict(beta=float(b.iloc[0]["beta"]), pip=float(b.iloc[0]["pip"]), p_exponent=int(b.iloc[0]["p_exponent"]),
                    author=str(b.iloc[0]["publicationFirstAuthor"])),
    )
    with open(RES / "ot_summary.json", "w") as fo:
        json.dump(summ, fo, indent=1, sort_keys=True)
    print(json.dumps(summ, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
