"""Annotation check: TOGA polecat calls against the NCBI RefSeq annotation of the domestic ferret long-read assembly.

Status of each human gene symbol in the ferret annotation (GCF_011764305.1): intact (a protein-coding gene with at
least one CDS not flagged LOW QUALITY PROTEIN and not partial), low quality (protein-coding but only low-quality or
partial CDS), pseudogene (only pseudogene rows), or absent (symbol not found). Shares use all calls as denominators
(absent symbols count as not intact) and, for comparison, only the genes whose symbol was found.
Controls: the polecat's intact (I) genes, and TOGA's own calls on the same ferret assembly (HLmusFur2).
Writes results/refseq_check.tsv.
"""
import pandas as pd

from common import CLASSES, CODE, DL, RES, TOGA, load_matrix

m, W = load_matrix()
oc = pd.read_csv(TOGA / "Carnivora/Mustela_putorius__European_polecat__HLmusPut1/orthologsClassification.tsv.gz",
                 sep="\t", usecols=["t_gene", "t_transcript"])
oc["symbol"] = oc.t_transcript.str.split(".", n=1).str[1]
sym = dict(oc.drop_duplicates("t_gene")[["t_gene", "symbol"]].itertuples(index=False))


def refseq_status(path):
    ft = pd.read_csv(path, sep="\t", dtype=str)
    ft.columns = [c.lstrip("# ") for c in ft.columns]
    genes = ft[ft.feature == "gene"]
    cds = ft[ft.feature == "CDS"].copy()
    cds["lowq"] = cds.name.fillna("").str.contains("LOW QUALITY PROTEIN") | cds.attributes.fillna("").str.contains("partial")
    cds_ok = cds.groupby("GeneID").lowq.apply(lambda s: (~s).any())
    st = {}
    for s, grp in genes.groupby("symbol"):
        cls = set(grp["class"])
        if "protein_coding" in cls:
            ids = grp[grp["class"] == "protein_coding"].GeneID
            st[s.upper()] = "intact" if any(cds_ok.get(i, False) for i in ids) else "lowq"
        elif cls & {"pseudogene", "transcribed_pseudogene"}:
            st[s.upper()] = "pseudo"
    if not st:
        raise SystemExit(f"no gene statuses parsed from {path}")
    return st


st = refseq_status(DL / "refseq" / "GCF_011764305.1_ASM1176430v1.1_feature_table.txt.gz")
print("ferret RefSeq symbol statuses:", pd.Series(st).value_counts().to_dict())
rows = []
for asm, label in [("HLmusPut1", "polecat TOGA calls"), ("HLmusFur2", "ferret TOGA calls on the same assembly")]:
    col = W[asm]
    for cls in ["L", "UL", "I"]:
        genes = col.index[col == CODE[cls]]
        rs = pd.Series([st.get(str(sym.get(g, "")).upper()) for g in genes], dtype=object)
        n_found = int(rs.notna().sum())
        rows.append(dict(assembly=asm, label=label, toga_class=cls, n_calls=len(genes),
                         n_with_symbol=int(sum(g in sym for g in genes)), n_found=n_found,
                         intact=int((rs == "intact").sum()), lowq=int((rs == "lowq").sum()), pseudo=int((rs == "pseudo").sum()),
                         intact_frac_all=(rs == "intact").sum() / len(genes),
                         intact_frac_found=(rs == "intact").sum() / n_found if n_found else float("nan")))
R = pd.DataFrame(rows)
R.to_csv(RES / "refseq_check.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 250)
print(R.to_string())
