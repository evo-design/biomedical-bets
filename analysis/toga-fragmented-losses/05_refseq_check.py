"""Third method: NCBI RefSeq gene models of three newer assemblies.

For an older TOGA assembly and the RefSeq annotation of a newer assembly of the same species, each human gene symbol
is intact in RefSeq when a protein-coding gene of that symbol has at least one CDS that is neither flagged
"LOW QUALITY PROTEIN" nor partial. The share is taken over all of the older assembly's calls in a class (a symbol
absent from RefSeq counts as not intact). The wild camel's TOGA assembly (contig N50 5.4 Mb) against the Bactrian
camel annotation is a control for true differences between related genomes.
Writes results/refseq_check.tsv.
"""
import gzip

import numpy as np
import pandas as pd

from common import CODE, DL, RES, load_matrix

m, W = load_matrix()
# Human gene symbols: the current MANE Select symbol where MANE lists the gene, otherwise the symbol in TOGA's
# reference transcript names (the human reference columns, the same in every assembly's table; here the polecat's).
# TOGA's names predate some renamings (C1orf112 is now FIRRM), which the recent RefSeq annotations use.
oc = pd.read_csv(DL / "toga" / "Carnivora/Mustela_putorius__European_polecat__HLmusPut1/orthologsClassification.tsv.gz",
                 sep="\t", usecols=["t_gene", "t_transcript"]).drop_duplicates("t_gene")
sym = dict(zip(oc.t_gene, oc.t_transcript.str.split(".", n=1).str[1].str.upper()))
ms = pd.read_csv(DL / "mane" / "MANE.GRCh38.v1.5.summary.txt.gz", sep="\t")
ms = ms[ms.MANE_status == "MANE Select"]
mane = dict(zip(ms.Ensembl_Gene.str.split(".").str[0], ms.symbol.str.upper()))
n_renamed = sum(g in mane and g in sym and mane[g] != sym[g] for g in W.index)
sym.update({g: s for g, s in mane.items() if g in sym})
print("genes with a symbol:", sum(g in sym for g in W.index), "of", len(W), "| MANE symbol differs from TOGA's:", n_renamed)
if sum(g in sym for g in W.index) != len(W):
    raise SystemExit("some TOGA genes have no symbol")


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
            ok = any(cds_ok.get(i, False) for i in grp[grp["class"] == "protein_coding"].GeneID)
            st[s.upper()] = "intact" if ok else "low quality"
        elif cls & {"pseudogene", "transcribed_pseudogene"}:
            st[s.upper()] = "pseudogene"
    return st


comparisons = [("HLcamBac1", "GCF_048773025.1_ASM4877302v1", "Bactrian camel"),
               ("HLcamFer3", "GCF_048773025.1_ASM4877302v1", "wild camel (control)"),
               ("HLcasCan3", "GCF_047511655.1_mCasCan1.hap1v2", "American beaver"),
               ("HLeleMax1", "GCF_024166365.1_mEleMax1_primary_haplotype", "Asian elephant")]
cache, rows = {}, []
for asm, base, label in comparisons:
    if base not in cache:
        cache[base] = refseq_status(DL / "refseq" / f"{base}_feature_table.txt.gz")
    st = cache[base]
    col = W[asm]
    for cls in ["L", "UL", "I"]:
        genes = col.index[col.values == CODE[cls]]
        rs = pd.Series([st.get(sym.get(g)) for g in genes], dtype=object)
        n_int = int((rs == "intact").sum())
        rows.append(dict(old=asm, label=label, refseq=base.split("_")[0] + "_" + base.split("_")[1], toga_class=cls,
                         n_calls=len(genes), n_symbol_found=int(rs.notna().sum()), n_intact=n_int,
                         intact_frac_all=n_int / len(genes) if len(genes) else np.nan))
R = pd.DataFrame(rows)
R.to_csv(RES / "refseq_check.tsv", sep="\t", index=False, float_format="%.6g")
print(R.to_string())
