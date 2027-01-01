"""TOGA gene-loss calls (human hg38 reference) for the focal genes across Muroidea assemblies.

TOGA (Kirilenko et al. 2023) projects each human gene onto a query genome. Its public loss tables call each gene intact
(I), partially intact (PI), uncertain loss (UL), lost (L), missing (M), partially missing (PM), or paralogous projection
(PG).

Inputs : DATA/wild-mammal-knockouts/folr2_spiny/dl/toga/overview.table.tsv, muroidea_dirs.txt, Rodentia/<dir>/*.tsv.gz
Outputs: results/toga_focal.tsv       one row per Muroidea assembly and focal gene
         results/toga_background.tsv  genes called L or UL in every spiny-mouse assembly but I or PI in mouse and rat
         results/toga_summary.tsv     counts used on the page
"""
import gzip

import pandas as pd

from common import DL, RES

T = DL / "toga"
FOCAL = ["FOLR2", "FOLR1", "ITGAX", "ITGAM", "ITGAD", "ITGAL", "SELP", "SELE", "SELL"]
MOUSE, RAT = "mm39", "rn7"
LOST = {"L", "UL"}
INTACT = {"I", "PI"}


def gene_status(d):
    st = {}
    with gzip.open(T / "Rodentia" / d / "loss_summ_data.tsv.gz", "rt") as f:
        for line in f:
            lvl, ident, s = line.rstrip("\n").split("\t")
            if lvl == "GENE":
                st[ident] = s
    if not st:
        raise RuntimeError(f"no GENE rows for {d}")
    return st


def symbols(d):
    oc = pd.read_csv(T / "Rodentia" / d / "orthologsClassification.tsv.gz", sep="\t", usecols=["t_gene", "t_transcript"])
    oc["sym"] = oc["t_transcript"].str.split(".", n=1).str[1]
    return dict(zip(oc["sym"], oc["t_gene"]))


def main():
    ov = pd.read_csv(T / "overview.table.tsv", sep="\t").drop_duplicates("Assembly name").set_index("Assembly name")
    dirs = [x.strip() for x in open(T / "muroidea_dirs.txt") if x.strip()]
    rows, status_all = [], {}
    sym2ensg = {}
    for d in dirs:
        asm = d.split("__")[-1]
        lin = ov.loc[asm, "Taxonomic Lineage"].split("; ")
        sub = next((t for t in lin if t.endswith("inae")), "")
        fam = next((t for t in lin if t.endswith("idae")), "")
        st = gene_status(d)
        status_all[asm] = st
        for k, v in symbols(d).items():
            sym2ensg.setdefault(k, v)
        for g in FOCAL:
            e = sym2ensg.get(g)
            rows.append(dict(assembly=asm, species=ov.loc[asm, "Species"], family=fam, subfamily=sub,
                             contig_n50=int(ov.loc[asm, "contig N50 (bp)"]), gene=g, ensg=e,
                             status=st.get(e, "NA") if e else "NA"))
    foc = pd.DataFrame(rows).sort_values(["family", "subfamily", "species", "assembly", "gene"])
    foc.to_csv(RES / "toga_focal.tsv", sep="\t", index=False)

    # one assembly per species (highest contig N50), Acomys excluded, for the background rate of FOLR2 loss
    best = (foc[foc["gene"] == "FOLR2"].sort_values(["species", "contig_n50"], ascending=[True, False])
            .drop_duplicates("species"))
    aco = foc[(foc["gene"] == "FOLR2") & foc["species"].str.startswith("Acomys")]
    other = best[~best["species"].str.startswith("Acomys")]
    murinae = other[other["subfamily"] == "Murinae"]
    summ = []
    add = lambda k, v: summ.append(dict(key=k, value=v))  # noqa: E731
    add("acomys_assemblies", len(aco))
    add("acomys_species", aco["species"].nunique())
    add("acomys_folr2_L", int((aco["status"] == "L").sum()))
    for g in ["FOLR1", "ITGAX", "SELP"]:
        s = foc[(foc["gene"] == g) & foc["species"].str.startswith("Acomys")]["status"]
        add(f"acomys_{g.lower()}_calls", ",".join(s))
    ger = foc[(foc["subfamily"] == "Gerbillinae")]
    add("gerbil_assemblies", ger["assembly"].nunique())
    for g in ["FOLR2", "ITGAX", "SELP"]:
        s = ger[ger["gene"] == g]["status"]
        add(f"gerbil_{g.lower()}_intact", int(s.isin(INTACT).sum()))
        add(f"gerbil_{g.lower()}_calls", ",".join(s))
    add("murinae_species", len(murinae))
    add("murinae_folr2_L_or_UL", int(murinae["status"].isin(LOST).sum()))
    add("murinae_folr2_L", int((murinae["status"] == "L").sum()))
    add("murinae_folr2_lost_species", ";".join(murinae[murinae["status"].isin(LOST)]["species"] + " " +
                                                 murinae[murinae["status"].isin(LOST)]["status"]))
    add("muroidea_other_species", len(other))
    add("muroidea_other_folr2_L_or_UL", int(other["status"].isin(LOST).sum()))
    add("muroidea_other_folr2_L", int((other["status"] == "L").sum()))

    # genome-wide: genes lost (L or UL) in every spiny-mouse assembly while intact in mouse and rat
    aco_asm = sorted(aco["assembly"])
    genes = set.intersection(*[set(status_all[a]) for a in aco_asm + [MOUSE, RAT]])
    bg = sorted(g for g in genes if all(status_all[a][g] in LOST for a in aco_asm)
                and status_all[MOUSE][g] in INTACT and status_all[RAT][g] in INTACT)
    ensg2sym = {v: k for k, v in sym2ensg.items()}
    pd.DataFrame({"ensg": bg, "symbol": [ensg2sym.get(g, "") for g in bg]}).to_csv(
        RES / "toga_background.tsv", sep="\t", index=False)
    add("genes_scored_all", len(genes))
    add("genes_lost_all_acomys_intact_mouse_rat", len(bg))
    add("folr2_in_background", int(sym2ensg["FOLR2"] in bg))
    add("itgax_in_background", int(sym2ensg["ITGAX"] in bg))
    pd.DataFrame(summ).to_csv(RES / "toga_summary.tsv", sep="\t", index=False)
    print(pd.DataFrame(summ).to_string(index=False))


if __name__ == "__main__":
    main()
