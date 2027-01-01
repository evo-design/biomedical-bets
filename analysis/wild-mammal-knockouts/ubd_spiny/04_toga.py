"""TOGA calls for UBD (human gene ENSG00000213886, transcript ENST00000377050) in every mammal assembly.

TOGA (Kirilenko et al. 2023) projects each human gene onto a query genome and calls it intact (I), partially intact
(PI), uncertain loss (UL), lost (L), missing (M), partially missing (PM), or paralogous projection (PG). Its
inactivating-mutation tables list frameshifts, stop codons, splice-site mutations, and deleted exons for each
projection; mutations TOGA judges compensated or not informative are marked "masked".

Inputs : DATA/wild-mammal-knockouts/ubd_spiny/dl/toga/overview.table.tsv, dirs_<order>.txt, <order>/<dir>/loss_summ_data.tsv.gz and
         geneInactivatingMutations.tsv.gz (or inact_mut_data.txt.gz)
Outputs: results/toga_ubd.tsv          one row per assembly: order, lineage, UBD call, unmasked inactivating mutations
         results/toga_species.tsv      one row per species (binomial; TOGA's subspecies labels are merged into their
                                       species): best call over its assemblies
         results/toga_summary.tsv      counts used on the page
"""
import gzip
import os
import re
from concurrent.futures import ThreadPoolExecutor

import pandas as pd

from common import DL, RES

T = DL / "toga"
ENSG, ENST = "ENSG00000213886", "ENST00000377050.UBD"
ORDERS = ["Afrotheria", "Carnivora", "Chiroptera", "Dermoptera", "Eulipotyphla", "Lagomorpha", "Metatheria",
          "Perissodactyla", "Pholidota", "Primates", "Prototheria", "Rodentia", "Ruminantia", "Scandentia", "Suina",
          "Tylopoda", "Whippomorpha", "Xenarthra"]
GENE_RE = re.compile(rb"^GENE\t" + ENSG.encode() + rb"\t(\S+)$", re.M)
SKIP_TYPES = {"ATG"}
THREADS = int(os.environ.get("TOGA_THREADS", "1"))   # start-codon rows are not inactivating mutations


def ubd_call(fn):
    with gzip.open(fn, "rb") as f:
        m = GENE_RE.search(f.read())
    return m.group(1).decode() if m else "absent"


def ubd_mutations(fn):
    """Unmasked inactivating mutations of the UBD projections: (count, comma-separated types)."""
    n, types = 0, []
    key = ("# " + ENST + "\t").encode()
    with gzip.open(fn, "rb") as f:
        data = f.read()
    for line in data.split(b"\n"):
        if not line.startswith(key):
            continue
        p = line.decode().split("\t")
        if len(p) < 8 or p[4] in SKIP_TYPES:
            continue
        if p[6] == "unmasked":
            n += 1
            types.append(p[4])
    return n, ",".join(sorted(set(types)))


def binomial(label):
    """Species name from a TOGA label: genus and species epithet, so that subspecies (Canis lupus familiaris and
    Canis lupus dingo) count as one species. Labels such as 'Microcebus sp. 3 GT-2019' are kept whole."""
    w = label.split()
    return label if len(w) > 1 and w[1] == "sp." else " ".join(w[:2])


def read_assembly(job):
    o, d = job
    base = T / o / d
    call = ubd_call(base / "loss_summ_data.tsv.gz")
    mf = base / "geneInactivatingMutations.tsv.gz"
    if not mf.exists():
        mf = base / "inact_mut_data.txt.gz"
    if not mf.exists():
        raise FileNotFoundError(f"no mutation table for {o}/{d}")
    n_unm, types = ubd_mutations(mf)
    return call, n_unm, types


def main():
    RES.mkdir(exist_ok=True)
    ov = pd.read_csv(T / "overview.table.tsv", sep="\t").drop_duplicates("Assembly name").set_index("Assembly name")
    jobs = [(o, x.strip()) for o in ORDERS for x in open(T / f"dirs_{o}.txt") if x.strip()]
    with ThreadPoolExecutor(max_workers=THREADS) as ex:   # reading ~5 GB of tables is I/O bound
        res = list(ex.map(read_assembly, jobs))
    rows = []
    for (o, d), (call, n_unm, types) in zip(jobs, res):
        asm = d.split("__")[-1]
        if asm in ov.index:
            sp, lin, n50 = ov.loc[asm, "Species"], ov.loc[asm, "Taxonomic Lineage"], ov.loc[asm, "contig N50 (bp)"]
        else:   # assembly missing from the overview table: species from the directory name
            sp, lin, n50 = d.split("__")[0].replace("_", " "), "", None
        lin_t = [x.strip() for x in str(lin).split(";")]
        rows.append(dict(order=o, assembly=asm, directory=d, species=sp, binomial=binomial(sp),
                         family=next((t for t in lin_t if t.endswith("idae")), ""),
                         subfamily=next((t for t in lin_t if t.endswith("inae")), ""),
                         muroidea="Muroidea" in lin_t, contig_n50=n50, ubd_call=call,
                         unmasked_mutations=n_unm, mutation_types=types))
    df = pd.DataFrame(rows).sort_values(["order", "species", "assembly"])
    df["lost_with_mutation"] = (df["ubd_call"] == "L") & (df["unmasked_mutations"] > 0)
    df.to_csv(RES / "toga_ubd.tsv", sep="\t", index=False)

    # species level (binomial): lost-with-mutation if any assembly is; otherwise the call of the assembly with the
    # best contig N50
    rank = {"I": 0, "PI": 1, "UL": 2, "L": 3, "M": 4, "PM": 5, "PG": 6, "absent": 7}
    sp_rows = []
    for (o, sp), g in df.groupby(["order", "binomial"], sort=True):
        best = g.sort_values("contig_n50", ascending=False, na_position="last").iloc[0]
        sp_rows.append(dict(order=o, species=sp, family=best.family, subfamily=best.subfamily, muroidea=best.muroidea,
                            toga_labels=";".join(sorted(g["species"].unique())), n_assemblies=len(g), calls=",".join(sorted(g["ubd_call"], key=lambda c: rank.get(c, 9))),
                            call_best_n50=best.ubd_call, lost_with_mutation=bool(g["lost_with_mutation"].any()),
                            any_L=bool((g["ubd_call"] == "L").any()),
                            any_intact=bool(g["ubd_call"].isin(["I", "PI"]).any())))
    sp = pd.DataFrame(sp_rows)
    sp.to_csv(RES / "toga_species.tsv", sep="\t", index=False)

    summ = []
    add = lambda k, v: summ.append(dict(key=k, value=v))  # noqa: E731
    add("assemblies", len(df))
    add("toga_labels", int(df["species"].nunique()))   # species and subspecies as labelled by TOGA
    add("species", len(sp))
    for c, n in df["ubd_call"].value_counts().sort_index().items():
        add(f"assemblies_call_{c}", int(n))
    add("assemblies_lost_with_mutation", int(df["lost_with_mutation"].sum()))
    add("species_lost_with_mutation", int(sp["lost_with_mutation"].sum()))
    for o, n in sp[sp["lost_with_mutation"]].groupby("order").size().sort_values(ascending=False).items():
        add(f"species_lost_with_mutation_{o}", int(n))
    for o in ORDERS:
        add(f"species_{o}", int((sp["order"] == o).sum()))
    aco = df[df["species"].str.startswith("Acomys")]
    add("acomys_assemblies", len(aco))
    add("acomys_species", aco["binomial"].nunique())
    add("acomys_calls", ",".join(aco["assembly"] + ":" + aco["ubd_call"]))
    add("acomys_L", int((aco["ubd_call"] == "L").sum()))
    add("acomys_unmasked", ",".join(aco["assembly"] + ":" + aco["unmasked_mutations"].astype(str)))
    mur = sp[(sp["family"] == "Muridae") & ~sp["species"].str.startswith("Acomys")]
    add("muridae_other_species", len(mur))
    add("muridae_other_intact_best", int(mur["call_best_n50"].isin(["I", "PI"]).sum()))
    add("muridae_other_any_L", int(mur["any_L"].sum()))
    ger = sp[sp["subfamily"] == "Gerbillinae"]
    add("gerbil_species", len(ger))
    add("gerbil_calls", ",".join(ger["species"] + ":" + ger["calls"]))
    add("gerbil_any_L", int(ger["any_L"].sum()))
    rod = sp[(sp["order"] == "Rodentia") & ~sp["species"].str.startswith("Acomys")]
    add("rodent_other_species", len(rod))
    add("rodent_other_lost_with_mutation", int(rod["lost_with_mutation"].sum()))
    add("rodent_other_any_L", int(rod["any_L"].sum()))
    muro = sp[sp["muroidea"] & ~sp["species"].str.startswith("Acomys")]
    add("muroidea_other_species", len(muro))
    add("muroidea_other_any_L", int(muro["any_L"].sum()))
    add("muroidea_other_lost_with_mutation", int(muro["lost_with_mutation"].sum()))
    add("muroidea_other_lost_with_mutation_species", ";".join(muro[muro["lost_with_mutation"]]["species"]))
    for name in ["Felis catus", "Canis lupus familiaris", "Oryctolagus cuniculus", "Mus musculus", "Rattus norvegicus",
                 "Homo sapiens", "Heterocephalus glaber"]:
        g = df[df["species"] == name]
        add(f"calls_{name.replace(' ', '_')}", ",".join(g["assembly"] + ":" + g["ubd_call"] + ":" +
                                                          g["unmasked_mutations"].astype(str)))
    lag = sp[sp["order"] == "Lagomorpha"]
    add("lagomorph_calls", ",".join(lag["species"] + ":" + lag["calls"]))
    out = pd.DataFrame(summ)
    out.to_csv(RES / "toga_summary.tsv", sep="\t", index=False)
    with pd.option_context("display.width", 250, "display.max_colwidth", 200):
        print(out.to_string(index=False))


if __name__ == "__main__":
    main()
