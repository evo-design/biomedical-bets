"""TOGA tables: polecat loss count and family inflation, the flag list, mustelid concordance, mutation types, GISMO.

1. Gene-level classes of all 681 TOGA human-reference assemblies (cached as a matrix for later steps).
2. Family-relative inflation of loss (L) calls: L of an assembly divided by the median L of the other species'
   assemblies in its family, with two baselines: every other-species assembly ("all") or one assembly per species,
   the T2T assembly if any and otherwise the one with the highest contig N50 ("best"). A RefSeq (GCF_) copy of a
   GenBank (GCA_) assembly with the same accession number and version is the same sequence and counts once.
3. Flag list: assemblies with contig N50 >= 1 Mb and inflation >= 1.5.
4. Concordance between the polecat (HLmusPut1) and two contiguous Mustela assemblies: domestic ferret (HLmusFur2, the
   same species) and ermine (HLmusErm1); ferret vs ermine as a control; American mink (HLneoVis1) for context.
   forward f = share of the test assembly's L genes called I in the other; reverse r = the converse; control = share
   of the test assembly's I genes called I in the other.
5. Inactivating-mutation types (TOGA geneInactivatingMutations, all transcript projections) in the three Mustela.
6. GISMO input table (genestat_26-07-2023.txt): which flagged assemblies it uses, and its polecat and ferret rows.
Writes results/assemblies.tsv, mustelids.tsv, flag_list.tsv, concordance.tsv, mutation_types.tsv, gismo.tsv.
"""
import gzip

import numpy as np
import pandas as pd

from common import CLASSES, CODE, DL, RES, TOGA, class_matrix, save_matrix

RES.mkdir(exist_ok=True)
MUS = {"HLmusPut1": "Carnivora/Mustela_putorius__European_polecat__HLmusPut1",
       "HLmusFur2": "Carnivora/Mustela_putorius_furo__domestic_ferret__HLmusFur2",
       "HLmusErm1": "Carnivora/Mustela_erminea__ermine__HLmusErm1"}

# ---------------------------------------------------------------- 1. classes and assembly table
m, W = class_matrix()
save_matrix(W)
print("assemblies", W.shape[1], "genes", W.shape[0])
ov = pd.read_csv(TOGA / "overview.table.tsv", sep="\t")
ov = ov.rename(columns={"Assembly name": "assembly", "contig N50 (bp)": "n50", "Taxonomic Lineage": "lineage",
                        "Species": "species", "NCBI accession / source": "accession", "Common name": "common"})
A = m[["dir", "assembly"]].copy()
A["species_dir"] = A["dir"].str.split("/").str[1].str.split("__").str[0].str.replace("_", " ")
A = A.merge(ov[["assembly", "species", "common", "n50", "lineage", "accession"]], on="assembly", how="left")
A["species_use"] = A.species.fillna(A.species_dir)   # T2T assemblies have no overview row
# Species identity for the baselines: the binomial, so subspecies and domestic forms count as their species (the
# overview lists the domestic ferret as "Mustela putorius furo", a form of the polecat, Mustela putorius).
A["species_key"] = [" ".join(w) if len(w) > 1 and w[1] == "sp." else " ".join(w[:2]) for w in A.species_use.str.split()]
A["t2t"] = A.n50.isna()
for c in CLASSES:
    A[c] = [int((W[a].values == CODE[c]).sum()) for a in A.assembly]
A["intact_frac"] = A.I / A[CLASSES].sum(axis=1)


def family(lin):
    if not isinstance(lin, str):
        return None
    fams = [t.strip() for t in lin.split(";") if t.strip().endswith("idae")]
    return fams[-1] if fams else None


A["family"] = A.lineage.map(family)
fill = A.dropna(subset=["family"]).groupby("species_dir").family.first()
A["family"] = A.family.fillna(A.species_dir.map(fill))
gfill = A.dropna(subset=["family"]).assign(genus=lambda x: x.species_dir.str.split().str[0]).groupby("genus").family.first()
miss = A.family.isna()
A.loc[miss, "family"] = A.loc[miss, "species_dir"].str.split().str[0].map(gfill)
# Genera with no other assembly and no overview row (a T2T assembly): family from standard taxonomy.
GENUS_FAMILY = {"Allochrocebus": "Cercopithecidae"}   # L'Hoest's monkey (HLallLhoT), an Old World monkey
miss = A.family.isna()
A.loc[miss, "family"] = A.loc[miss, "species_dir"].str.split().str[0].map(GENUS_FAMILY)
print("assemblies without a family:", A.loc[A.family.isna(), "assembly"].tolist())

# GenBank/RefSeq twins: TOGA lists a few assemblies twice, under the GenBank (GCA_) and the RefSeq (GCF_) accession
# with the same number and version, i.e. the same sequence. Each pair counts once in the baselines, the flag list, and
# Fig. 2B (the GenBank entry is kept; the RefSeq copy gets no inflation value).
acc = A.accession.fillna("")
core = acc.str.extract(r"^GC[AF]_(\d+\.\d+)$")[0]
A["refseq_twin"] = acc.str.startswith("GCF_") & core.isin(set(core[acc.str.startswith("GCA_")].dropna()))
print("RefSeq copies of GenBank assemblies, counted once:", A.loc[A.refseq_twin, "assembly"].tolist())

# ---------------------------------------------------------------- 2. family-relative inflation
A["key"] = np.where(A.t2t, np.inf, A.n50)
U = A[~A.refseq_twin]
best = U.sort_values(["key", "assembly"], ascending=[False, True], kind="stable").groupby("species_key").head(1)
for how, ref in [("all", U), ("best", best)]:
    vals, ns = [], []
    for r in A.itertuples(index=False):
        o = ref[(ref.family == r.family) & (ref.species_key != r.species_key)]
        vals.append(r.L / o.L.median() if len(o) and not r.refseq_twin else np.nan)
        ns.append(len(o))
    A[f"infl_{how}"] = vals
    A[f"n_ref_{how}"] = ns
A.drop(columns=["key"]).assign(n50=A.n50.astype("Int64")).to_csv(RES / "assemblies.tsv", sep="\t", index=False, float_format="%.6g")
mus = A[A.family == "Mustelidae"].sort_values("L")
mus.assign(n50=mus.n50.astype("Int64"))[["assembly", "species_use", "species_key", "common", "n50", "I", "L", "UL", "intact_frac",
                                         "infl_all", "infl_best"]].to_csv(
    RES / "mustelids.tsv", sep="\t", index=False, float_format="%.6g")
pc = A.set_index("assembly").loc["HLmusPut1"]
print(f"polecat: L {pc.L} I {pc.I} UL {pc.UL} intact fraction {pc.intact_frac:.3f} contig N50 {pc.n50:.0f}; "
      f"inflation all {pc.infl_all:.3f} (n {pc.n_ref_all}), best {pc.infl_best:.3f} (n {pc.n_ref_best})")

# ---------------------------------------------------------------- 3. flag list
hk = set(A[A.n50.notna() & ~A.refseq_twin].sort_values(["n50", "assembly"], ascending=[False, True], kind="stable")
         .groupby("species_key").head(1).assembly)
G = pd.read_csv(DL / "gismo" / "genestat_26-07-2023.txt", sep="\t")
G = G.rename(columns={G.columns[0]: "species"})
gismo = set(G.assembly_name)
flags = []
for how in ["all", "best"]:
    f = A[(A.n50 >= 1e6) & (A[f"infl_{how}"] >= 1.5)].copy()
    f["baseline"] = how
    f["inflation"] = f[f"infl_{how}"]
    f["species_highest_n50"] = f.assembly.isin(hk)
    f["in_gismo"] = f.assembly.isin(gismo)
    flags.append(f)
    print(f"flag list ({how}): {len(f)} assemblies; in GISMO {int(f.in_gismo.sum())}: {sorted(f.loc[f.in_gismo, 'assembly'])}")
F = pd.concat(flags)[["baseline", "assembly", "species_use", "common", "family", "accession", "n50", "L", "inflation",
                       "intact_frac", "species_highest_n50", "in_gismo"]]
F.assign(n50=F.n50.astype("Int64")).sort_values(["baseline", "inflation"], ascending=[True, False]).to_csv(RES / "flag_list.tsv", sep="\t", index=False,
                                                                        float_format="%.6g")

# ---------------------------------------------------------------- 4. concordance
rows = []
for a, b in [("HLmusPut1", "HLmusFur2"), ("HLmusPut1", "HLmusErm1"), ("HLmusFur2", "HLmusErm1"), ("HLmusPut1", "HLneoVis1")]:
    x = W[[a, b]]
    x = x[(x[a] >= 0) & (x[b] >= 0)]
    tL, bL = x[a] == CODE["L"], x[b] == CODE["L"]
    other = x.loc[tL, b].map(dict(enumerate(CLASSES))).value_counts()
    r = dict(test=a, other=b, n_genes=len(x), test_L=int(tL.sum()), test_L_I_in_other=int((x.loc[tL, b] == CODE["I"]).sum()),
             other_L=int(bL.sum()), other_L_I_in_test=int((x.loc[bL, a] == CODE["I"]).sum()))
    r["f"] = r["test_L_I_in_other"] / r["test_L"]
    r["r"] = r["other_L_I_in_test"] / r["other_L"]
    r["excess"] = r["f"] - r["r"]
    r["f_I_or_PI"] = x.loc[tL, b].isin([CODE["I"], CODE["PI"]]).mean()
    tI = x[a] == CODE["I"]   # control: the test assembly's intact genes
    r["test_I"] = int(tI.sum())
    r["test_I_I_in_other"] = int((x.loc[tI, b] == CODE["I"]).sum())
    r["f_control"] = r["test_I_I_in_other"] / r["test_I"]
    for c in CLASSES:
        r[f"test_L_{c}_in_other"] = int(other.get(c, 0))
    rows.append(r)
C = pd.DataFrame(rows)
x = W[["HLmusPut1", "HLmusFur2", "HLmusErm1"]]
pl = x[x.HLmusPut1 == CODE["L"]]
both = int(((pl.HLmusFur2 == CODE["I"]) & (pl.HLmusErm1 == CODE["I"])).sum())
C["polecat_L_I_in_ferret_and_ermine"] = both
C.to_csv(RES / "concordance.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 250)
print(C[["test", "other", "test_L", "test_L_I_in_other", "f", "other_L", "other_L_I_in_test", "r", "excess"]].to_string())
print("polecat L genes called I in both ferret and ermine:", both)

# ---------------------------------------------------------------- 5. inactivating-mutation types
mrows = []
for a, d in MUS.items():
    types, dels = {}, {}
    with gzip.open(TOGA / d / "geneInactivatingMutations.tsv.gz", "rt") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) != 8:
                continue   # GENE header lines and blank separators
            types[p[4]] = types.get(p[4], 0) + 1
            if p[4] == "FS_DEL":
                dels[p[5]] = dels.get(p[5], 0) + 1
    if not types:
        raise SystemExit(f"no mutation rows parsed for {a}")
    mrows.append(dict(assembly=a, FS_DEL_1bp=dels.get("-1", 0), FS_DEL_2bp=dels.get("-2", 0),
                      FS_DEL_other=types.get("FS_DEL", 0) - dels.get("-1", 0) - dels.get("-2", 0),
                      FS_DEL=types.get("FS_DEL", 0), FS_INS=types.get("FS_INS", 0), STOP=types.get("STOP", 0),
                      SSM=types.get("SSM", 0)))
M = pd.DataFrame(mrows)
M.to_csv(RES / "mutation_types.tsv", sep="\t", index=False)
print(M.to_string())

# ---------------------------------------------------------------- 6. GISMO rows
g = G[G.assembly_name.isin(["HLmusPut1", "HLmusFur2", "HLmusErm1"])][
    ["species", "common_name", "assembly_name", "NCBIcode", "contig_N50_bp", "Intact", "partially_intact",
     "uncertain_loss", "lost", "missing"]]
g.assign(n_species_in_input=len(G)).to_csv(RES / "gismo.tsv", sep="\t", index=False)
print("GISMO species:", len(G))
print(g.to_string())
