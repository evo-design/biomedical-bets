"""Collect every number shown on the page into numbers.json (rounded in code)."""
import json

import pandas as pd

from common import ASM, GENES, HERE, RES

C = pd.read_csv(RES / "calls.tsv", sep="\t")
IV = pd.read_csv(RES / "tnfrsf6b_interval.tsv", sep="\t")
RS = pd.read_csv(RES / "refseq_support.tsv", sep="\t").set_index("accession")
RC = pd.read_csv(RES / "rna_counts.tsv", sep="\t").set_index("region")
RJ = pd.read_csv(RES / "rna_junctions.tsv", sep="\t")
TS = pd.read_csv(RES / "toga_species.tsv", sep="\t")
TA = pd.read_csv(RES / "toga_assemblies.tsv", sep="\t")


def call(asm, gene):
    return C[(C.asm == asm) & (C.gene == gene)].iloc[0]


def pct(x, nd=1):
    return round(100 * float(x), nd)


N = {}
# guinea pig DcR3 in both assemblies
for asm in ["cavpor4", "cavpor3"]:
    r = call(asm, "TNFRSF6B")
    N[f"gp_{asm}_tnfrsf6b"] = dict(status=r.status, coverage_pct=pct(r["cov"]), identity_pct=pct(r.identity),
                                   frameshifts=int(r.fs), stops=int(r.st), synteny=int(r.synteny),
                                   n_anchors=int(r.n_anchors), n_exons=int(r.n_cds), bits=round(float(r.rbh_bits)),
                                   second_hit=r.second_hit, second_bits=round(float(r.second_bits)))
# identity of every intact model to the human protein, and status grid
grid = {}
for asm in ASM:
    grid[asm] = {}
    for g in GENES + ["TNFRSF11B", "MCHR1", "CETP", "GULO"]:
        r = call(asm, g)
        grid[asm][g] = dict(status=r.status, identity_pct=None if r.status == "absent" else pct(r.identity),
                            coverage_pct=None if r.status == "absent" else pct(r["cov"]))
N["grid"] = grid
st = C.pivot(index="asm", columns="gene", values="status")
N["n_assemblies"] = len(ASM)
N["n_species"] = int(C.species.nunique())
# summaries by clade
clade = C.drop_duplicates("asm").set_index("asm").clade
def n_intact(gene, cl):
    a = [x for x in ASM if clade[x] == cl]
    return dict(intact=int((st.loc[a, gene] == "intact").sum()), n=len(a))
N["by_clade"] = {cl: {g: n_intact(g, cl) for g in GENES + ["TNFRSF11B", "MCHR1"]} for cl in clade.unique()}
# identity ranges of intact models by clade
rng = {}
for cl in clade.unique():
    rng[cl] = {}
    for g in GENES:
        d = C[(C.clade == cl) & (C.gene == g) & (C.status == "intact")]
        if len(d):
            rng[cl][g] = dict(n=len(d), min_pct=pct(d.identity.min()), max_pct=pct(d.identity.max()))
N["identity_ranges"] = rng
N["controls_intact_all"] = {g: int((st[g] == "intact").sum()) for g in ["TNFRSF11B", "MCHR1"]}
fk = call("fukdam", "TNFRSF6B")
N["fukdam_tnfrsf6b"] = dict(status=fk.status, frameshifts=int(fk.fs), stops=int(fk.st), identity_pct=pct(fk.identity))
jj = call("jacjac", "TNFRSF6B")
N["jerboa_tnfrsf6b"] = dict(status=jj.status, identity_pct=pct(jj.identity), coverage_pct=pct(jj["cov"]), synteny=int(jj.synteny))
gm = call("cavpor4", "MCHR2")
N["gp_mchr2"] = dict(status=gm.status, coverage_pct=pct(gm["cov"]), frameshifts=int(gm.fs), stops=int(gm.st))
sq_il26 = C[(C.clade == "Sciuridae") & (C.gene == "IL26") & (C.status == "disrupted")]
N["sciurid_il26_disrupted"] = dict(n=len(sq_il26), frameshifts=[int(x) for x in sq_il26.fs], stops=[int(x) for x in sq_il26.st],
                                   asm=list(sq_il26.asm))
# mouse and rat: all five genes absent, controls intact
mr = ["mm39", "rn8"]
N["mouse_rat_five_absent"] = bool((st.loc[mr, GENES] == "absent").all().all())
N["mouse_rat_controls_intact"] = bool((st.loc[mr, ["TNFRSF11B", "MCHR1"]] == "intact").all().all())
N["control_cetp"] = {a: st.loc[a, "CETP"] for a in ["mm39", "rn8", "cavpor4", "ictri"]}
g = call("cavpor4", "GULO")
N["control_gulo_gp"] = dict(status=g.status, frameshifts=int(g.fs), stops=int(g.st))
N["control_gulo_mouse_rat"] = {a: st.loc[a, "GULO"] for a in mr}
# interval between RTEL1 and ARFRP1
iv = IV.set_index("asm")
for a in ["mm39", "rn8", "cavpor4", "cavpor3", "mesaur", "ictri"]:
    r = iv.loc[a]
    N[f"interval_{a}"] = dict(length_kb=round(float(r.length) / 1000, 1),
                              n_bases=None if pd.isna(r.get("n_bases")) else int(r.n_bases))
absent_iv = IV[(IV.tnfrsf6b == "absent") & IV.same_contig.astype(bool)]
N["interval_absent_n_assemblies"] = len(absent_iv)
N["interval_absent_gapfree"] = int((absent_iv.n_bases == 0).sum())
N["interval_absent_len_kb_range"] = [round(absent_iv.length.min() / 1000, 1), round(absent_iv.length.max() / 1000, 1)]
# RefSeq support
for acc, r in RS.iterrows():
    N[f"refseq_{r.gene}_{'gp' if r.species == 'guinea pig' else 'ictri'}"] = dict(
        accession=acc, rnaseq_coverage_pct=None if pd.isna(r.rnaseq_coverage_pct) else int(r.rnaseq_coverage_pct),
        samples_all_introns=int(r.samples_all_introns), long_sra_reads=int(r.long_sra_reads))
# RNA-seq
N["rna_total_q20_million"] = round(RC.loc["TNFRSF6B", "total_q20"] / 1e6, 2)
for reg in ["TNFRSF6B", "ARFRP1", "RTEL1", "STMN3"]:
    N[f"rna_{reg}"] = dict(reads=int(RC.loc[reg, "reads"]), spliced=int(RC.loc[reg, "spliced"]),
                           length_kb=round(RC.loc[reg, "length"] / 1000, 2),
                           rpm_per_kb=round(float(RC.loc[reg, "reads_per_million_per_kb"]), 2))
mj = RJ[RJ.matches_model_intron.astype(bool)].sort_values("start")
N["rna_junctions_matching"] = [int(x) for x in mj.reads]
N["rna_n_model_introns"] = int(call("cavpor4", "TNFRSF6B").n_cds) - 1
N["rna_junction_reads_other"] = int(RJ[~RJ.matches_model_intron.astype(bool)].reads.sum())
# TOGA across rodents
N["toga_n_assemblies"] = len(TA)
N["toga_n_species"] = len(TS)
tg = {}
for grp, d in TS.groupby("group"):
    tg[grp] = {"n": len(d)}
    for g in GENES + ["MCHR1"]:
        vc = d[g].value_counts()
        tg[grp][g] = {k: int(v) for k, v in vc.items()}
N["toga_groups"] = tg
N["toga_mchr1_ul_species"] = int((TS.MCHR1 == "UL").sum())
N["toga_tnfrsf6b_intact_species"] = int((TS.TNFRSF6B == "I").sum())
sc = TS[TS.group.isin(["Sciuridae", "Other Sciuromorpha"])]
N["toga_sciuromorpha"] = {"n": len(sc), **{g: int((sc[g] == "I").sum()) for g in GENES}}
mu = TS[TS.group == "Muridae, Cricetidae, and Nesomyidae"]
N["toga_muroid_n"] = len(mu)
N["toga_muroid_intact"] = {g: int((mu[g] == "I").sum()) for g in GENES}
gp = TS[TS.species == "Cavia porcellus"].iloc[0]
N["toga_guinea_pig"] = {g: gp[g] for g in GENES}

json.dump(N, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(N, indent=1, sort_keys=True))
