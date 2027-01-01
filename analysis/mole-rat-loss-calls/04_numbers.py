"""Collect every number shown on the page into numbers.json (values computed from results/)."""
import json

import pandas as pd

from common import ASM, CLAIMS, DISPUTED, EIGHT, HERE, LONG_READ, PARALOGS, RES, SIX

S = pd.read_csv(RES / "claims_status.tsv", sep="\t")
SUM = pd.read_csv(RES / "claim_summary.tsv", sep="\t")
CAL = pd.read_csv(RES / "calibration.tsv", sep="\t").set_index("asm")
MO = pd.read_csv(RES / "mouse_status.tsv", sep="\t")
SEC = pd.read_csv(RES / "secondary_hits.tsv", sep="\t")
REF = pd.read_csv(RES / "refseq_support.tsv", sep="\t").set_index("gene")
MOD = pd.read_csv(RES / "refseq_models.tsv", sep="\t")
TOGA = pd.read_csv(RES / "toga_classes.tsv", sep="\t")
CUR = pd.read_csv(RES / "curated_azin2.tsv", sep="\t").iloc[0]

st = S.pivot(index="gene", columns="asm", values="status")
n = {}
n["claims_named"] = len(SUM)
n["claims_tested"] = int((SUM.cls != "not_tested").sum())
n["claims_not_tested"] = int((SUM.cls == "not_tested").sum())
for k, v in SUM.cls.value_counts().items():
    n[f"class_{k}"] = int(v)
n["other_tested"] = n["claims_tested"] - len(EIGHT)
n["list_sizes"] = {k: len(v) for k, v in CLAIMS.items()}

# the six genes and the two disputed ones
n["six_intact_both_long_read"] = int(sum(all(st.loc[g, a] == "intact" for a in LONG_READ) for g in SIX))
n["six_intact_hetgla2"] = int(sum(st.loc[g, "hetgla2"] == "intact" for g in SIX))
n["six_intact_hetgla1"] = int(sum(st.loc[g, "hetgla1"] == "intact" for g in SIX))
n["eight_intact_both_long_read"] = int(sum(all(st.loc[g, a] == "intact" for a in LONG_READ) for g in EIGHT))
n["eight_named_gene_tops_locus_all_assemblies"] = int(sum(
    (S[(S.gene == g)].top_query_at_locus == f"HS_{g}").all() for g in EIGHT))
gs = S.set_index(["gene", "asm"])
for g in EIGHT:
    for a in ASM:
        r = gs.loc[(g, a)]
        n[f"{g}_{a}"] = dict(status=r.status, cov=float(r["cov"]), identity=float(r.identity), fs=int(r.fs), st=int(r.st))
n["six_identity_pct_lr2025"] = {g: round(100 * float(gs.loc[(g, "lr2025")].identity), 1) for g in SIX}
n["six_identity_pct_min"] = min(n["six_identity_pct_lr2025"].values())
n["six_identity_pct_max"] = max(n["six_identity_pct_lr2025"].values())
n["paralogs_per_gene"] = {g: len(v) for g, v in PARALOGS.items()}
n["min_cov_six_long_read"] = float(S[S.gene.isin(SIX) & S.asm.isin(LONG_READ)]["cov"].min())
n["GUCY2D_fs_hetgla1"] = int(gs.loc[("GUCY2D", "hetgla1")].fs)
n["SLC24A1_fs_hetgla1"] = int(gs.loc[("SLC24A1", "hetgla1")].fs)
n["disputed_nc_donor_all_four"] = int(sum(
    all(isinstance(gs.loc[(g, a)].nc_donor, str) and gs.loc[(g, a)].nc_donor != "" for a in ASM) for g in DISPUTED))
n["GNAT2_donor"] = gs.loc[("GNAT2", "lr2025")].nc_donor
n["CRYBA4_donor"] = gs.loc[("CRYBA4", "lr2025")].nc_donor

# mouse queries
mo = MO.pivot(index="gene", columns="asm", values="status")
n["mouse_six_intact_both_long_read"] = int(sum(all(mo.loc[g, a] == "intact" for a in LONG_READ) for g in SIX))
n["mouse_six_intact_hetgla1"] = int(sum(mo.loc[g, "hetgla1"] == "intact" for g in SIX))
n["mouse_disputed_nc_donor"] = int(sum((MO[MO.gene == g].nc_donor.fillna("") != "").all() for g in DISPUTED))

# calibration
for a in ASM:
    c = CAL.loc[a]
    n[f"controls_{a}"] = dict(n=int(c.n_controls), aligned=int(c.n_aligned), intact=int(c.n_intact),
                             pct_intact=round(100 * float(c.frac_intact_of_aligned), 1),
                             pct_not_intact=round(100 - 100 * float(c.frac_intact_of_aligned), 1),
                             aligned_nc_donor=int(c.n_aligned_nc_donor), identity_floor=round(float(c.identity_floor), 3))
n["controls_seed"] = 217

# RefSeq and curated record
for g in EIGHT:
    r = REF.loc[g]
    full = MOD[(MOD.gene == g) & (MOD.frac_human_length >= 0.9)]
    n[f"refseq_{g}"] = dict(samples_all_introns=int(r.max_samples_all_introns_full_length),
                            rnaseq_coverage_pct=int(r.max_rnaseq_coverage_full_length),
                            n_full_length_models=int(r.n_full_length),
                            protein_aa=int(full.protein_aa.max()), human_aa=int(full.human_aa.iloc[0]),
                            low_quality=bool(r.any_low_quality))
n["refseq_four_samples_min"] = int(REF.loc[["AZIN2", "DEDD", "CNOT4", "RNF5"]].max_samples_all_introns_full_length.min())
n["refseq_four_samples_max"] = int(REF.loc[["AZIN2", "DEDD", "CNOT4", "RNF5"]].max_samples_all_introns_full_length.max())
# CNOT4 models of the full human length (713 residues), the canonical isoform
cn = MOD[(MOD.gene == "CNOT4") & (MOD.protein_aa == MOD.human_aa)]
n["refseq_CNOT4_canonical"] = dict(n_models=int(len(cn)), samples_all_introns=int(cn.samples_all_introns.max()),
                                   protein_aa=int(cn.protein_aa.iloc[0]))
n["curated_azin2"] = dict(record=CUR.record, reviewed=bool(CUR.reviewed), derived_from=CUR.derived_from,
                          protein_aa=int(CUR.protein_aa), human_aa=int(CUR.human_aa))

# TOGA
t = TOGA.pivot(index="gene", columns="toga_assembly", values="toga_class")
n["toga_six_intact_both"] = int(sum((t.loc[g] == "I").all() for g in SIX))
n["toga_disputed_uncertain_loss_both"] = int(sum((t.loc[g] == "UL").all() for g in DISPUTED))

# DEDD processed copy
for a in ["hetgla1", "lr2025"]:
    r = SEC[(SEC.gene == "DEDD") & (SEC.asm == a)].iloc[0]
    n[f"DEDD_copy_{a}"] = dict(fs=int(r.fs), st=int(r.st), n_exons=int(r.n_cds), identity=round(float(r.identity), 3),
                               pct_identity=round(100 * float(r.identity), 1))
n["DEDD_parent_identity_pct"] = round(100 * float(gs.loc[("DEDD", "lr2025")].identity), 1)
n["secondary_lesioned_genes"] = sorted(SEC.gene.unique().tolist())

# the paper's gene lists: how many named genes are among the six
n["spermatogenesis_listed"] = len(CLAIMS["spermatogenesis"])
n["spermatogenesis_intact"] = len([g for g in CLAIMS["spermatogenesis"] if g in SIX])
n["ring_listed"] = len(CLAIMS["ring"])
n["ring_intact"] = len([g for g in CLAIMS["ring"] if g in SIX])
n["table2_listed"] = len(CLAIMS["table2"])
n["table2_intact"] = len([g for g in CLAIMS["table2"] if g in SIX])
n["n_assemblies"] = len(ASM)

json.dump(n, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(n, indent=1, sort_keys=True))
