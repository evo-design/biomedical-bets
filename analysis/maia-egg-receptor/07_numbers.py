"""Step 7: collect every number shown on the page into numbers.json (reads results/ only)."""
import json

import pandas as pd

from common import HERE, RES


def py(x):
    if hasattr(x, "item"):
        x = x.item()
    return round(x, 6) if isinstance(x, float) else x


def tsv(name):
    return pd.read_csv(RES / name, sep="\t")


N = {}

# oocyte RNA
s = tsv("oocyte_samples.tsv")
summ = tsv("oocyte_summary.tsv").set_index(["dataset", "gene"])
sets = ["GSE107746", "GSE95477", "GSE155179", "GSE158802"]
N["oocytes"] = {"n_total": int(len(s)), "n_sets": len(sets),
                "fcrl3_n_ge1_total": int((s.FCRL3 >= 1).sum()), "fcrl3_n_gt0_total": int((s.FCRL3 > 0).sum()),
                "cr2_n_ge1_total": int((s.CR2 >= 1).sum()), "cd9_n_ge1_total": int((s.CD9 >= 1).sum()),
                "juno_n_ge1_total": int((s.IZUMO1R >= 1).sum())}
for d in sets:
    sub = s[s.dataset == d]
    N["oocytes"][d] = {
        "n": int(len(sub)), "unit": sub.unit.iloc[0], "groups": {k: int(v) for k, v in sub.group.value_counts().items()},
        "fcrl3_max": py(sub.FCRL3.max()), "fcrl3_mean": py(sub.FCRL3.mean()),
        "juno_mean": py(sub.IZUMO1R.mean()), "juno_pct_of_mean": py(summ.loc[(d, "IZUMO1R"), "pct_of_mean"]),
        "cr2_n_ge1": int((sub.CR2 >= 1).sum()), "zp2_max": py(sub.ZP2.max()), "zp2_n_ge1": int((sub.ZP2 >= 1).sum()),
        "fcgr_frac_ge1": {g: py((sub[g] >= 1).mean()) for g in ["FCGR1A", "FCGR2A", "FCGR2B", "FCGR3A", "FCGRT"]}}
yng = s[(s.dataset == "GSE95477") & (s.group == "YNG MII")]
N["oocytes"]["GSE95477_young_MII"] = {"n": int(len(yng)), "fcrl3_mean": py(yng.FCRL3.mean()),
                                      "juno_mean": py(yng.IZUMO1R.mean())}
N["oocytes"]["juno_pct_min"] = py(min(N["oocytes"][d]["juno_pct_of_mean"] for d in sets))
N["oocytes"]["fcgr2a_2b_3a_max_frac_ge1"] = py(max(N["oocytes"][d]["fcgr_frac_ge1"][g] for d in sets
                                                   for g in ["FCGR2A", "FCGR2B", "FCGR3A"]))
N["oocytes"]["fcgr1a_frac_ge1_other_max"] = py(max(N["oocytes"][d]["fcgr_frac_ge1"]["FCGR1A"] for d in sets[1:]))

# HPA
h = tsv("hpa_cell_types.tsv")
N["hpa"] = {f"{r.gene}|{r.cell_type}": py(r.nCPM) for r in h.itertuples()}
ihc = tsv("hpa_ovary_ihc.tsv")
N["hpa_ihc"] = {f"{r.gene}|{r.cell_type}": f"{r.Level} ({r.Reliability})" for r in ihc.itertuples()}

# GDS3256 array
g = tsv("gds3256_probes.tsv")
N["gds3256"] = {}
for (gene, grp), sub in g.groupby(["gene", "group"]):
    N["gds3256"][f"{gene}|{grp}"] = {"min": py(sub.signal.min()), "max": py(sub.signal.max()),
                                     "n_probes": int(sub.probe.nunique()), "n_pools": int(sub["sample"].nunique())}

# somatic follicle cells
sf = tsv("somatic_follicle.tsv")
f3 = sf[sf.gene == "FCRL3"]
N["somatic"] = {f"{r.source}|{r.cell}": {"n": int(r.n), "n_gt0": int(r.n_gt0), "n_ge1": int(r.n_ge1),
                                         "max": py(r.max)} for r in f3.itertuples()}
cum = f3[f3.cell == "cumulus"]
N["somatic"]["cumulus_total"] = {"n": int(cum.n.sum()), "n_ge1": int(cum.n_ge1.sum()), "max": py(cum["max"].max())}

# proteomes
pt = tsv("proteome_tables.tsv").set_index("table")
pp = tsv("proteome_presence.tsv")
N["proteomes"] = {}
for t, r in pt.iterrows():
    N["proteomes"][t] = {k: py(v) for k, v in r.items() if pd.notna(v) and k != "kind"}
    sub = pp[pp.table == t].set_index("target").matching_rows
    N["proteomes"][t]["found"] = {k: int(v) for k, v in sub.items()}
pep = pp[pp.table == "single-oocyte peptides (2022)"].set_index("target").matching_rows
N["proteomes"]["single-oocyte peptides (2022)"] = {"n_peptides": int(pp[pp.table == "single-oocyte peptides (2022)"]
                                                                     .n_proteins.iloc[0]),
                                                   "found": {k: int(v) for k, v in pep.items()}}
ff26 = pp[pp.table.str.startswith("follicular fluid (2026)")]
N["proteomes"]["follicular fluid (2026) tables"] = {"n_tables": int(ff26.table.nunique()),
                                                    "rows_min": int(ff26.n_proteins.min()),
                                                    "rows_max": int(ff26.n_proteins.max()),
                                                    "fcrl3_rows": int(ff26[ff26.target == "FCRL3"].matching_rows.sum())}
cc = tsv("ccle_fcrl3.tsv")
N["ccle"] = {"n_lines_quantified": int(len(cc)), "n_lines_total": int(cc.n_lines_total.iloc[0]),
             "top_lines": [x.split("_")[0] for x in cc.cell_line.head(2)], "top_values": [py(x) for x in cc.value.head(2)]}

# orthologs
o = tsv("orthologs_summary.tsv").set_index("query")
N["orthologs"] = {q: {k: py(v) for k, v in r.items()} for q, r in o.iterrows()}
er = tsv("ensembl_rodents.tsv")
N["orthologs"]["ensembl_fcrl3_rodents"] = sorted(er[er.FCRL3].species)
N["orthologs"]["ensembl_fcrl5_muroids"] = sorted(er[er.FCRL5 & er.muroid].species)
N["orthologs"]["ensembl_fcrl3_in_fcrl5_muroids"] = int((er.FCRL5 & er.muroid & er.FCRL3).sum())

# tree and reciprocal comparison
cl = tsv("fcrl_tree_clades.tsv").set_index("label")
N["tree"] = {k: {"support": py(r.support), "n_tips": int(r.n_tips)} for k, r in cl.iterrows()}
N["tree"]["n_proteins"] = 20
bl = tsv("hamster_blastp.tsv").set_index("human")
N["hamster_blastp_bits"] = {k.replace("Hsa_", ""): py(v) for k, v in bl.bits.items()}

# hamster oocytes
ho = tsv("hamster_oocytes.tsv").set_index("human_gene")
N["hamster_oocytes"] = {k: {"mean_cpm": py(r.mean_cpm), "max_cpm": py(r.max_cpm), "n_ge1": int(r.n_ge1_cpm),
                            "n": int(r.n_samples), "pct": py(r.pct_among_expressed)} for k, r in ho.iterrows()}
hr = tsv("hamster_oocytes_refseq.tsv").set_index("refseq_name")
N["hamster_oocytes_refseq"] = {k: {"ensembl_gene": r.ensembl_gene, "pident": py(r.pident), "aln_length": int(r.aln_length),
                                   "mean_cpm": py(r.mean_cpm), "max_cpm": py(r.max_cpm), "n_ge1": int(r.n_ge1_cpm),
                                   "n": int(r.n_samples), "pct": py(r.pct_among_expressed)} for k, r in hr.iterrows()}

# immunogen identity
im = tsv("immunogen_identity.tsv")
N["immunogen"] = {f"{r.species}|{r.protein}": {"overall": py(r.immunogen_identity_pct), "max_domain": py(r.max_domain_pct),
                                                "best_domain": r.best_domain} for r in im.itertuples()}
fcgr = im[im.protein.str.startswith("FCGR") & ~im.protein.eq("FCGRT")]
N["immunogen"]["fcgr_overall_max"] = py(fcgr.immunogen_identity_pct.max())
N["immunogen"]["fcgr_domain_max"] = py(fcgr.max_domain_pct.max())

with open(HERE / "numbers.json", "w") as f:
    json.dump(N, f, indent=1, sort_keys=True)
print("wrote numbers.json")
