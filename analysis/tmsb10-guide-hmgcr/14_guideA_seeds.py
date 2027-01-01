"""Other promoters seeded by TMSB10 guide A: every MANE Select gene where guide A has a
PAM-proximal seed of 11 nt or more with an NGG PAM within 1 kb of the TSS (05_seed_scan_all.py), and the value of
that gene under the TMSB10 label in each dataset (02_pie.py, 04_gwps_site.py, 08_xaira_test.py).
Also: for the other K562 genome-wide pairs that seed the HMGCR +107 site, their best seed at the CSDE1 promoter and
the CSDE1 value under them.
Outputs: results/guideA_seeds.tsv, results/csde1_site_pairs.tsv, results/hartman_check.tsv (whether the published
seed off-target tables list TMSB10 -> HMGCR)
"""
import sys
from pathlib import Path

import pandas as pd

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
from paths import DATA  # noqa: E402

RES = A / "results"
WORK = DATA / "tmsb10-guide-hmgcr" / "work"
rep = pd.read_csv(DATA / "tmsb10-guide-hmgcr" / "dl" / "lib" / "sgrna_replogle.csv")
pair = rep[rep.gene == "TMSB10"]["unique sgRNA pair ID"].iloc[0]
SITE = ["TLK1", "AAR2", "TMEM129", "KIAA2013"]
site_pairs = dict(zip(rep[rep.gene.isin(SITE)]["unique sgRNA pair ID"], rep[rep.gene.isin(SITE)].gene))
assert len(site_pairs) == len(SITE), site_pairs
parts, cparts = [], []
for ch in pd.read_csv(WORK / "seed_hits_all.tsv.gz", sep="\t", chunksize=2_000_000):
    parts.append(ch[(ch.library == "K562") & (ch.pert == pair)])
    cparts.append(ch[(ch.library == "K562") & ch.pert.isin(list(site_pairs) + [pair]) & (ch.gene == "CSDE1")])
h = pd.concat(parts)
c = pd.concat(cparts)
c = c[c.rel.abs() <= 1000].sort_values(["seed_len", "mm_20"], ascending=[False, True]).drop_duplicates("pert")
gw0 = pd.read_csv(RES / "gwps_site_summary.tsv", sep="\t").set_index("key").value
crow = []
for pid, gene in list(site_pairs.items()) + [(pair, "TMSB10")]:
    m = c[c.pert == pid]
    d = dict(pair_gene=gene, pair=pid)
    if len(m):
        d.update(guide=m.guide.iloc[0], seed_len=int(m.seed_len.iloc[0]), mm_20=int(m.mm_20.iloc[0]), PAM=m.PAM.iloc[0],
                 rel=int(m.rel.iloc[0]))
    d["gw_csde1"] = gw0.get(f"{gene}:CSDE1")
    d["gw_csde1_pct"] = gw0.get(f"{gene}:CSDE1_pct")
    crow.append(d)
pd.DataFrame(crow).to_csv(RES / "csde1_site_pairs.tsv", sep="\t", index=False, float_format="%.6g")
print(pd.DataFrame(crow).to_string(), flush=True)
h = h[(h.seed_len >= 11) & (h.PAM.str[1:] == "GG") & (h.rel.abs() <= 1000)].sort_values(["guide", "seed_len", "gene"],
                                                                                         ascending=[True, False, True])
print(h[["guide", "gene", "seed_len", "mm_20", "PAM", "rel"]].to_string(), flush=True)
pie = pd.read_csv(RES / "pie_focus.tsv", sep="\t")
pie = pie[pie.target == "TMSB10"].set_index(["dataset", "feature"])
gw = pd.read_csv(RES / "gwps_site_summary.tsv", sep="\t").set_index("key").value
xa = pd.read_csv(RES / "xaira_focus.tsv", sep="\t")
xa = xa[xa.gene_target == "TMSB10"].set_index("feature")
rows = []
for r in h.itertuples():
    d = dict(guide=r.guide, gene=r.gene, seed_len=r.seed_len, mm_20=r.mm_20, PAM=r.PAM, rel=r.rel)
    for ds in ["H1", "K562 essential", "RPE1", "HepG2"]:
        if (ds, r.gene) in pie.index:
            d[f"{ds}:log2fc"] = pie.loc[(ds, r.gene), "log2fc"]
            d[f"{ds}:percentile"] = pie.loc[(ds, r.gene), "percentile"]
    if f"TMSB10:{r.gene}" in gw.index:
        d["K562 genome-wide:log2"] = gw[f"TMSB10:{r.gene}"]
        d["K562 genome-wide:percentile"] = gw.get(f"TMSB10:{r.gene}_pct")
    if r.gene in xa.index:
        d["HCT116:log2"] = xa.loc[r.gene, "log2_obs_exp"]
        d["HCT116:percentile"] = xa.loc[r.gene, "percentile_all"]
    rows.append(d)
R = pd.DataFrame(rows)
R.to_csv(RES / "guideA_seeds.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 250)
print(R.to_string())

# Does the published seed off-target pipeline list TMSB10 -> HMGCR? (candidate tables of the K562 genome-wide, HCT116,
# CD4 T-cell and VIPerturb-seq K562 screens, and the K562 seed-hit table)
H = DATA / "tmsb10-guide-hmgcr" / "dl" / "hartman"
chk = []
for name in ["replogle_k562_2kb_filt_no_lfc_cutoff_off_target_candidates.csv.gz",
             "xaira_hct116_2kb_filt_no_lfc_cutoff_off_target_candidates.csv.gz",
             "zhu_cd4t_d1_8hr_2kb_filt_no_lfc_cutoff_off_target_candidates.csv.gz",
             "bradu_k562_2kb_filt_no_lfc_cutoff_off_target_candidates.csv.gz"]:
    t = pd.read_csv(H / name, usecols=["gene", "guide_id", "offtarget_gene"])
    tm = t[t.gene == "TMSB10"]
    chk.append(dict(table=name, rows=len(t), tmsb10_rows=len(tm), tmsb10_to_hmgcr=int((tm.offtarget_gene == "HMGCR").sum()),
                    any_to_hmgcr=int((t.offtarget_gene == "HMGCR").sum())))
sh = pd.read_csv(H / "K562_seed_hits.tsv", sep="\t")   # gene = matched (off-target) gene; guide = "<target> g<n>"
sh_target = sh.guide.astype(str).str.split().str[0]
chk.append(dict(table="K562_seed_hits.tsv", rows=len(sh), tmsb10_rows=int((sh_target == "TMSB10").sum()),
                tmsb10_to_hmgcr=int(((sh_target == "TMSB10") & (sh.gene == "HMGCR")).sum()),
                any_to_hmgcr=int((sh.gene == "HMGCR").sum())))
pd.DataFrame(chk).to_csv(RES / "hartman_check.tsv", sep="\t", index=False)
print(pd.DataFrame(chk).to_string())
