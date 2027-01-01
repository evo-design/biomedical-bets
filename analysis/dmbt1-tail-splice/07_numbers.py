"""Collect every number shown on the page into numbers.json (rounding done here)."""
import json

import numpy as np
import pandas as pd
from scipy import stats

from common import A, LABEL, RES

cen = pd.read_csv(RES / "census_summary.tsv", sep="\t")


def row(comp, subset, thr):
    r = cen[(cen.compilation == comp) & (cen.subset == subset) & (cen.min_incoming == thr)]
    assert len(r) == 1, (comp, subset, thr)
    return r.iloc[0]


def upper95(k, n):
    """Upper end of the exact (Clopper-Pearson) two-sided 95% interval for k tail reads among n incoming reads.

    None when there are no incoming reads or when tail reads outnumber incoming reads (mouse; the two junctions are
    counted on different reads, so the ratio is not a binomial share there and no interval is drawn).
    """
    return float(stats.beta.ppf(0.975, k + 1, n - k)) if 0 < n and k <= n else None


N = {"census": {}}
for comp in LABEL:
    q = row(comp, "intestinal", 100)
    a = row(comp, "all", 0)
    a100 = row(comp, "all", 100)
    N["census"][comp] = dict(
        label=LABEL[comp], intestinal_runs=int(q.runs), intestinal_studies=int(q.studies),
        intestinal_incoming=int(q.incoming), intestinal_tail=int(q["tail"]), intestinal_runs_with_tail=int(q.runs_with_tail),
        intestinal_runs_f_ge_0p10=int(q.runs_f_ge_0p10), intestinal_pooled_f=float(q.pooled_f),
        intestinal_upper95=upper95(int(q["tail"]), int(q.incoming)),
        all_runs=int(a.runs), all_incoming=int(a.incoming), all_tail=int(a["tail"]),
        all_runs_with_tail=int(a.runs_with_tail), all_runs_ge100=int(a100.runs),
        all_runs_ge100_with_tail=int(a100.runs_with_tail), all_runs_ge100_f_ge_0p10=int(a100.runs_f_ge_0p10))
c = N["census"]
human = [k for k in LABEL if k != "srav1m"]
N["human_runs_f_ge_0p10_any_tissue"] = int(sum(c[k]["all_runs_ge100_f_ge_0p10"] for k in human))
N["sra_intestinal_incoming_per_tail_million"] = round(c["srav3h"]["intestinal_incoming"] / max(1, c["srav3h"]["intestinal_tail"]) / 1e6, 2)
N["sra_intestinal_runs_approx"] = int(round(c["srav3h"]["intestinal_runs"], -2))
N["sra_intestinal_pooled_f_e7"] = round(c["srav3h"]["intestinal_pooled_f"] * 1e7, 1)
N["sra_all_incoming_per_tail_million"] = round(c["srav3h"]["all_incoming"] / max(1, c["srav3h"]["all_tail"]) / 1e6, 2)
N["gtex_tcga_tail"] = c["gtexv2"]["all_tail"] + c["tcgav2"]["all_tail"]
N["gtex_tcga_incoming"] = c["gtexv2"]["all_incoming"] + c["tcgav2"]["all_incoming"]
N["rail_intestinal_runs"] = sum(c[k]["intestinal_runs"] for k in ("srav2", "gtex", "tcga"))
N["rail_intestinal_incoming"] = sum(c[k]["intestinal_incoming"] for k in ("srav2", "gtex", "tcga"))
N["rail_intestinal_tail"] = sum(c[k]["intestinal_tail"] for k in ("srav2", "gtex", "tcga"))
m = c["srav1m"]
N["mouse_intestinal_pooled_f"] = round(m["intestinal_pooled_f"], 2)
N["mouse_intestinal_pct_runs_with_tail"] = round(100 * m["intestinal_runs_with_tail"] / m["intestinal_runs"], 2)
N["mouse_intestinal_pct_runs_f_ge_0p10"] = round(100 * m["intestinal_runs_f_ge_0p10"] / m["intestinal_runs"], 1)
runs_m = pd.read_csv(RES / "runs_srav1m.tsv.gz", sep="\t")
mi = runs_m[runs_m.intestinal & (runs_m.incoming >= 100)]
N["mouse_intestinal_median_f"] = round(float(mi.f.median()), 2)
tr = pd.read_csv(RES / "srav3h_tail_runs.tsv", sep="\t")
N["sra_tail_run"] = dict(run=tr.run_acc.iloc[0], study=tr.study_acc.iloc[0], incoming=int(tr.incoming.iloc[0]),
                         tail=int(tr["tail"].iloc[0]))
key = pd.read_csv(RES / "key_junctions.tsv", sep="\t")
don = pd.read_csv(RES / "donor_usage.tsv", sep="\t")
d3 = don[don.compilation == "srav3h"]
N["sra_donor_reads_any_acceptor"] = int(d3.reads.sum())
N["sra_donor_top_partner_reads"] = int(d3.reads.iloc[0])
N["sra_donor_top_partner_intron_nt"] = int(d3.end.iloc[0] - d3.start.iloc[0] + 1)
N["sra_donor_pct_of_incoming"] = round(100 * N["sra_donor_reads_any_acceptor"] / c["srav3h"]["all_incoming"], 3)
N["mouse_donor_reads_any_acceptor"] = int(don[don.compilation == "srav1m"].reads.sum())

lr = pd.read_csv(RES / "long_reads.tsv", sep="\t")
cols = ["exon_reads", "read_through", "ends_near_donor", "other_donor_splice", "alt_exon_join", "tail_join"]
g = lr.groupby("group")[cols].sum()
h = lr[lr.species == "human"][cols].sum()
N["long_reads"] = {k: {c2: int(v) for c2, v in g.loc[k].items()} for k in g.index}
N["lr_human_experiments"] = int(lr[lr.species == "human"].experiment.nunique())
N["lr_human_files"] = int((lr.species == "human").sum())
N["lr_human_experiments_with_exon_reads"] = int(lr[(lr.species == "human") & (lr.exon_reads > 0)].experiment.nunique())
N["lr_human_exon_reads"] = int(h.exon_reads)
N["lr_human_read_through"] = int(h.read_through)
N["lr_human_read_through_pct"] = round(100 * h.read_through / h.exon_reads, 1)
N["lr_human_other_donor"] = int(h.other_donor_splice)
N["lr_human_tail"] = int(h.tail_join)
N["lr_human_upper95_pct"] = round(100 * upper95(0, int(h.exon_reads)), 3)
N["lr_adult_exon_reads"] = int(g.loc["adult colon", "exon_reads"])
assert int(g.loc["adult colon", "tail_join"]) == 0
N["lr_adult_upper95_pct"] = round(100 * upper95(0, N["lr_adult_exon_reads"]), 1)   # adult colon reads alone
N["lr_fetal_exon_reads"] = int(g.loc["fetal large intestine", "exon_reads"] + g.loc["fetal small intestine", "exon_reads"])
N["lr_adult_experiments"] = int(lr[lr.group == "adult colon"].experiment.nunique())
N["lr_fetal_experiments"] = int(lr[lr.group.str.startswith("fetal")].experiment.nunique())
N["lr_fetal_experiments_with_exon_reads"] = int(lr[lr.group.str.startswith("fetal") & (lr.exon_reads > 0)].experiment.nunique())
mm = g.loc["mouse cecum"]
N["lr_mouse_exon_reads"] = int(mm.exon_reads)
N["lr_mouse_tail"] = int(mm.tail_join)
N["lr_mouse_tail_pct"] = round(100 * mm.tail_join / mm.exon_reads, 1)
N["lr_mouse_alt"] = int(mm.alt_exon_join)

fr = pd.read_csv(RES / "frame_human_mouse.tsv", sep="\t").set_index("species")
N["frame"] = {s: dict(exon_len=int(fr.loc[s, "exon_len"]), phase=int(fr.loc[s, "phase_at_donor"]),
                      join_aa=int(fr.loc[s, "join_aa"]), join_peptide=fr.loc[s, "join_peptide"]) for s in fr.index}
sp = pd.read_csv(RES / "frame_species.tsv", sep="\t").set_index("species")
N["species"] = {s: dict(phase=None if pd.isna(r.phase_at_donor) else int(r.phase_at_donor),
                        aa_after_join=None if pd.isna(r.get("aa_after_join")) else int(r.aa_after_join),
                        maxkd=None if pd.isna(r.get("maxKD19_after_join")) else round(float(r.maxKD19_after_join), 2),
                        tail_open_aa_mouse_frame=None if pd.isna(r.get("tail_open_aa_mouse_frame")) else int(r.tail_open_aa_mouse_frame),
                        maxkd_tail_mouse_frame=None if pd.isna(r.get("maxKD19_tail_mouse_frame")) else round(float(r.maxKD19_tail_mouse_frame), 2),
                        note=None if pd.isna(r.get("note")) else r.note)
                for s, r in sp.iterrows()}
N["species_n"] = int(len(sp))
tm = sp[(sp.aa_after_join >= 40) & (sp.maxKD19_after_join >= 1.6)]
N["species_inframe_tm_n"] = int(len(tm))
N["species_inframe_tm"] = sorted(tm.index)
sh = sp[sp.aa_after_join == 5]
N["species_shifted_n"] = int(len(sh))
N["species_shifted"] = sorted(sh.index)
N["human_tail_mouse_frame_aa"] = int(sp.loc["homo_sapiens", "tail_open_aa_mouse_frame"])
N["human_tail_mouse_frame_maxkd"] = round(float(sp.loc["homo_sapiens", "maxKD19_tail_mouse_frame"]), 2)
N["mouse_tail_maxkd"] = round(float(sp.loc["mus_musculus", "maxKD19_after_join"]), 2)
N["inframe_tm_maxkd_min"] = round(float(tm.maxKD19_after_join.min()), 2)
N["inframe_tm_maxkd_max"] = round(float(tm.maxKD19_after_join.max()), 2)

pep = pd.read_csv(RES / "peptides_summary.tsv", sep="\t").set_index("acc")
N["peptides"] = dict(human_within_last_60=int(pep.loc["Q9UGM3", "within_last_60"]),
                     human_ending_at_c_terminus=int(pep.loc["Q9UGM3", "ending_at_c_terminus"]),
                     human_length=int(pep.loc["Q9UGM3", "length"]),
                     mouse_spanning_join=int(pep.loc["Q60997", "spanning_tail_join"]),
                     human_c29_mass=float(pep.loc["Q9UGM3", "c_terminal_29mer_avg_mass"]))
peps = pd.read_csv(RES / "peptides.tsv", sep="\t")
hp = peps[(peps.acc == "Q9UGM3") & peps.ends_at_c_terminus]
N["peptides"]["human_c_term_max_observations"] = int(hp.peptideatlas_observations.max())


def clean(x):
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, list):
        return [clean(v) for v in x]
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating,)):
        return float(x)
    return x


(A / "numbers.json").write_text(json.dumps(clean(N), indent=1, sort_keys=True) + "\n")
print(json.dumps({k: v for k, v in N.items() if k not in ("census", "species", "long_reads")}, indent=1, default=str))
