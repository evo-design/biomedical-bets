"""Summaries and every number shown on the page, from results/ (writes numbers.json and results/summary_*.tsv)."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

A = Path(__file__).resolve().parent
R = A / "results"
MIN_CELLS = 30  # alpha and beta cells a donor or library needs for the per-donor comparison
KV7 = ["KCNQ1", "KCNQ2", "KCNQ3", "KCNQ4", "KCNQ5"]


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, (np.floating, float)):
        x = float(x)
        return int(x) if x.is_integer() and abs(x) < 1e15 else float(f"{x:.8g}")
    return x


def pooled(sub, genes):
    """Cells, counts, detected cells, and pooled CPM of each gene in a per-cell table (upper-case gene keys)."""
    r = dict(cells=len(sub), total=int(sub.total.sum()))
    for g in genes:
        k = g.upper()
        r[k] = int(sub[g].sum())
        r[k + "_det"] = int((sub[g] > 0).sum())
        r[k + "_cpm"] = 1e6 * sub[g].sum() / sub.total.sum()
    return r


def per_donor(df, key, ctcol, alpha, beta, gene, dataset, group):
    """KCNQ2 in alpha and beta cells of each donor or library: pooled CPM and counts per cell."""
    rows = []
    for d, s in df.groupby(key):
        a, b = s[s[ctcol] == alpha], s[s[ctcol] == beta]
        if len(a) == 0 or len(b) == 0:
            continue
        rows.append(dict(dataset=dataset, group=group, donor=d, n_alpha=len(a), n_beta=len(b),
                         alpha_cpm=1e6 * a[gene].sum() / a.total.sum(), beta_cpm=1e6 * b[gene].sum() / b.total.sum(),
                         alpha_cpc=a[gene].sum() / len(a), beta_cpc=b[gene].sum() / len(b)))
    return rows


def tally(rows):
    q = [r for r in rows if r["n_alpha"] >= MIN_CELLS and r["n_beta"] >= MIN_CELLS]
    return dict(qualifying=len(q), beta_gt_alpha_cpm=sum(r["beta_cpm"] > r["alpha_cpm"] for r in q),
                beta_gt_alpha_per_cell=sum(r["beta_cpc"] > r["alpha_cpc"] for r in q),
                alpha_gt_beta_cpm=sum(r["alpha_cpm"] > r["beta_cpm"] for r in q),
                alpha_gt_beta_per_cell=sum(r["alpha_cpc"] > r["beta_cpc"] for r in q))


out = {"min_cells": MIN_CELLS}
donor_rows, pooled_rows = [], []

# ---------------------------------------------------------------- sorted bulk
sb = pd.read_csv(R / "sorted_bulk.tsv", sep="\t")
out["sorted"] = {}
for (ds, ct, g), s in sb.groupby(["dataset", "cell_type", "gene"]):
    out["sorted"].setdefault(ds, {}).setdefault(ct, {})[g] = dict(n=len(s), min=s.value.min(), max=s.value.max(),
                                                                 median=s.value.median())
for ds in ["GSE67543", "GSE80673"]:
    a, b = out["sorted"][ds]["alpha"]["KCNQ2"], out["sorted"][ds]["beta"]["KCNQ2"]
    out["sorted"][ds]["KCNQ2_nonoverlap"] = "beta_gt_alpha" if b["min"] > a["max"] else (
        "alpha_gt_beta" if a["min"] > b["max"] else "overlap")
    out["sorted"][ds]["KCNQ2_beta_over_alpha_median"] = b["median"] / a["median"]
    # retigabine-sensitive subunits (KCNQ2 to KCNQ5) summed per beta-cell sample
    bb = sb[(sb.dataset == ds) & (sb.cell_type == "beta") & sb.gene.isin(KV7[1:])]
    tot = bb.groupby("sample").value.sum()
    out["sorted"][ds]["beta_KCNQ2to5_sum"] = dict(min=tot.min(), max=tot.max(), median=tot.median())
out["sorted"]["human_over_mouse_beta_KCNQ2_median"] = (out["sorted"]["GSE67543"]["beta"]["KCNQ2"]["median"]
                                                       / out["sorted"]["GSE80673"]["beta"]["KCNQ2"]["median"])

# ---------------------------------------------------------------- Baron inDrop (human and mouse)
b = pd.read_csv(R / "baron_bytype.tsv", sep="\t")
out["baron"] = {}
for sp in ["human", "mouse"]:
    s = b[b.species == sp]
    for ct in ["alpha", "beta", "delta"]:
        c = s[s.cell_type == ct]
        r = dict(cells=int(c.cells.sum()), samples=int(c["sample"].nunique()))
        for g in ["KCNQ2", "KCNQ3", "KCNQ4"]:
            if g in c and c[g].notna().all():
                r[g] = int(c[g].sum())
                r[g + "_cpm"] = 1e6 * c[g].sum() / c.total.sum()
        out["baron"].setdefault(sp, {})[ct] = r
        pooled_rows.append(dict(species=sp, dataset="Baron", group="", cell_type=ct, cells=r["cells"],
                                KCNQ2_cpm=r["KCNQ2_cpm"]))
    rows = []
    for smp, ss in s.groupby("sample"):
        a, bb = ss[ss.cell_type == "alpha"].iloc[0], ss[ss.cell_type == "beta"].iloc[0]
        rows.append(dict(dataset="Baron", group=sp, donor=smp, n_alpha=int(a.cells), n_beta=int(bb.cells),
                         alpha_cpm=1e6 * a.KCNQ2 / a.total, beta_cpm=1e6 * bb.KCNQ2 / bb.total,
                         alpha_cpc=a.KCNQ2 / a.cells, beta_cpc=bb.KCNQ2 / bb.cells))
    out["baron"][sp]["donors"] = tally(rows)
    donor_rows += rows
out["baron"]["mouse"]["alpha_cells_by_sample"] = {r.donor: r.n_alpha for r in pd.DataFrame(rows).itertuples()}
out["baron"]["human_over_mouse_beta_KCNQ2_cpm"] = (out["baron"]["human"]["beta"]["KCNQ2_cpm"]
                                                   / out["baron"]["mouse"]["beta"]["KCNQ2_cpm"])

# ---------------------------------------------------------------- HPAP (alpha, beta, and delta cells)
h = pd.read_csv(R / "cxg_hpap_percell.tsv.gz", sep="\t")
ct_name = {"pancreatic A cell": "alpha", "type B pancreatic cell": "beta", "pancreatic D cell": "delta"}
h["ct"] = h.cell_type.map(ct_name)
out["hpap"] = {"cells": len(h), "donors": h.donor_id.nunique()}
for st in ["Control", "AAB", "T1D"]:
    hs = h[h.disease_state == st]
    out["hpap"][st] = {"donors": hs.donor_id.nunique()}
    for ct in ["alpha", "beta", "delta"]:
        r = pooled(hs[hs.ct == ct], KV7 + ["KCNJ11", "ABCC8"])
        r["donors"] = hs[hs.ct == ct].donor_id.nunique()
        out["hpap"][st][ct] = r
        pooled_rows.append(dict(species="human", dataset="HPAP", group=st, cell_type=ct, cells=r["cells"],
                                KCNQ2_cpm=r["KCNQ2_cpm"]))
    rows = per_donor(hs, "donor_id", "ct", "alpha", "beta", "KCNQ2", "HPAP", st)
    out["hpap"][st]["per_donor"] = tally(rows)
    donor_rows += rows
    out["hpap"][st]["beta_over_alpha_cpm"] = out["hpap"][st]["beta"]["KCNQ2_cpm"] / out["hpap"][st]["alpha"]["KCNQ2_cpm"]
hb = out["hpap"]["Control"]["beta"]
out["hpap"]["Control"]["beta_KCNQ2_over_other_kv7"] = hb["KCNQ2_cpm"] / sum(hb[g + "_cpm"] for g in KV7 if g != "KCNQ2")
out["hpap"]["donors_with_beta_gt_alpha_all"] = sum(out["hpap"][st]["per_donor"]["beta_gt_alpha_cpm"]
                                                   for st in ["Control", "AAB", "T1D"])
out["hpap"]["donors_qualifying_all"] = sum(out["hpap"][st]["per_donor"]["qualifying"] for st in ["Control", "AAB", "T1D"])
out["human_donors"] = dict(beta_gt_alpha=out["hpap"]["donors_with_beta_gt_alpha_all"] + out["baron"]["human"]["donors"]["beta_gt_alpha_cpm"],
                           qualifying=out["hpap"]["donors_qualifying_all"] + out["baron"]["human"]["donors"]["qualifying"])

# ---------------------------------------------------------------- 48-donor atlas, beta cells
t = pd.read_csv(R / "cxg_t2d48_percell.tsv.gz", sep="\t")
lab = {"normal": "normal", "prediabetes syndrome": "prediabetes", "type 2 diabetes mellitus": "t2d"}
out["t2d48"] = {"cells": len(t), "donors": t.donor_id.nunique()}
t2rows = []
for dz, key in lab.items():
    s = t[t.disease == dz]
    r = pooled(s, KV7 + ["KCNJ11", "ABCC8"])
    r["donors"] = s.donor_id.nunique()
    per = s.groupby("donor_id").apply(lambda x: pd.Series({g + "_cpm": 1e6 * x[g].sum() / x.total.sum() for g in KV7}
                                                          | {"cells": len(x)}), include_groups=False)
    r["donor_KCNQ2_cpm"] = dict(min=per.KCNQ2_cpm.min(), median=per.KCNQ2_cpm.median(), max=per.KCNQ2_cpm.max())
    r["donors_with_KCNQ2"] = int((per.KCNQ2_cpm > 0).sum())
    out["t2d48"][key] = r
    per = per.reset_index().assign(disease=key)
    t2rows.append(per)
    pooled_rows.append(dict(species="human", dataset="48-donor atlas", group=key, cell_type="beta", cells=r["cells"],
                            KCNQ2_cpm=r["KCNQ2_cpm"]))
t2 = pd.concat(t2rows).sort_values(["disease", "donor_id"])
t2.to_csv(R / "summary_t2d48_donors.tsv", sep="\t", index=False)
out["t2d48"]["donors_with_KCNQ2_all"] = int((t2.KCNQ2_cpm > 0).sum())
out["t2d48"]["KCNQ3_cpm_range"] = dict(min=min(out["t2d48"][k]["KCNQ3_cpm"] for k in lab.values()),
                                       max=max(out["t2d48"][k]["KCNQ3_cpm"] for k in lab.values()))
out["t2d48"]["KCNQ2_over_KCNQ3_t2d"] = out["t2d48"]["t2d"]["KCNQ2_cpm"] / out["t2d48"]["t2d"]["KCNQ3_cpm"]

# ---------------------------------------------------------------- mouse islet atlas
m = pd.read_csv(R / "cxg_mouse_atlas_percell.tsv.gz", sep="\t")
m["ct"] = m.cell_type_reannotatedIntegrated
out["mouse_atlas"] = {"libraries": m["dataset__design__sample"].nunique(), "cells": len(m)}
for ct in ["alpha", "beta", "delta"]:
    out["mouse_atlas"][ct] = pooled(m[m.ct == ct], ["Kcnq1", "Kcnq2", "Kcnq3", "Kcnq4", "Kcnq5", "Kcnj11", "Abcc8"])
    pooled_rows.append(dict(species="mouse", dataset="Mouse islet atlas", group="", cell_type=ct,
                            cells=out["mouse_atlas"][ct]["cells"], KCNQ2_cpm=out["mouse_atlas"][ct]["KCNQ2_cpm"]))
rows = per_donor(m, "dataset__design__sample", "ct", "alpha", "beta", "Kcnq2", "Mouse islet atlas", "mouse")
out["mouse_atlas"]["per_library"] = tally(rows)
donor_rows += rows
out["mouse_atlas"]["alpha_over_beta_cpm"] = out["mouse_atlas"]["alpha"]["KCNQ2_cpm"] / out["mouse_atlas"]["beta"]["KCNQ2_cpm"]

dr = pd.DataFrame(donor_rows)
dr["qualifies"] = (dr.n_alpha >= MIN_CELLS) & (dr.n_beta >= MIN_CELLS)
dr["log2_beta_over_alpha"] = np.log2((dr.beta_cpm + 1) / (dr.alpha_cpm + 1))
dr.sort_values(["dataset", "group", "donor"]).to_csv(R / "summary_donors.tsv", sep="\t", index=False)
pd.DataFrame(pooled_rows).to_csv(R / "summary_pooled.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- ortholog background in the sorted cells
o = pd.read_csv(R / "sorted_orthologs.tsv.gz", sep="\t")
e = o[o.expressed]
rev1 = e[e.h_beta_gt_alpha & e.m_alpha_gt_beta].sort_values(["human_log2_beta_over_alpha", "human"], ascending=[False, True])
rev2 = e[e.h_alpha_gt_beta & e.m_beta_gt_alpha]
both = e[(e.h_beta_gt_alpha | e.h_alpha_gt_beta) & (e.m_alpha_gt_beta | e.m_beta_gt_alpha)]
conc = e[(e.h_beta_gt_alpha & e.m_beta_gt_alpha) | (e.h_alpha_gt_beta & e.m_alpha_gt_beta)]
out["background"] = dict(orthologs_tested=len(o), expressed=len(e), human_beta_gt_alpha=int(e.h_beta_gt_alpha.sum()),
                         reversed_human_beta_mouse_alpha=len(rev1), reversed_human_alpha_mouse_beta=len(rev2),
                         separated_both=len(both), concordant=len(conc), reversed_total=len(rev1) + len(rev2), reversed_share=(len(rev1) + len(rev2)) / len(both),
                         KCNQ2_reversed=bool((rev1.human == "KCNQ2").any()),
                         KCNQ2_rank_among_reversed=int(np.flatnonzero(rev1.human.to_numpy() == "KCNQ2")[0]) + 1,
                         reversed_share_of_expressed=len(rev1) / len(e))
rev1[["human", "mouse", "h_alpha_max", "h_beta_min", "m_alpha_min", "m_beta_max", "human_log2_beta_over_alpha",
      "mouse_log2_beta_over_alpha"]].to_csv(R / "summary_reversed_genes.tsv", sep="\t", index=False)

# ---------------------------------------------------------------- clinical documents
d = pd.read_csv(R / "document_terms.tsv", sep="\t")
g = d[~d.term.str.contains("control")]
out["documents"] = {name: dict(glucose_term_hits=int(s.hits.sum())) for name, s in g.groupby("document")}
out["documents"]["all_glucose_term_hits"] = int(g.hits.sum())
out["documents"]["documents"] = int(d.document.nunique())

(A / "numbers.json").write_text(json.dumps(clean(out), indent=1, sort_keys=True) + "\n")
print(json.dumps(clean(out), indent=1, sort_keys=True)[:6000])
