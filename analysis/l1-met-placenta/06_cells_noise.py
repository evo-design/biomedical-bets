#!/usr/bin/env python3
"""Placental cell types (pooled reads per group) and the intronic-noise comparison.

1. For every labelled group and compartment (placenta_runs.tsv), J1 and host (H23) reads are summed over runs. The
   pooled share is J1 / (J1 + H23). For a group to count as negative, it must have enough pooled host reads that a
   junction spliced at the tumour share would be expected to give many reads: expected = H23 * s_T / (1 - s_T), with
   the Poisson probability of the observed count or fewer.
2. Noise set: every other unannotated + strand junction with both ends inside MET intron 2. Among the well-covered
   placental tissue runs, each junction's prevalence (>= 2 reads) is compared with J1's; J1's rank is reported.
   The same is done for TCGA tumours and GTEx samples (well covered). Junctions that start at an L1-MET donor
   (116724165, 116724250) or at the L1-MET exon 2 donor (116724848) are alternative L1-MET isoforms; the summary is
   also given without them.
Outputs: results/placenta_cell_groups.tsv, results/intron2_noise.tsv, results/numbers_cells_noise.json."""
import json
import numpy as np
import pandas as pd
from scipy.stats import poisson
from common import BIG, RES, MIN_READS

L1MET_DONORS = {116724165, 116724250, 116724848}
N = {}
pw = json.load(open(RES / "numbers_power.json"))
s_T, R90 = pw["s_T"], pw["R90_host_reads"]
ms = pd.read_csv(BIG / "met_samples.tsv.gz", sep="\t")
pr = pd.read_csv(RES / "placenta_runs.tsv", sep="\t")
d = pr.merge(ms[ms.comp == "srav3h"], on="rail_id", how="left")
for c in ["J1", "H23", "J2"]:
    d[c] = d[c].fillna(0).astype(int)

rows = []
for (grp, comp), x in d.groupby(["group", "compartment"]):
    j, h = int(x.J1.sum()), int(x.H23.sum())
    exp = h * s_T / (1 - s_T)
    rows.append({"group": grp, "compartment": comp, "studies": x.study.nunique(), "runs": len(x),
                 "runs_wp": int((x.H23 >= R90).sum()), "runs_pos": int((x.J1 >= MIN_READS).sum()),
                 "J1_reads": j, "H23_reads": h, "pooled_share": j / (j + h) if j + h else np.nan,
                 "expected_J1_at_tumour_share": exp, "p_obs_or_fewer": float(poisson.cdf(j, exp)) if h else np.nan})
cg = pd.DataFrame(rows).sort_values(["group", "compartment"])
cg.to_csv(RES / "placenta_cell_groups.tsv", sep="\t", index=False, float_format="%.6g")


def pool(mask):
    x = d[mask]
    j, h = int(x.J1.sum()), int(x.H23.sum())
    return {"runs": len(x), "studies": int(x.study.nunique()), "J1": j, "H23": h,
            "share": round(j / (j + h), 4) if j + h else None,
            "expected_J1": round(h * s_T / (1 - s_T), 1),
            "p_obs_or_fewer": float(f"{poisson.cdf(j, h * s_T / (1 - s_T)):.3g}") if h else None,
            "runs_pos": int((x.J1 >= MIN_READS).sum())}


N["pool_primary_trophoblast"] = pool(d.group == "primary_trophoblast")
N["pool_tsc_hesc_trophoblast"] = pool(d.group == "trophoblast_stem_or_hesc")
N["pool_decidua_tissue"] = pool((d.group == "tissue") & (d.compartment == "decidua"))
N["pool_decidua_explant"] = pool((d.group == "explant") & (d.compartment == "decidua"))
N["pool_maternal_endometrial_stroma"] = pool(d.group == "maternal_endometrial_stroma")
N["pool_maternal_decidual_immune"] = pool(d.group == "maternal_decidual_immune")
N["pool_maternal_all"] = pool(d.group.isin(["maternal_endometrial_stroma", "maternal_decidual_immune"]) |
                              (d.compartment == "decidua"))
N["pool_villi_tissue"] = pool((d.group == "tissue") & (d.compartment == "villi"))
N["pool_immortalised_trophoblast"] = pool(d.group == "immortalised_trophoblast")
N["pool_choriocarcinoma"] = pool(d.group == "choriocarcinoma")
N["pool_amnion_epithelial_cultured"] = pool(d.compartment.str.contains("amnion epithelial|placental epithelial",
                                                                       regex=True))

# Noise junctions in MET intron 2
nz = pd.read_csv(BIG / "intron2_noise_samples.tsv.gz", sep="\t")
mt = pd.read_csv(BIG / "meta_tcga.tsv.gz", sep="\t")
mg = pd.read_csv(BIG / "meta_gtex.tsv.gz", sep="\t")
mg = mg[mg.tissue != "Cells - Leukemia cell line (CML)"]


def pool_ref(comp, ids):
    """Pooled J1 / (J1 + H23) over a set of TCGA or GTEx samples (reference for the placental pools)."""
    x = ms[(ms.comp == comp) & ms.rail_id.isin(ids)]
    j, h = int(x.J1.sum()), int(x.H23.sum())
    return {"samples": len(ids), "J1": j, "H23": h, "share": round(j / (j + h), 4) if j + h else None}


N["pool_tcga_tumour_all"] = pool_ref("tcgav2", set(mt[mt.tissue_class == "tumour"].rail_id))
for proj in ["ESCA", "LUSC", "HNSC", "STAD", "LUAD"]:
    N[f"pool_tcga_{proj}"] = pool_ref("tcgav2", set(mt[(mt.tissue_class == "tumour") & (mt.project == proj)].rail_id))
N["pool_gtex_all"] = pool_ref("gtexv2", set(mg.rail_id))
sets = {
    "placenta_tissue": ("srav3h", set(d[(d.group == "tissue") & (d.H23 >= R90)].rail_id)),
    "tcga_tumour": ("tcgav2", set(ms[(ms.comp == "tcgav2") & (ms.H23 >= R90)].rail_id) &
                    set(mt[mt.tissue_class == "tumour"].rail_id)),
    "gtex": ("gtexv2", set(ms[(ms.comp == "gtexv2") & (ms.H23 >= R90)].rail_id) & set(mg.rail_id)),
}
rows = []
for lab, (comp, ids) in sets.items():
    n = len(ids)
    x = nz[(nz.comp == comp) & nz.rail_id.isin(ids) & (nz.reads >= MIN_READS)]
    prev = x.groupby(["start", "end"]).rail_id.nunique() / n
    allj = nz[nz.comp == comp].groupby(["start", "end"]).size().index
    prev = prev.reindex(allj, fill_value=0.0)
    j1 = ms[(ms.comp == comp) & ms.rail_id.isin(ids)]
    j1prev = float((j1.J1 >= MIN_READS).sum() / n)
    for (st, en), p in prev.items():
        rows.append({"set": lab, "start": st, "end": en, "length": en - st + 1, "prev": p,
                     "l1met_isoform": st in L1MET_DONORS})
    fam = np.array([st in L1MET_DONORS for st, _ in prev.index])
    other = prev[~fam]
    N[f"noise_{lab}"] = {"n_runs": n, "n_noise_junctions": int(len(prev)), "J1_prev_pct": round(100 * j1prev, 1),
                         "max_noise_prev_pct": round(100 * float(prev.max()), 1) if len(prev) else 0.0,
                         "noise_p95_pct": round(100 * float(np.percentile(prev, 95)), 1) if len(prev) else 0.0,
                         "n_noise_ge_J1": int((prev >= j1prev).sum()),
                         "n_l1met_isoform_junctions": int(fam.sum()),
                         "max_non_isoform_prev_pct": round(100 * float(other.max()), 1) if len(other) else 0.0}
pd.DataFrame(rows).sort_values(["set", "prev"], ascending=[True, False]).to_csv(
    RES / "intron2_noise.tsv", sep="\t", index=False, float_format="%.6g")
json.dump(N, open(RES / "numbers_cells_noise.json", "w"), indent=1)
print(cg.to_string(index=False))
print(json.dumps(N, indent=1))
