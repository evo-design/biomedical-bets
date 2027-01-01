"""Developmental atlas (Cardoso-Moreira et al. 2019): CBS and control genes in kidney and liver of six species.

Writes results/atlas_long.tsv (every kidney and liver sample), results/atlas_stage_medians.tsv (median per stage with
plotting position in days after conception), results/atlas_adult.tsv (adult medians and kidney-to-liver ratios) and
results/atlas_pt_scaled.tsv (kidney CBS relative to proximal-tubule markers). Values are the authors' RPKM, without
rescaling between species."""
import numpy as np
import pandas as pd

from common import ADULT, CM_FILES, GENES, IN, PT, RES, SPECIES, check_nonempty, log, pt_scale, stage_days

ORGANS = ("Kidney", "Liver")
rows = []
for sp in SPECIES:
    fn = IN / "cm" / CM_FILES[sp]
    want = {ids[sp]: g for g, ids in GENES.items() if sp in ids}
    found = set()
    with open(fn) as fh:
        header = [h.strip('"') for h in fh.readline().split()]
        for line in fh:
            gid = line.split(" ", 1)[0].strip('"')
            if gid not in want:
                continue
            vals = line.split()[1:]
            if len(vals) != len(header):
                raise SystemExit(f"{fn}: {gid} has {len(vals)} values for {len(header)} columns")
            for h, v in zip(header, vals):
                organ, rest = h.split(".", 1)          # e.g. Kidney.e10.5.1 -> organ, stage e10.5, replicate 1
                stage = rest.rsplit(".", 1)[0]
                if organ in ORGANS:
                    rows.append((sp, want[gid], gid, organ, stage, h, float(v)))
            found.add(gid)
    missing = set(want) - found
    if missing:
        raise SystemExit(f"{sp}: gene identifiers not in the atlas table: {sorted(missing)}")
    log(sp, "genes found", len(found))

cm = pd.DataFrame(rows, columns=["species", "gene", "gene_id", "organ", "stage", "sample", "rpkm"])
cm["days"] = [stage_days(s, t) for s, t in zip(cm.species, cm.stage)]
cm = cm.sort_values(["species", "gene", "organ", "days", "sample"]).reset_index(drop=True)
cm.to_csv(RES / "atlas_long.tsv", sep="\t", index=False, float_format="%.6g")

st = (cm.groupby(["species", "gene", "organ", "stage", "days"], sort=False)["rpkm"]
      .agg(median="median", n="size").reset_index().sort_values(["species", "gene", "organ", "days"]))
st.to_csv(RES / "atlas_stage_medians.tsv", sep="\t", index=False, float_format="%.6g")

ad = []
for sp in SPECIES:
    for g in GENES:
        if sp not in GENES[g]:
            continue
        rec = {"species": sp, "gene": g}
        for organ in ORGANS:
            d = cm[(cm.species == sp) & (cm.gene == g) & (cm.organ == organ) & cm.stage.isin(ADULT[(sp, organ)])]
            check_nonempty(d, f"adult {sp} {g} {organ}")
            rec[f"{organ.lower()}_median"] = float(d.rpkm.median())
            rec[f"{organ.lower()}_n"] = int(len(d))
            rec[f"{organ.lower()}_min"] = float(d.rpkm.min())
            rec[f"{organ.lower()}_max"] = float(d.rpkm.max())
        rec["kidney_over_liver"] = rec["kidney_median"] / rec["liver_median"] if rec["liver_median"] > 0 else np.nan
        ad.append(rec)
ad = pd.DataFrame(ad)
# Human kidney-to-liver ratio with age-matched liver (toddler and school age) as a sensitivity check
hl = cm[(cm.species == "human") & (cm.organ == "Liver") & cm.stage.isin(["toddler", "school"])]
hk = cm[(cm.species == "human") & (cm.organ == "Kidney") & cm.stage.isin(["toddler", "school"])]
agem = (hk.groupby("gene").rpkm.median() / hl.groupby("gene").rpkm.median()).rename("kidney_over_liver_age_matched")
ad = ad.merge(agem, left_on="gene", right_index=True, how="left")
ad.loc[ad.species != "human", "kidney_over_liver_age_matched"] = np.nan
ad.to_csv(RES / "atlas_adult.tsv", sep="\t", index=False, float_format="%.6g")

# Kidney CBS relative to the geometric mean of the proximal-tubule markers, per species (adult medians)
pt = []
for sp in SPECIES:
    k = ad[ad.species == sp].set_index("gene")["kidney_median"]
    scale = pt_scale(k.to_dict())
    pt.append({"dataset": "atlas", "species": sp, "cbs": float(k["CBS"]), "pt_scale": scale,
               "n_markers": int(sum(g in k.index for g in PT)), "cbs_over_pt": float(k["CBS"]) / scale})
pt = pd.DataFrame(pt)
pt.to_csv(RES / "atlas_pt_scaled.tsv", sep="\t", index=False, float_format="%.6g")
log(ad[ad.gene == "CBS"].round(3).to_string())
log(pt.round(4).to_string())
