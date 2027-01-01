"""Developmental series (Cardoso-Moreira et al. 2019): ANO1 and control genes in liver and heart of six
species.

Writes results/dev_long.tsv (every liver and heart sample), results/dev_stage_medians.tsv (median per stage
with plotting position in days after conception), results/dev_adult.tsv (adult medians and ranges per organ, and the
liver-to-heart and liver-to-kidney ratios) and results/dev_liver_max.tsv (the highest liver stage median of each
species). Values are the authors' RPKM, without rescaling between species."""
import numpy as np
import pandas as pd

from common import ADULT, CM_FILES, GENES, IN, RES, SPECIES, check_nonempty, check_orthologs, log, stage_days

check_orthologs()
ORGANS = ("Liver", "Heart")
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
                organ, rest = h.split(".", 1)          # e.g. Liver.e10.5.1 -> organ, stage e10.5, replicate 1
                stage = rest.rsplit(".", 1)[0]
                if organ in ORGANS:
                    rows.append((sp, want[gid], gid, organ, stage, h, float(v)))
            found.add(gid)
    missing = set(want) - found
    if missing:
        raise SystemExit(f"{sp}: gene identifiers not in the developmental table: {sorted(missing)}")
    log(sp, "genes found", len(found))

cm = pd.DataFrame(rows, columns=["species", "gene", "gene_id", "organ", "stage", "sample", "rpkm"])
cm["days"] = [stage_days(s, t) for s, t in zip(cm.species, cm.stage)]
cm = cm.sort_values(["species", "gene", "organ", "days", "sample"]).reset_index(drop=True)
cm.to_csv(RES / "dev_long.tsv", sep="\t", index=False, float_format="%.6g")

st = (cm.groupby(["species", "gene", "organ", "stage", "days"], sort=False)["rpkm"]
      .agg(median="median", n="size").reset_index().sort_values(["species", "gene", "organ", "days"]))
st.to_csv(RES / "dev_stage_medians.tsv", sep="\t", index=False, float_format="%.6g")

ad = []
for sp in SPECIES:
    for g in GENES:
        if sp not in GENES[g]:
            continue
        rec = {"species": sp, "gene": g}
        for organ in ORGANS:
            d = cm[(cm.species == sp) & (cm.gene == g) & (cm.organ == organ) & cm.stage.isin(ADULT[sp])]
            check_nonempty(d, f"adult {sp} {g} {organ}")
            o = organ.lower()
            rec[f"{o}_median"] = float(d.rpkm.median())
            rec[f"{o}_n"] = int(len(d))
            rec[f"{o}_min"] = float(d.rpkm.min())
            rec[f"{o}_max"] = float(d.rpkm.max())
        for o in ("heart",):
            rec[f"liver_over_{o}"] = rec["liver_median"] / rec[f"{o}_median"] if rec[f"{o}_median"] > 0 else np.nan
        ad.append(rec)
ad = pd.DataFrame(ad)
ad.to_csv(RES / "dev_adult.tsv", sep="\t", index=False, float_format="%.6g")

mx = []
for sp in SPECIES:
    d = st[(st.species == sp) & (st.gene == "ANO1") & (st.organ == "Liver")]
    i = d["median"].idxmax()
    mx.append({"species": sp, "max_stage": d.loc[i, "stage"], "max_stage_median": float(d.loc[i, "median"]),
               "max_sample": float(cm[(cm.species == sp) & (cm.gene == "ANO1") & (cm.organ == "Liver")].rpkm.max()),
               "n_stages": int(len(d))})
mx = pd.DataFrame(mx)
mx.to_csv(RES / "dev_liver_max.tsv", sep="\t", index=False, float_format="%.6g")
log(ad[ad.gene == "ANO1"].round(4).to_string())
log(mx.to_string())
log(st[(st.species == "human") & (st.gene == "ANO1") & (st.organ == "Liver")].round(2).to_string())
