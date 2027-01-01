"""Adult heart ART1 across 27 mammals and human heart ART1 by stage and region, from Bgee 16.0 processed RNA-seq.

Per library, ART1 TPM is summed over all ART1 ortholog IDs of the species. A species' adult heart value is the median,
over experiments, of each experiment's median adult heart library; the heart-to-skeletal-muscle ratio is the median,
over experiments with both tissues, of the ratio of the two medians. Adult means a stage named adult, post-juvenile,
fully formed, aged, or mature, or an age at or above a species' age of maturity; a species with no adult heart library
falls back to libraries of unspecified stage (flagged). Classes: high >= 10 TPM, intermediate 2 to 10, low < 2."""
import glob
import re

import numpy as np
import pandas as pd

from common import GROUP, IN, LABEL, RES, SPECIES, log

MAT_Y = {"Homo_sapiens": 18, "Pan_troglodytes": 10, "Pan_paniscus": 10, "Gorilla_gorilla": 10, "Macaca_mulatta": 4,
         "Macaca_fascicularis": 4, "Macaca_nemestrina": 4, "Papio_anubis": 5, "Cercocebus_atys": 5, "Chlorocebus_sabaeus": 4,
         "Callithrix_jacchus": 1.5, "Microcebus_murinus": 1, "Bos_taurus": 2, "Ovis_aries": 1, "Capra_hircus": 1,
         "Canis_lupus_familiaris": 1, "Felis_catus": 1, "Equus_caballus": 3, "Sus_scrofa": 0.5, "Manis_javanica": 2,
         "Mus_musculus": 2 / 12, "Rattus_norvegicus": 2 / 12, "Cavia_porcellus": 0.25, "Oryctolagus_cuniculus": 5 / 12,
         "Heterocephalus_glaber": 1, "Monodelphis_domestica": 5 / 12, "Ornithorhynchus_anatinus": 1}


def stage_class(sp, s):
    s = str(s).lower()
    if re.search(r"embryo|fet|post-fertilization|carnegie|theiler|neonat|infant|immature|newborn|day-old", s):
        return "young"
    if re.search(r"post-juvenile|adult|fully formed|aged|sexually mature|mature", s):
        return "adult"
    if "juvenile" in s:
        return "young"
    m = re.search(r"(\d+)-(year|month|week)-old", s)
    if m:
        n = int(m.group(1))
        y = n if m.group(2) == "year" else (n / 12 if m.group(2) == "month" else n / 52)
        return "adult" if y >= MAT_Y[sp] else "young"
    if "life cycle" in s:
        return "unspecified"
    return "other"


files = sorted(glob.glob(str(IN / "bgee_rows" / "*.tsv")))
d = pd.concat([pd.read_csv(f, sep="\t", dtype={"TPM": float}) for f in files], ignore_index=True)
d["stage_class"] = [stage_class(a, b) for a, b in zip(d.species, d.stage)]
lib = d.groupby(["species", "experiment", "library", "gene", "tissue_class", "anat_name", "stage", "stage_class"],
                as_index=False)["TPM"].sum()
w = lib.pivot_table(index=["species", "experiment", "library", "tissue_class", "anat_name", "stage", "stage_class"],
                    columns="gene", values="TPM").reset_index()
w = w.sort_values(["species", "experiment", "library"]).reset_index(drop=True)
# Bgee lists some libraries twice, under an ENA (ERP) and an SRA (SRP) project, with identical expression values.
# Within a species and tissue class, a heart or muscle library whose ART1, ART3, and TNNT2 values all equal those of an
# earlier library (by experiment, then library accession, so ERP copies are kept) is a duplicate and is dropped.
vals = w[["ART1", "ART3", "TNNT2"]].round(6)
key = w[["species", "tissue_class"]].astype(str).agg("|".join, axis=1) + "|" + vals.astype(str).agg("|".join, axis=1)
dup = key.duplicated(keep="first") & w.tissue_class.isin(["heart", "skeletal_muscle"]) & (vals.fillna(0).abs().sum(axis=1) > 0)
first = {k: i for i, k in reversed(list(enumerate(key)))}
dropped = w[dup].assign(kept_experiment=[w.experiment[first[k]] for k in key[dup]],
                        kept_library=[w.library[first[k]] for k in key[dup]])
dropped.to_csv(RES / "bgee_duplicate_libraries.tsv", sep="\t", index=False)
log(f"dropped {int(dup.sum())} duplicate heart or muscle libraries")
w = w[~dup].reset_index(drop=True)
w.to_csv(RES / "bgee_per_library.tsv.gz", sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
rows = []
for sp, label, group in SPECIES:
    g = w[w.species == sp]
    rec = dict(species=sp, label=label, group=group)
    h = g[(g.tissue_class == "heart") & (g.stage_class == "adult")]
    used = "adult"
    if h.empty:
        h = g[(g.tissue_class == "heart") & (g.stage_class == "unspecified")]
        used = "unspecified stage"
    if h.empty or h.ART1.isna().all():
        rec["note"] = "no adult heart libraries with ART1 ortholog rows"
        rows.append(rec)
        continue
    em = h.groupby("experiment")[["ART1", "ART3", "TNNT2"]].median()
    rec.update(heart_stage_used=used, n_heart_libs=len(h), n_exp=len(em), art1_heart_tpm=float(em.ART1.median()),
               art1_heart_by_exp=";".join(f"{e}:{v:.3f}" for e, v in em.ART1.items()),
               art3_heart_tpm=float(em.ART3.median()) if "ART3" in em else np.nan,
               tnnt2_heart_tpm=float(em.TNNT2.median()) if "TNNT2" in em else np.nan)
    m = g[(g.tissue_class == "skeletal_muscle") & g.stage_class.isin(["adult", "unspecified"])]
    rec["n_muscle_libs"] = len(m)
    rec["art1_muscle_tpm"] = float(m.groupby("experiment").ART1.median().median()) if len(m) else np.nan
    ratios = []
    for e in sorted(set(h.experiment) & set(m.experiment)):
        hm, mm = h[h.experiment == e].ART1.median(), m[m.experiment == e].ART1.median()
        if mm > 0:
            ratios.append(hm / mm)
    rec["heart_over_muscle"] = float(np.median(ratios)) if ratios else np.nan
    rec["n_exp_both"] = len(ratios)
    t = rec["art1_heart_tpm"]
    rec["class"] = "high" if t >= 10 else ("intermediate" if t >= 2 else "low")
    rows.append(rec)
sp = pd.DataFrame(rows)
sp.to_csv(RES / "bgee_species.tsv", sep="\t", index=False)
log(sp.drop(columns=["art1_heart_by_exp"]).to_string())

# Human heart by stage group and region
hh = w[(w.species == "Homo_sapiens") & (w.tissue_class == "heart")].copy()
hh["group"] = np.where(hh.stage.str.contains("post-fertilization|Carnegie", case=False), "prenatal",
                       np.where(hh.stage_class == "adult", "adult", "postnatal, under 18 years"))
hh.to_csv(RES / "bgee_human_heart_libraries.tsv", sep="\t", index=False)
grp = hh.groupby("group").agg(n=("ART1", "size"), n_exp=("experiment", "nunique"), art1_median=("ART1", "median"),
                              art1_max=("ART1", "max"), art3_median=("ART3", "median")).reset_index()
grp.to_csv(RES / "bgee_human_heart_stages.tsv", sep="\t", index=False)
reg = hh.groupby(["group", "anat_name"]).agg(n=("ART1", "size"), art1_median=("ART1", "median"),
                                             art1_max=("ART1", "max")).reset_index()
reg.to_csv(RES / "bgee_human_heart_regions.tsv", sep="\t", index=False)
log(grp.to_string())
log(reg.to_string())
