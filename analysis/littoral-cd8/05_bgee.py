"""Step 5. Bulk cross-species check of the species gap: is CD8A in excess of CD8B in spleen relative to
lymph node in human and chimpanzee (littoral cells CD8a+ by IHC) but not in cynomolgus macaque (littoral cells CD8-)?

Uniformly processed Bgee 16.0 kallisto TPM. Human CD8B and its recent duplicate CD8B2 both map to the single primate
CD8B orthologue, so the human primary value sums them (CD8B alone is a sensitivity analysis).

Outputs (results/): bgee_libraries.tsv, bgee_species.tsv, bgee_numbers.json
"""
import gzip
import json

import numpy as np
import pandas as pd

from common import DL, RES, write_json, write_tsv

STUDIES = [("human", "Homo_sapiens", "ERP003613"), ("chimpanzee", "Pan_troglodytes", "SRP051959"),
           ("cynomolgus", "Macaca_fascicularis", "SRP051959"), ("cynomolgus", "Macaca_fascicularis", "SRP096937"),
           ("cynomolgus", "Macaca_fascicularis", "SRP410543")]
HUMAN = {"ENSG00000153563": "CD8A", "ENSG00000172116": "CD8B", "ENSG00000254126": "CD8B2",
         "ENSG00000150045": "KLRF1", "ENSG00000136011": "STAB2", "ENSG00000198851": "CD3E"}
TISSUES = {"spleen", "lymph node"}


def orthologues():
    """Map species -> {Ensembl gene id: human symbol} from the saved Ensembl REST homology files."""
    out = {"pan_troglodytes": {}, "macaca_fascicularis": {}}
    for sym in ["CD8A", "CD8B", "KLRF1", "STAB2", "CD3E"]:
        d = json.loads((DL / f"ensembl/orth_{sym}.json").read_text())
        for x in d["data"]:
            for h in x["homologies"]:
                out[h["species"]][h["id"]] = sym
    return out


def read_bgee(path, idmap):
    rows = []
    with gzip.open(path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        ig, il, it, itpm = (header.index(c) for c in ("Gene ID", "Library ID", "Anatomical entity name", "TPM"))
        for line in fh:
            p = line.rstrip("\n").split("\t")
            g = p[ig]
            if g in idmap:
                t = p[it].strip('"')
                if t in TISSUES:
                    rows.append((p[il], t, idmap[g], float(p[itpm])))
    df = pd.DataFrame(rows, columns=["library", "tissue", "gene", "tpm"])
    if df.empty:
        raise RuntimeError(f"no spleen/lymph-node rows for the genes in {path}")
    return df.pivot_table(index=["library", "tissue"], columns="gene", values="tpm", aggfunc="first").reset_index()


def main():
    orth = orthologues()
    maps = {"Homo_sapiens": HUMAN, "Pan_troglodytes": orth["pan_troglodytes"],
            "Macaca_fascicularis": orth["macaca_fascicularis"]}
    libs = []
    for species, sp, study in STUDIES:
        w = read_bgee(DL / f"bgee/{sp}_RNA-Seq_read_counts_TPM_{study}.tsv.gz", maps[sp])
        w.columns.name = None
        w["species"], w["study"] = species, study
        if "CD8B2" not in w:
            w["CD8B2"] = 0.0
        libs.append(w)
    libs = pd.concat(libs, ignore_index=True)
    libs["ratio"] = libs["CD8A"] / (libs["CD8B"] + libs["CD8B2"])
    libs["ratio_cd8b_only"] = libs["CD8A"] / libs["CD8B"]
    libs = libs.sort_values(["species", "study", "tissue", "library"]).reset_index(drop=True)
    write_tsv(libs, RES / "bgee_libraries.tsv")

    rows = []
    for (species, study), d in libs.groupby(["species", "study"], sort=True):
        s, l = d[d["tissue"] == "spleen"], d[d["tissue"] == "lymph node"]
        rows.append({"species": species, "study": study, "n_spleen": len(s), "n_ln": len(l),
                     "spleen_ratio_median": s["ratio"].median(), "ln_ratio_median": l["ratio"].median(),
                     "spleen_over_ln": s["ratio"].median() / l["ratio"].median(),
                     "spleen_over_ln_cd8b_only": s["ratio_cd8b_only"].median() / l["ratio_cd8b_only"].median(),
                     "spleen_STAB2_median": s["STAB2"].median(), "ln_STAB2_median": l["STAB2"].median(),
                     "spleen_over_ln_KLRF1_per_CD3E": (s["KLRF1"] / s["CD3E"]).median() /
                     (l["KLRF1"] / l["CD3E"]).median()})
    sp = pd.DataFrame(rows)
    write_tsv(sp, RES / "bgee_species.tsv")
    cy = sp[sp["species"] == "cynomolgus"]
    out = {f"{r.species}_{r.study}_spleen_over_ln": float(r.spleen_over_ln) for r in sp.itertuples()}
    out.update({f"{r.species}_{r.study}_n": f"{r.n_spleen}+{r.n_ln}" for r in sp.itertuples()})
    out["cyno_max_spleen_over_ln"] = float(cy["spleen_over_ln"].max())
    out["human_spleen_over_ln"] = float(sp.loc[sp["species"] == "human", "spleen_over_ln"].iloc[0])
    out["chimp_spleen_over_ln"] = float(sp.loc[sp["species"] == "chimpanzee", "spleen_over_ln"].iloc[0])
    write_json(RES / "bgee_numbers.json", out)
    print(sp.to_string())
    for k, v in out.items():
        print(k, v)


if __name__ == "__main__":
    main()
