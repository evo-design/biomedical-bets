"""Step 01: GOLT1B and the Golgi-to-ER retrograde machinery (the NRZ tether NBAS-RINT1-ZW10 and the ER SNARE
STX18-USE1-BNIP1) in DepMap, HAP1 genetic interactions, K562 Perturb-seq and protein-interaction data.
Writes results/*.tsv and results/numbers_01.json."""
import json
import warnings

import numpy as np
import pandas as pd

from common import (RES, Dense, Pairwise, depmap_spaces, k562_profiles, load_depmap, load_interactions, load_k562,
                    load_qgi, pair_z, partners_of, ranked, row_z, set_scores)

warnings.filterwarnings("ignore", category=RuntimeWarning)
RES.mkdir(exist_ok=True)
FOCUS = "GOLT1B"
SETS = {"SNARE": ["USE1", "BNIP1", "STX18"],          # ER syntaxin-18 SNARE that receives retrograde carriers
        "NRZ": ["NBAS", "RINT1", "ZW10"]}              # NRZ tether (CORUM: NRZ complex)
MACHINERY = ["BNIP1", "USE1", "STX18", "NBAS", "RINT1", "ZW10"]
EXTRA = ["C19orf25", "SCFD2", "SCFD1", "SEC22B", "YIPF5", "GOLT1A"]      # known NRZ/SNARE partners and GOLT1B's
# published ER-export partner (YIPF5) and paralog (GOLT1A)
# competing explanation for the K562 profile (integrated stress response and translation): EIF2B, two
# aminoacyl-tRNA synthetase subunits and the signal recognition particle
K562_ALT = {"EIF2B1-5": ["EIF2B1", "EIF2B2", "EIF2B3", "EIF2B4", "EIF2B5"], "FARSA/FARSB": ["FARSA", "FARSB"],
            "SRP68": ["SRP68"]}
SEED = {"SNARE": 18, "NRZ": 10}
N = {}
set_rows, partner_rows, top_rows, dist = [], [], [], {}


def analyse(label, sim, keep_dist=False):
    out = {"n_genes": len(sim.genes)}
    z = ranked(row_z(sim, FOCUS))
    for g in MACHINERY + EXTRA + sum(K562_ALT.values(), []):
        if g in z.index:
            partner_rows.append((label, FOCUS, g, z.at[g, "r"], z.at[g, "z"], int(z.at[g, "rank"]), len(z)))
    for g, r_ in z.head(30).iterrows():
        top_rows.append((label, FOCUS, int(r_["rank"]), g, r_["z"], r_["r"], g in MACHINERY))
    for sname, mem in SETS.items():
        tab, used = set_scores(sim, mem)
        obs, zp, p = pair_z(z["z"], mem, seed=SEED[sname])
        n_ok = int(tab["Zc"].notna().sum())
        set_rows.append((label, FOCUS, sname, ";".join(used), tab.at[FOCUS, "T"], tab.at[FOCUS, "Zc"],
                         int(tab.at[FOCUS, "rank"]), n_ok, zp))
        for m in used:   # self-check: each member against the other members of its set
            set_rows.append((label, m, sname + " (self-check)", ";".join(used), tab.at[m, "T"], tab.at[m, "Zc"],
                             int(tab.at[m, "rank"]), n_ok, np.nan))
        out[f"{sname}_Zc"] = float(tab.at[FOCUS, "Zc"])
        out[f"{sname}_rank"] = int(tab.at[FOCUS, "rank"])
        out[f"{sname}_pair_Zp"] = zp
        out[f"{sname}_n_measured"] = len(used)
        if keep_dist:
            dist[(label, sname)] = tab[["T", "Zc", "rank"]].assign(dataset=label, set=sname)
    for g in MACHINERY + EXTRA:
        if g in z.index:
            out[f"z_{g}"] = float(z.at[g, "z"])
            out[f"rank_{g}"] = int(z.at[g, "rank"])
    out["top1"] = z.index[0]
    out["r_BNIP1"] = float(z.at["BNIP1", "r"]) if "BNIP1" in z.index else None
    out["n_partners"] = len(z)
    for k, mem in K562_ALT.items():
        mm = [m for m in mem if m in z.index]
        if mm:
            out[f"alt_mean_z_{k}"] = float(z.loc[mm, "z"].mean())
    snare = [m for m in SETS["SNARE"] if m in z.index]
    out["SNARE_mean_z"] = float(z.loc[snare, "z"].mean())
    print(label, json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in out.items()}), flush=True)
    return out


# -------------------------------------------------------------------------------------------------- DepMap
ge = load_depmap()
genes, spaces, info = depmap_spaces(ge)
N["depmap"] = {"info": info}
for sp in ("plain", "M1", "M1g"):
    N["depmap"][sp] = analyse(f"DepMap {sp}", Dense(spaces[sp], genes))
del spaces

# -------------------------------------------------------------------------------------------------- HAP1 qGI
Q, scr = load_qgi()
N["qgi"] = {"n_screens": int(Q.shape[1])}
N["qgi"].update(analyse("HAP1 qGI", Pairwise(Q.to_numpy(np.float64), list(Q.index)), keep_dist=True))
del Q

# -------------------------------------------------------------------------------------------------- K562 Perturb-seq
X, obs = load_k562()
f = obs[obs["gene"] == FOCUS]
if len(f) != 1:
    raise ValueError(f"expected one {FOCUS} perturbation, found {len(f)}")
P, pgenes, n_dropped = k562_profiles(X, obs)
del X
N["k562"] = {"n_perturbations_total": int(len(obs)), "n_kept": len(pgenes), "n_measured_genes": int(P.shape[1]),
             "focus_energy_p": float(f["energy_p"].iloc[0]), "focus_fold_expr": float(f["fold_expr"].iloc[0]),
             "focus_knockdown_pct": float(100 * (1 - f["fold_expr"].iloc[0]))}
N["k562"].update(analyse("K562 Perturb-seq", Dense(P, pgenes), keep_dist=True))
del P

# -------------------------------------------------------------------------------------------------- interactions
E = load_interactions()
irows = []
for src, ps in partners_of(E, FOCUS).items():
    irows.append((FOCUS, src, len(ps), ";".join(ps), ";".join(p for p in ps if p in MACHINERY + EXTRA)))
it = pd.DataFrame(irows, columns=["gene", "source", "n_partners", "partners", "machinery_partners"])
it.to_csv(RES / "interactions_golt1b.tsv", sep="\t", index=False)
oc = it[it["source"] == "OpenCell"].iloc[0]
N["interactions"] = {"opencell_n": int(oc["n_partners"]),
                     "opencell_machinery": oc["machinery_partners"].split(";") if oc["machinery_partners"] else [],
                     "bioplex_n": int(it[it["source"].str.startswith("BioPlex")]["n_partners"].sum()),
                     "bioplex_machinery_n": int(it[it["source"].str.startswith("BioPlex")]["machinery_partners"]
                                                .str.len().gt(0).sum())}

# -------------------------------------------------------------------------------------------------- write
pd.DataFrame(set_rows, columns=["dataset", "gene", "set", "members", "T", "Zc", "rank", "n_genes", "pair_Zp"]).to_csv(
    RES / "set_scores.tsv", sep="\t", index=False, float_format="%.6f")
pd.DataFrame(partner_rows, columns=["dataset", "gene", "partner", "r", "z", "rank", "n_partners"]).to_csv(
    RES / "golt1b_named_partners.tsv", sep="\t", index=False, float_format="%.6f")
pd.DataFrame(top_rows, columns=["dataset", "gene", "rank", "partner", "z", "r", "is_machinery"]).to_csv(
    RES / "golt1b_top_partners.tsv", sep="\t", index=False, float_format="%.6f")
pd.concat(dist.values()).rename_axis("gene").reset_index().sort_values(["dataset", "set", "gene"]).to_csv(
    RES / "setscore_all_genes.tsv", sep="\t", index=False, float_format="%.6f")
json.dump(N, open(RES / "numbers_01.json", "w"), indent=1, sort_keys=True)
print("done", flush=True)
