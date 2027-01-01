"""Step 01: TM9SF3 and the COG complex in DepMap, HAP1 genetic interactions, Sanger Project Score, K562 Perturb-seq
and protein-interaction data. Writes results/*.tsv and results/numbers_01.json."""
import json
import warnings

import numpy as np
import pandas as pd

from common import (RES, Dense, Pairwise, depmap_spaces, load_depmap, load_interactions, load_k562, load_qgi,
                    load_sanger, pair_z, partners_of, ranked, row_z, set_scores)

warnings.filterwarnings("ignore", category=RuntimeWarning)
RES.mkdir(exist_ok=True)
COG = [f"COG{i}" for i in range(1, 9)]          # conserved oligomeric Golgi complex (CORUM complex 162)
TM9SF = ["TM9SF1", "TM9SF2", "TM9SF3", "TM9SF4"]
FOCUS = "TM9SF3"
LOBE_A, LOBE_B = COG[:4], COG[4:]
N = {}
member_rows, family_rows, top_rows, dist = [], [], [], {}


def analyse(label, sim, keep_dist=False):
    """COG set scores for the TM9SF family and the COG self-check; TM9SF3's partners."""
    out = {}
    tab, mem = set_scores(sim, COG)
    if len(mem) != 8:
        raise ValueError(f"{label}: COG members measured {mem}")
    n_genes = int(tab["Zc"].notna().sum())
    for g in TM9SF:
        if g in tab.index:
            family_rows.append((label, g, "COG1-8", tab.at[g, "T"], tab.at[g, "Zc"], int(tab.at[g, "rank"]), n_genes))
    for sub, sm in [("COG lobe A (COG1-4)", LOBE_A), ("COG lobe B (COG5-8)", LOBE_B)]:
        t2, _ = set_scores(sim, sm)
        for g in TM9SF:
            if g in t2.index:
                family_rows.append((label, g, sub, t2.at[g, "T"], t2.at[g, "Zc"], int(t2.at[g, "rank"]),
                                    int(t2["Zc"].notna().sum())))
    # positive control: each COG subunit against the rest of the complex
    self_zc = {m: float(tab.at[m, "Zc"]) for m in COG}
    for m in COG:
        family_rows.append((label, m, "COG1-8 (self-check, rest of complex)", tab.at[m, "T"], tab.at[m, "Zc"],
                            int(tab.at[m, "rank"]), n_genes))
    z = ranked(row_z(sim, FOCUS))
    for m in COG:
        member_rows.append((label, FOCUS, m, z.at[m, "r"], z.at[m, "z"], int(z.at[m, "rank"]), len(z)))
    for g, r_ in z.head(30).iterrows():
        top_rows.append((label, FOCUS, int(r_["rank"]), g, r_["z"], r_["r"], g in COG))
    obs, zp, _ = pair_z(z["z"], COG, seed=162)
    out.update(n_genes=n_genes, focus_Zc=float(tab.at[FOCUS, "Zc"]), focus_T=float(tab.at[FOCUS, "T"]),
               focus_rank=int(tab.at[FOCUS, "rank"]), focus_pair_Zp=zp,
               member_z_min=float(z.loc[COG, "z"].min()), member_z_max=float(z.loc[COG, "z"].max()),
               n_members_pos=int((z.loc[COG, "z"] > 0).sum()),
               self_Zc_min=min(self_zc.values()), self_Zc_max=max(self_zc.values()),
               cog1_rank=int(z.at["COG1", "rank"]), best_cog_rank=int(z.loc[COG, "rank"].min()),
               n_cog_top50=int(z.head(50).index.isin(COG).sum()))
    for g in TM9SF:
        if g in tab.index:
            out[f"{g}_Zc"] = float(tab.at[g, "Zc"])
            out[f"{g}_rank"] = int(tab.at[g, "rank"])
    if keep_dist:
        dist[label] = tab[["T", "Zc", "rank"]].assign(dataset=label)
    print(label, json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in out.items()}), flush=True)
    return out, z


# -------------------------------------------------------------------------------------------------- DepMap
ge = load_depmap()
genes, spaces, info = depmap_spaces(ge)
N["depmap"] = {"info": info}
print("DepMap", info, flush=True)
for sp in ("plain", "M1", "M1g"):
    o, z = analyse(f"DepMap {sp}", Dense(spaces[sp], genes), keep_dist=(sp == "M1g"))
    N["depmap"][sp] = o
    if sp == "plain":
        N["depmap"]["plain"]["r_COG1"] = float(z.at["COG1", "r"])
del spaces

# -------------------------------------------------------------------------------------------------- HAP1 qGI
Q, scr = load_qgi()
N["qgi"] = {"n_screens": int(Q.shape[1]), "n_library_genes": int(Q.shape[0])}
o, _ = analyse("HAP1 qGI", Pairwise(Q.to_numpy(np.float64), list(Q.index)), keep_dist=True)
N["qgi"].update(o)
del Q

# -------------------------------------------------------------------------------------------------- Sanger
S = load_sanger()
N["sanger"] = {"n_lines": int(S.shape[1]), "n_genes": int(S.shape[0])}
o, _ = analyse("Sanger Project Score", Dense(S.to_numpy(np.float64), list(S.index)))
N["sanger"].update(o)
del S

# -------------------------------------------------------------------------------------------------- K562 knockdown
X, obs = load_k562()
k = obs[obs["gene"].isin(TM9SF)].sort_values("id")
k.to_csv(RES / "k562_tm9sf_perturbations.tsv", sep="\t", index=False, float_format="%.6g")
f = k[k["gene"] == FOCUS]
if len(f) != 1:
    raise ValueError(f"expected one {FOCUS} perturbation, found {len(f)}")
N["k562"] = {"n_perturbations": int(len(obs)), "focus_energy_p": float(f["energy_p"].iloc[0]),
             "focus_fold_expr": float(f["fold_expr"].iloc[0]),
             "focus_knockdown_pct": float(100 * (1 - f["fold_expr"].iloc[0]))}
del X

# -------------------------------------------------------------------------------------------------- interactions
E = load_interactions()
irows = []
for g in ["TM9SF3", "TM9SF2"]:
    for src, ps in partners_of(E, g).items():
        irows.append((g, src, len(ps), ";".join(ps), ";".join(p for p in ps if p in COG)))
it = pd.DataFrame(irows, columns=["gene", "source", "n_partners", "partners", "cog_partners"])
it.to_csv(RES / "interactions_tm9sf.tsv", sep="\t", index=False)
oc = it[(it.gene == FOCUS) & (it.source == "OpenCell")]
N["interactions"] = {"focus_opencell_n": int(oc["n_partners"].sum()),
                     "focus_bioplex_n": int(it[(it.gene == FOCUS) & it.source.str.startswith("BioPlex")]["n_partners"].sum()),
                     "focus_cog_partners_any": int((it[it.gene == FOCUS]["cog_partners"].str.len() > 0).sum())}

# -------------------------------------------------------------------------------------------------- write
pd.DataFrame(family_rows, columns=["dataset", "gene", "set", "T", "Zc", "rank", "n_genes"]).to_csv(
    RES / "cog_set_scores.tsv", sep="\t", index=False, float_format="%.6f")
pd.DataFrame(member_rows, columns=["dataset", "gene", "member", "r", "z", "rank", "n_partners"]).to_csv(
    RES / "tm9sf3_cog_member_z.tsv", sep="\t", index=False, float_format="%.6f")
pd.DataFrame(top_rows, columns=["dataset", "gene", "rank", "partner", "z", "r", "is_cog"]).to_csv(
    RES / "tm9sf3_top_partners.tsv", sep="\t", index=False, float_format="%.6f")
pd.concat(dist.values()).rename_axis("gene").reset_index().sort_values(["dataset", "gene"]).to_csv(
    RES / "cog_setscore_all_genes.tsv", sep="\t", index=False, float_format="%.6f")
json.dump(N, open(RES / "numbers_01.json", "w"), indent=1, sort_keys=True)
print("done", flush=True)
