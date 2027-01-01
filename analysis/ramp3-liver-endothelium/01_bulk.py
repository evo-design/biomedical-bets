"""Bulk liver (and, for contrast, heart) RNA-seq across species: RAMP3 and reference genes in four datasets.

1. Cardoso-Moreira et al. 2019 (six mammals, adult liver and heart): raw median RPKM and RPKM rescaled across species
   so that one-to-one orthologs expressed in every adult sample of the organ have the same median; stage-by-stage
   medians for RAMP3 in liver.
2. GTEx v8 liver (and left ventricle) against Tabula Muris Senis bulk liver (heart; mice aged 3 months or more) and
   rat BodyMap liver (heart; 6 weeks or more): raw medians, medians after rescaling every sample over a common
   one-to-one gene universe, RAMP3/CDH5 ratios, and within-GTEx correlations with cell-type markers.
3. Brawand et al. 2011 (Expression Atlas E-GEOD-30352): liver and heart FPKM medians.
4. Merkin et al. 2012 (GEO GSE41637, as processed by Bgee 16.0): liver and heart TPM per animal (rhesus macaque, cow,
   mouse, rat).
Writes results/*.tsv.
"""
import re

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from common import (ADULT, CM_FILES, CORE, GENES, IN, RES, TARGET, e75_one2one, mgi_pairs, read_cm, read_gtex,
                    read_ratbodymap, read_tms_tpm, renorm, stage_of)

ORGANS = {"Liver": dict(gtex="Liver", tms="Liver", rat="Lvr", brawand="liver", bgee="liver"),
          "Heart": dict(gtex="Heart - Left Ventricle", tms="Heart", rat="Hrt", brawand="heart", bgee="heart")}

# ---------------------------------------------------------------- 1. Cardoso-Moreira
o2o, sym = e75_one2one()
cm = {sp: read_cm(sp) for sp in CM_FILES}
hs_core = set(o2o["mouse"].index) & set(o2o["rat"].index) & set(o2o["macaque"].index)
norm_rows = []
for organ in ORGANS:
    def adult_cols(sp):
        return [c for c in cm[sp].columns if stage_of(c)[0] == organ and stage_of(c)[1] in ADULT[sp]]
    mats = {}
    for sp in CM_FILES:
        ac = adult_cols(sp)
        if not ac:
            raise ValueError(f"no adult {organ} samples for {sp}")
        if sp == "human":
            idx = sorted(g for g in hs_core if g in cm["human"].index)
            m = cm["human"].loc[idx, ac]
        else:
            mp = o2o[sp]
            ids = [(h, mp[h]) for h in sorted(mp.index) if mp[h] in cm[sp].index]
            m = cm[sp].loc[[x[1] for x in ids], ac]
            m.index = [x[0] for x in ids]
        mats[sp] = m
    # normalization genes: core one-to-one genes above 1 RPKM in every adult sample of human, macaque, mouse and rat
    G = set(hs_core)
    for sp in CORE:
        G &= set(mats[sp].index[(mats[sp] > 1).all(axis=1)])
    G = sorted(G)
    samp_med = {sp: mats[sp].loc[[g for g in G if g in mats[sp].index]].median(axis=0) for sp in CM_FILES}
    target = float(np.mean([np.median(samp_med[sp]) for sp in CORE]))
    rows = []
    for gsym in GENES:
        for h in sorted(h for h in sym.index if sym[h] == gsym):
            for sp in CM_FILES:
                if h not in mats[sp].index:
                    rows.append(dict(gene=gsym, ensg=h, species=sp, n=0, raw_median=np.nan, norm_median=np.nan,
                                     values="", norm_values=""))
                    continue
                v = mats[sp].loc[h].values
                nv = v * target / samp_med[sp].values
                rows.append(dict(gene=gsym, ensg=h, species=sp, n=len(v), raw_median=float(np.median(v)),
                                 norm_median=float(np.median(nv)), values=";".join(f"{x:.3f}" for x in v),
                                 norm_values=";".join(f"{x:.3f}" for x in nv)))
    cmA = pd.DataFrame(rows)
    cmA.to_csv(RES / f"cm_adult_{organ.lower()}.tsv", sep="\t", index=False, float_format="%.6g")
    norm_rows.append(dict(organ=organ, n_norm_genes=len(G), target_median=target,
                          **{f"n_adult_{sp}": len(adult_cols(sp)) for sp in CM_FILES}))
    print(organ)
    print(cmA[cmA.gene.isin([TARGET, "CALCRL", "CALCR", "CDH5", "STAB2"])].drop(columns=["values", "norm_values"]).to_string())
pd.DataFrame(norm_rows).to_csv(RES / "cm_normalization.tsv", sep="\t", index=False, float_format="%.6g")

# stage-by-stage raw medians of the target in liver (all stages, file order)
h = [x for x in sym.index if sym[x] == TARGET]
if len(h) != 1:
    raise ValueError(f"{TARGET}: {len(h)} human IDs")
h = h[0]
traj = []
for sp in CM_FILES:
    gid = h if sp == "human" else o2o[sp].get(h)
    if gid is None or gid not in cm[sp].index:
        print(f"WARNING: {TARGET} has no one-to-one Ensembl 75 ortholog in {sp}; stage profile skipped")
        continue
    cols = [c for c in cm[sp].columns if stage_of(c)[0] == "Liver"]
    st = pd.Series({c: stage_of(c)[1] for c in cols})
    for i, s in enumerate(dict.fromkeys(st.values)):
        cc = st.index[st == s]
        traj.append(dict(species=sp, order=i, stage=s, n=len(cc), median_rpkm=float(np.median(cm[sp].loc[gid, cc])),
                         adult=s in ADULT[sp]))
pd.DataFrame(traj).to_csv(RES / "cm_stage_liver.tsv", sep="\t", index=False, float_format="%.6g")
del cm

# ---------------------------------------------------------------- 2. GTEx v8 vs TMS vs rat BodyMap
pair = mgi_pairs()
mm_of = pair.set_index("Symbol_hs")["Symbol_mm"]
g_all, s2t_all = read_gtex([o["gtex"] for o in ORGANS.values()])
gsym_all = g_all.drop(columns="Name").groupby("Description").sum()       # symbol-level (duplicated symbols summed)
bulk_rows, comp_rows, cor_rows = [], [], []
for organ, o in ORGANS.items():
    gcols = list(s2t_all.index[s2t_all == o["gtex"]])
    gsym = gsym_all[gcols]
    tpm, cpm, tmeta = read_tms_tpm(o["tms"])
    rat = read_ratbodymap(o["rat"])
    rat_upper = {s.upper(): s for s in rat.index}
    p2 = pair.copy()
    p2["Symbol_rat"] = p2["Symbol_mm"].str.upper().map(rat_upper)
    univ = p2.dropna(subset=["Symbol_rat"])
    univ = univ[univ["Symbol_hs"].isin(gsym.index) & univ["Symbol_mm"].isin(tpm.index)]
    U_hs, U_mm, U_rat = univ["Symbol_hs"].tolist(), univ["Symbol_mm"].tolist(), univ["Symbol_rat"].tolist()
    gr = renorm(gsym.loc[U_hs]); gr.index = U_hs
    tr = renorm(tpm.loc[U_mm]); tr.index = U_hs
    rr = renorm(rat.loc[U_rat]); rr.index = U_hs
    rat_of = p2.set_index("Symbol_hs")["Symbol_rat"]
    for s in GENES:
        m, r = mm_of.get(s), rat_of.get(s)
        rec = dict(organ=organ, gene=s, mouse_symbol=m, rat_symbol=r, n_gtex=len(gcols), n_tms=tpm.shape[1],
                   n_rat=rat.shape[1], n_universe=len(U_hs), gtex_raw=float(gsym.loc[s].median()),
                   tms_raw=float(tpm.loc[m].median()) if isinstance(m, str) and m in tpm.index else np.nan,
                   rat_raw=float(rat.loc[r].median()) if isinstance(r, str) and r in rat.index else np.nan)
        if s in gr.index:
            rec.update(gtex_renorm=float(gr.loc[s].median()), tms_renorm=float(tr.loc[s].median()),
                       rat_renorm=float(rr.loc[s].median()))
        bulk_rows.append(rec)
    # composition: per-sample ratio of the target to an endothelial marker (pseudocount 0.1), median per dataset
    for marker in ["CDH5", "PECAM1", "STAB2"]:
        mt, mk = mm_of[TARGET], mm_of[marker]
        if marker in rr.index:
            rat_ratio = float(((rr.loc[TARGET] + 0.1) / (rr.loc[marker] + 0.1)).median())
        else:
            print(f"WARNING: {marker} not in the rat BodyMap one-to-one universe; rat ratio left empty")
            rat_ratio = np.nan
        comp_rows.append(dict(organ=organ, ratio=f"{TARGET}/{marker}",
                              gtex=float(((gsym.loc[TARGET] + 0.1) / (gsym.loc[marker] + 0.1)).median()),
                              tms=float(((tpm.loc[mt] + 0.1) / (tpm.loc[mk] + 0.1)).median()),
                              rat=rat_ratio))
    if organ == "Liver":   # per-sample values for the scatter in Fig. 1
        gsym.loc[[TARGET, "CLEC4G", "STAB2", "CDH5", "ALB"]].T.to_csv(RES / "gtex_liver_samples.tsv", sep="\t",
                                                                      float_format="%.6g")
    # within-GTEx: does RAMP3 track sinusoidal endothelial, endothelial or hepatocyte content? (Spearman)
    for marker in ["CLEC4G", "STAB2", "CDH5", "PECAM1", "ALB"]:
        rho, pval = spearmanr(gsym.loc[TARGET], gsym.loc[marker])
        cor_rows.append(dict(organ=organ, gene=TARGET, marker=marker, n=len(gcols), rho=rho, p=pval))
bulk = pd.DataFrame(bulk_rows)
bulk.to_csv(RES / "gtex_tms_rat.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(comp_rows).to_csv(RES / "composition.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame(cor_rows).to_csv(RES / "gtex_correlations.tsv", sep="\t", index=False, float_format="%.6g")
print(bulk.to_string())
print(pd.DataFrame(comp_rows).to_string())
print(pd.DataFrame(cor_rows).to_string())

# ---------------------------------------------------------------- 3. Brawand 2011 via Expression Atlas
cfg = (IN / "brawand" / "E-GEOD-30352-configuration.xml").read_text()
lab = dict(re.findall(r'assay_group id="(g\d+)" label="([^"]+)"', cfg))
br = pd.read_csv(IN / "brawand" / "E-GEOD-30352.tsv", sep="\t", dtype=str)
PREFIX = {"Homo sapiens": "ENSG0", "Macaca mulatta": "ENSMMUG", "Mus musculus": "ENSMUSG", "Monodelphis domestica": "ENSMODG"}
brows = []
for s in [TARGET, "CDH5"]:
    for grp, label in lab.items():
        species, organ = label.split("; ")
        if organ not in ("liver", "heart") or species not in PREFIX:
            continue
        r = br[br["Gene ID"].str.startswith(PREFIX[species]) & (br["Gene Name"].str.upper() == s)]
        if len(r) > 1:
            raise ValueError(f"{s} {species}: {len(r)} rows")
        val = np.nan if r.empty or r.iloc[0][grp] == "NA" else float(r.iloc[0][grp].split(",")[2])
        brows.append(dict(organ=organ, gene=s, species=species, assay_group=grp,
                          gene_id=None if r.empty else r.iloc[0]["Gene ID"], median_fpkm=val))
pd.DataFrame(brows).to_csv(RES / "brawand.tsv", sep="\t", index=False, float_format="%.6g")
print(pd.DataFrame(brows).to_string())

# ---------------------------------------------------------------- 4. Merkin 2012 (GSE41637) via Bgee 16.0
hm = pd.read_csv(IN / "ensembl" / "human_mouse_orthologs_ens116.tsv", sep="\t", dtype=str)
hm = hm[hm["Mouse homology type"] == "ortholog_one2one"]
comp116 = pd.read_csv(IN / "ensembl" / "Compara.116.protein_default.homologies.tsv.gz", sep="\t",
                      usecols=["gene_stable_id", "homology_type", "homology_gene_stable_id", "homology_species"],
                      dtype=str)
comp116 = comp116[comp116.homology_type == "ortholog_one2one"]
HUMAN_ID = {"RAMP3": "ENSG00000122679", "CALCRL": "ENSG00000064989", "CDH5": "ENSG00000179776"}
BGEE = {"Mus_musculus": ("mus_musculus", "mouse"), "Rattus_norvegicus": ("rattus_norvegicus", "rat"),
        "Macaca_mulatta": ("macaca_mulatta", "macaque"), "Bos_taurus": ("bos_taurus", None)}
mrows = []
for sp, (cname, e75sp) in BGEE.items():
    t = pd.read_csv(IN / "bgee" / f"{sp}_RNA-Seq_read_counts_TPM_GSE41637.tsv.gz", sep="\t",
                    usecols=["Library ID", "Gene ID", "Anatomical entity name", "TPM"])
    t = t[t["Anatomical entity name"].isin(["liver", "heart"])]
    if set(t["Anatomical entity name"]) != {"liver", "heart"}:
        raise ValueError(f"{sp}: liver or heart libraries missing in Bgee table")
    present = set(t["Gene ID"])
    for s, hid in HUMAN_ID.items():
        if sp == "Mus_musculus":
            ids = hm[hm["Gene stable ID"] == hid]["Mouse gene stable ID"].tolist()
        else:
            ids = comp116[(comp116.gene_stable_id == hid) & (comp116.homology_species == cname)]["homology_gene_stable_id"].tolist()
        if len(ids) != 1:
            raise ValueError(f"{s} {sp}: {len(ids)} one-to-one orthologs in Ensembl 116")
        gid, src = ids[0], "Ensembl 116"
        if gid not in present:
            # Bgee 16.0 annotations predate some Ensembl 116 identifiers; fall back to the Ensembl 75 one-to-one ortholog
            old = o2o[e75sp].get(hid) if e75sp else None
            if old is None or old not in present:
                raise ValueError(f"{s} {sp}: neither {gid} nor {old} in Bgee libraries")
            print(f"NOTE: {s} {sp}: Ensembl 116 ID {gid} absent from Bgee; using Ensembl 75 ID {old}")
            gid, src = old, "Ensembl 75"
        d = t[t["Gene ID"] == gid]
        for _, r in d.iterrows():
            mrows.append(dict(organ=r["Anatomical entity name"], gene=s, species=sp, gene_id=gid, id_source=src,
                              library=r["Library ID"], tpm=float(r["TPM"])))
mk = pd.DataFrame(mrows).sort_values(["organ", "gene", "species", "library"])
mk.to_csv(RES / "merkin_bgee.tsv", sep="\t", index=False, float_format="%.6g")
print(mk.groupby(["organ", "gene", "species"]).tpm.agg(["median", "count"]).to_string())
print("done")
