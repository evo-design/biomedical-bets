"""Bulk heart RNA-seq across species: RAMP1 and reference genes in four datasets.

1. Cardoso-Moreira et al. 2019 (six mammals, adult heart): raw median RPKM and RPKM rescaled across species so that
   one-to-one orthologs expressed in every adult sample have the same median; stage-by-stage medians for RAMP1.
2. GTEx v8 left ventricle against Tabula Muris Senis bulk heart (mice aged 3 months or more) and rat BodyMap heart
   (6 weeks or more): raw medians, and medians after rescaling every sample over a common one-to-one gene universe.
3. Brawand et al. 2011 (Expression Atlas E-GEOD-30352): heart FPKM medians (human, macaque, mouse, opossum).
4. Merkin et al. 2012 (GEO GSE41637, as processed by Bgee 16.0): heart TPM per animal (rhesus macaque, mouse, rat), and
   the TNNT2 values and library correlations behind the macaque heart and skeletal muscle label swap.
Writes results/*.tsv.
"""
import re

import numpy as np
import pandas as pd

from common import (ADULT, CM_FILES, CORE, GENES, IN, RES, TARGET, e75_one2one, log2r, mgi_pairs, mouse_union_lengths,
                    read_cm, read_gtex, read_ratbodymap, read_tms_tpm, renorm, stage_of)

ORGAN = "Heart"

# ---------------------------------------------------------------- 1. Cardoso-Moreira
o2o, sym = e75_one2one()
cm = {sp: read_cm(sp) for sp in CM_FILES}


def adult_cols(sp):
    return [c for c in cm[sp].columns if stage_of(c)[0] == ORGAN and stage_of(c)[1] in ADULT[sp]]


hs_core = set(o2o["mouse"].index) & set(o2o["rat"].index) & set(o2o["macaque"].index)
mats = {}
for sp in CM_FILES:
    ac = adult_cols(sp)
    if not ac:
        raise ValueError(f"no adult {ORGAN} samples for {sp}")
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
    hids = sorted(h for h in sym.index if sym[h] == gsym)
    for h in hids:
        for sp in CM_FILES:
            if h not in mats[sp].index:
                rows.append(dict(gene=gsym, ensg=h, species=sp, n=0, raw_median=np.nan, norm_median=np.nan, values="",
                                 norm_values=""))
                continue
            v = mats[sp].loc[h]
            rows.append(dict(gene=gsym, ensg=h, species=sp, n=len(v), raw_median=float(np.median(v.values)),
                             norm_median=float(np.median(v.values * target / samp_med[sp].values)),
                             values=";".join(f"{x:.3f}" for x in v.values),
                             norm_values=";".join(f"{x:.3f}" for x in v.values * target / samp_med[sp].values)))
cmA = pd.DataFrame(rows)
cmA.to_csv(RES / "cm_adult_heart.tsv", sep="\t", index=False, float_format="%.6g")
pd.DataFrame([dict(n_norm_genes=len(G), target_median=target,
                   **{f"n_adult_{sp}": len(adult_cols(sp)) for sp in CM_FILES})]).to_csv(
    RES / "cm_normalization.tsv", sep="\t", index=False, float_format="%.6g")
print(cmA[cmA.gene.isin([TARGET, "TNNT2", "CALCRL", "CALCR"])].to_string())

# stage-by-stage raw medians of the target (all heart stages, file order)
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
    cols = [c for c in cm[sp].columns if stage_of(c)[0] == ORGAN]
    st = pd.Series({c: stage_of(c)[1] for c in cols})
    for i, s in enumerate(dict.fromkeys(st.values)):
        cc = st.index[st == s]
        traj.append(dict(species=sp, order=i, stage=s, n=len(cc), median_rpkm=float(np.median(cm[sp].loc[gid, cc])),
                         adult=s in ADULT[sp]))
pd.DataFrame(traj).to_csv(RES / "cm_stage_heart.tsv", sep="\t", index=False, float_format="%.6g")
# atlas rat adult heart median RPKM by human symbol, kept for the rat BodyMap scale check in section 2
atlas_rat = mats["rat"].median(axis=1)
atlas_rat.index = sym.reindex(atlas_rat.index).values
atlas_rat = atlas_rat[atlas_rat.index.notna() & ~atlas_rat.index.duplicated(keep=False)]
del cm, mats

# ---------------------------------------------------------------- 2. GTEx v8 vs TMS vs rat BodyMap
g, s2t = read_gtex(["Heart - Left Ventricle"])
gsym = g.drop(columns="Name").groupby("Description").sum()      # symbol-level (duplicated symbols summed)
gcols = list(s2t.index)
tpm, cpm, tmeta = read_tms_tpm("Heart")
rat = read_ratbodymap("Hrt")
pair = mgi_pairs()
rat_upper = {s.upper(): s for s in rat.index}
pair["Symbol_rat"] = pair["Symbol_mm"].str.upper().map(rat_upper)
univ = pair.dropna(subset=["Symbol_rat"])
univ = univ[univ["Symbol_hs"].isin(gsym.index) & univ["Symbol_mm"].isin(tpm.index)]
U_hs, U_mm, U_rat = univ["Symbol_hs"].tolist(), univ["Symbol_mm"].tolist(), univ["Symbol_rat"].tolist()
gr = renorm(gsym.loc[U_hs, gcols]); gr.index = U_hs
tr = renorm(tpm.loc[U_mm]); tr.index = U_hs
rr = renorm(rat.loc[U_rat]); rr.index = U_hs
# Rat BodyMap scale check. The per-sample files are labeled FPKM, but against the atlas rat adult heart RPKM their values
# rise with gene length, as read counts do. Measure that over the universe genes (mouse union-exon length as the gene
# length; genes above 1 in both), and repeat the rat rescaling after dividing each value by that length.
from scipy.stats import spearmanr
glen_u = mouse_union_lengths().reindex(U_mm).values
if np.isnan(glen_u).any():
    raise ValueError("universe genes without a mouse union-exon length")
sc = pd.DataFrame({"bodymap": rat.loc[U_rat].median(axis=1).values, "atlas": atlas_rat.reindex(U_hs).values,
                   "length": glen_u}, index=U_hs).dropna()
sc = sc[(sc.bodymap > 1) & (sc.atlas > 1)]
lr = np.log2(sc.bodymap / sc.atlas)
rr_len = renorm(rat.loc[U_rat].div(glen_u / 1000.0, axis=0)); rr_len.index = U_hs
pd.DataFrame([dict(n_genes=len(sc), rho_logratio_length=spearmanr(lr, sc.length)[0],
                   slope_log2ratio_log2length=float(np.polyfit(np.log2(sc.length), lr, 1)[0]),
                   RAMP1_rat_renorm=float(rr.loc[TARGET].median()),
                   RAMP1_rat_renorm_length_adjusted=float(rr_len.loc[TARGET].median()),
                   RAMP1_TNNT2_rat_length_adjusted=float(((rr_len.loc[TARGET] + 0.1) / (rr_len.loc["TNNT2"] + 0.1)).median()))]
             ).to_csv(RES / "ratbodymap_scale_check.tsv", sep="\t", index=False, float_format="%.6g")
mm_of = pair.set_index("Symbol_hs")["Symbol_mm"]
rat_of = pair.set_index("Symbol_hs")["Symbol_rat"]
res = []
for s in GENES:
    m, r = mm_of.get(s), rat_of.get(s)
    rec = dict(gene=s, mouse_symbol=m, rat_symbol=r, n_gtex=len(gcols), n_tms=tpm.shape[1], n_rat=rat.shape[1],
               gtex_raw=float(gsym.loc[s, gcols].median()),
               tms_raw=float(tpm.loc[m].median()) if isinstance(m, str) and m in tpm.index else np.nan,
               rat_raw=float(rat.loc[r].median()) if isinstance(r, str) and r in rat.index else np.nan)
    if s in gr.index:
        rec.update(gtex_renorm=float(gr.loc[s].median()), tms_renorm=float(tr.loc[s].median()),
                   rat_renorm=float(rr.loc[s].median()))
    res.append(rec)
bulk = pd.DataFrame(res)
bulk.to_csv(RES / "gtex_tms_rat_heart.tsv", sep="\t", index=False, float_format="%.6g")
# composition: per-sample ratio of the target to a cardiomyocyte marker (raw TPM, pseudocount 0.1), median per dataset
comp = []
for marker in ["TNNT2", "ACTC1"]:
    mt, mm = mm_of[TARGET], mm_of[marker]
    rt, rm = rat_of[TARGET], rat_of[marker]
    rec = dict(ratio=f"{TARGET}/{marker}",
               gtex=float(((gsym.loc[TARGET, gcols] + 0.1) / (gsym.loc[marker, gcols] + 0.1)).median()),
               tms=float(((tpm.loc[mt] + 0.1) / (tpm.loc[mm] + 0.1)).median()),
               rat=float(((rat.loc[rt] + 0.1) / (rat.loc[rm] + 0.1)).median()),
               gtex_renorm=float(((gr.loc[TARGET] + 0.1) / (gr.loc[marker] + 0.1)).median()))
    comp.append(rec)
# within-GTEx: does RAMP1 track cardiomyocyte or endothelial content across left ventricle samples? (Spearman)
from scipy.stats import spearmanr
cor = []
for marker in ["TNNT2", "ACTC1", "MYH7", "CDH5"]:
    rho, pval = spearmanr(gsym.loc[TARGET, gcols], gsym.loc[marker, gcols])
    cor.append(dict(gene=TARGET, marker=marker, n=len(gcols), rho=rho, p=pval))
pd.DataFrame(cor).to_csv(RES / "gtex_lv_correlations.tsv", sep="\t", index=False, float_format="%.6g")
print(pd.DataFrame(cor).to_string())
pd.DataFrame(comp).to_csv(RES / "composition_heart.tsv", sep="\t", index=False, float_format="%.6g")
print(bulk.to_string())
print(pd.DataFrame(comp).to_string())

# ---------------------------------------------------------------- 3. Brawand 2011 via Expression Atlas
cfg = (IN / "brawand" / "E-GEOD-30352-configuration.xml").read_text()
lab = dict(re.findall(r'assay_group id="(g\d+)" label="([^"]+)"', cfg))
br = pd.read_csv(IN / "brawand" / "E-GEOD-30352.tsv", sep="\t", dtype=str)
PREFIX = {"Homo sapiens": "ENSG0", "Macaca mulatta": "ENSMMUG", "Mus musculus": "ENSMUSG", "Monodelphis domestica": "ENSMODG"}
brows = []
for s in [TARGET, "TNNT2"]:
    for grp, label in lab.items():
        species, organ = label.split("; ")
        if organ != "heart" or species not in PREFIX:
            continue
        r = br[br["Gene ID"].str.startswith(PREFIX[species]) & (br["Gene Name"].str.upper() == s)]
        if len(r) > 1:
            raise ValueError(f"{s} {species}: {len(r)} rows")
        val = np.nan if r.empty or r.iloc[0][grp] == "NA" else float(r.iloc[0][grp].split(",")[2])
        brows.append(dict(gene=s, species=species, assay_group=grp, gene_id=None if r.empty else r.iloc[0]["Gene ID"],
                          median_fpkm=val))
pd.DataFrame(brows).to_csv(RES / "brawand_heart.tsv", sep="\t", index=False, float_format="%.6g")
print(pd.DataFrame(brows).to_string())

# ---------------------------------------------------------------- 4. Merkin 2012 (GSE41637) via Bgee 16.0
hm = pd.read_csv(IN / "ensembl" / "human_mouse_orthologs_ens116.tsv", sep="\t", dtype=str)
hm = hm[hm["Mouse homology type"] == "ortholog_one2one"]
comp116 = pd.read_csv(IN / "ensembl" / "Compara.116.protein_default.homologies.tsv.gz", sep="\t",
                      usecols=["gene_stable_id", "homology_type", "homology_gene_stable_id", "homology_species"],
                      dtype=str)
comp116 = comp116[comp116.homology_type == "ortholog_one2one"]
HUMAN_ID = {"RAMP1": "ENSG00000132329", "TNNT2": "ENSG00000118194", "MYH7": "ENSG00000092054", "CDH5": "ENSG00000179776"}
BGEE = {"Mus_musculus": ("mus_musculus", "mouse"), "Rattus_norvegicus": ("rattus_norvegicus", "rat"),
        "Macaca_mulatta": ("macaca_mulatta", "macaque")}
# In macaque animal 2, the library labeled heart (SRX196328) has the profile of skeletal muscle (cardiac TNNT2 near zero;
# most correlated with the skeletal muscle libraries), and the library labeled skeletal muscle (SRX196332) has that of
# heart (high TNNT2; most correlated with heart SRX196319), so the two labels are swapped here. Every heart library is
# then required to carry TNNT2 above 1,000 TPM.
SWAP = {"SRX196328": "skeletal muscle tissue", "SRX196332": "heart"}
mrows = []
for sp, (cname, e75sp) in BGEE.items():
    t = pd.read_csv(IN / "bgee" / f"{sp}_RNA-Seq_read_counts_TPM_GSE41637.tsv.gz", sep="\t",
                    usecols=["Library ID", "Gene ID", "Anatomical entity name", "TPM"])
    sw = t["Library ID"].isin(SWAP)
    if sw.any():
        t.loc[sw, "Anatomical entity name"] = t.loc[sw, "Library ID"].map(SWAP)
        print(f"NOTE: {sp}: tissue labels of {sorted(t.loc[sw, 'Library ID'].unique())} swapped")
    t = t[t["Anatomical entity name"] == "heart"]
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
            old = o2o[e75sp].get(hid)
            if old is None or old not in present:
                raise ValueError(f"{s} {sp}: neither {gid} nor {old} in Bgee heart libraries")
            print(f"NOTE: {s} {sp}: Ensembl 116 ID {gid} absent from Bgee; using Ensembl 75 ID {old}")
            gid, src = old, "Ensembl 75"
        d = t[t["Gene ID"] == gid]
        for _, r in d.iterrows():
            mrows.append(dict(gene=s, species=sp, gene_id=gid, id_source=src, library=r["Library ID"], tpm=float(r["TPM"])))
mk = pd.DataFrame(mrows).sort_values(["gene", "species", "library"])
low = mk[(mk.gene == "TNNT2") & (mk.tpm <= 1000)]
if len(low):
    raise ValueError(f"heart libraries with TNNT2 at or below 1,000 TPM:\n{low}")
mk.to_csv(RES / "merkin_bgee_heart.tsv", sep="\t", index=False, float_format="%.6g")
print(mk.groupby(["gene", "species"]).tpm.agg(["median", "count"]).to_string())
# Evidence for the macaque label swap, from the deposited labels (before the swap): TNNT2 TPM of each macaque heart and
# skeletal muscle library, and the Pearson correlations of log(1 + TPM) between these libraries over all genes.
mac = pd.read_csv(IN / "bgee" / "Macaca_mulatta_RNA-Seq_read_counts_TPM_GSE41637.tsv.gz", sep="\t",
                  usecols=["Library ID", "Gene ID", "Anatomical entity name", "TPM"])
mac = mac[mac["Anatomical entity name"].isin(["heart", "skeletal muscle tissue"])]
lab = mac.drop_duplicates("Library ID").set_index("Library ID")["Anatomical entity name"].sort_index()
wide = mac.pivot(index="Gene ID", columns="Library ID", values="TPM")[list(lab.index)]
tn_id = mk[(mk.gene == "TNNT2") & (mk.species == "Macaca_mulatta")].gene_id.iloc[0]
cor = np.log1p(wide).corr()
swc = pd.DataFrame({"deposited_label": lab, "label_used": [SWAP.get(x, lab[x]) for x in lab.index],
                    "TNNT2_tpm": wide.loc[tn_id]})
for x in lab.index:
    swc["r_" + x] = cor[x]
swc.index.name = "library"
swc.to_csv(RES / "merkin_macaque_swap_check.tsv", sep="\t", float_format="%.4f")
print(swc.to_string())
print("done")
