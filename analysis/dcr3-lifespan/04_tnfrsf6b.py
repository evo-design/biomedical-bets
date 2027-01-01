#!/usr/bin/env python3
"""Step 04: TNFRSF6B (decoy receptor 3) loss and mass-adjusted maximum lifespan: per-species table, alternative
models, independent loss events, a sister-clade test, and zoo life expectancy.

All models are PGLS on the Upham et al. 2019 time tree over species with TNFRSF6B called intact (I, PI) or lost (L):
    log10 maximum lifespan ~ log10 adult mass + log10 contig N50 + fraction of lost genes [+ extra] + lost
Lambda is fixed at the genome-wide scan's base-model estimate unless stated (ML = refitted for the model).
Outputs: results/tnfrsf6b_species.tsv, tnfrsf6b_models.tsv, tnfrsf6b_events.tsv, tnfrsf6b_contrasts.tsv,
         tnfrsf6b_orders.tsv, tnfrsf6b_summary.json
"""
import json

import numpy as np
import pandas as pd
from Bio import Phylo
from scipy import stats

import lglib as L

GENE, ENSG = "TNFRSF6B", "ENSG00000243509"
ZOO = L.DL / "vincze2022" / "data.csv"
Z447 = L.DL / "zoonomia" / "hg38.447way.scientificNames.nh.txt"
OUT = {}

W, asm = L.status_matrix()
if ENSG not in W.index:
    raise RuntimeError(f"{ENSG} not in the TOGA status matrix")
t = pd.read_csv(L.RES / "trait_species_used.tsv", sep="\t")
scan = pd.read_csv(L.RES / "scan_loss_primary.tsv.gz", sep="\t")
srow = scan[scan.ensg == ENSG].iloc[0]
summ = json.load(open(L.RES / "scan_summary.json"))
lam = summ["primary_base"]["lam"]
tree = L.load_tree()
order, C = L.prune_and_vcv(tree, t.upham_tip.tolist())
if order != t.upham_tip.tolist():
    raise RuntimeError("species order differs from the scan's")
C = C / C.diagonal().max()
t["status"] = W.loc[ENSG].reindex(t.Species).values
spt = pd.read_csv(L.WORK / "species_table_raw.tsv", sep="\t").drop_duplicates("Species").set_index("Species")
for c in ["fmat_days", "origin", "anage_family", "anage_order"]:
    t[c] = t.Species.map(spt[c]).values
y = np.log10(t.mls.values)
X0 = np.column_stack([np.ones(len(t)), np.log10(t.mass.values), t.log10N50.values, t.fracL.values])
lost = (t.status == "L").values.astype(float)
called = t.status.isin(["L", "I", "PI"]).values
glires = t.order.isin(["Rodentia", "Lagomorpha"]).values


def fit(mask=None, extra=None, g=None, lam_fixed=lam, ml=False, yv=None, X=None, tag=""):
    g = lost if g is None else g
    yv = y if yv is None else yv
    X = X0 if X is None else X
    m = called.copy() if mask is None else (called & mask)
    if extra is not None:
        m &= ~np.isnan(extra)
    idx = np.where(m)[0]
    cols = [X[idx]] + ([] if extra is None else [extra[idx][:, None]]) + [g[idx][:, None]]
    Xg = np.column_stack(cols)
    Cs = C[np.ix_(idx, idx)]
    if ml:
        r = L.pgls_ml(yv[idx], Xg, Cs)
        lam_used = r["lam"]
    else:
        lam_used = lam_fixed
        r = L.gls_fit(yv[idx], Xg, L.lambda_transform(Cs, lam_used))
    return dict(model=tag, n=len(idx), n_lost=int(g[idx].sum()), beta=r["beta"][-1], se=r["se"][-1], t=r["t"][-1],
                p=r["p"][-1], df=len(idx) - Xg.shape[1], lam=lam_used, extra_t=(r["t"][-2] if extra is not None else np.nan),
                extra_p=(r["p"][-2] if extra is not None else np.nan))


rows = [fit(tag="primary")]
if abs(rows[0]["t"] - srow.t) > 1e-4 * abs(srow.t):  # the scan table stores 6 significant digits
    raise RuntimeError(f"primary refit t {rows[0]['t']} differs from the scan's {srow.t}")
rows.append(fit(ml=True, tag="primary, lambda refitted"))
rows.append(fit(lam_fixed=1.0, tag="Brownian motion (lambda 1)"))
rows.append(fit(mask=t.best_contigN50.values >= 1e6, ml=True, tag="contig N50 >= 1 Mb"))
rows.append(fit(mask=t.order.values != "Rodentia", tag="without rodents"))
rows.append(fit(mask=~glires, tag="without rodents and lagomorphs"))
rows.append(fit(mask=t.order.values == "Rodentia", tag="rodents only"))
rows.append(fit(extra=np.log10(t.fmat_days.values.astype(float)), tag="plus female age at maturity"))
rows.append(fit(mask=(t.origin == "captivity").values, tag="captive records only"))
ul = np.where(t.status.isin(["L", "UL"]), 1.0, 0.0)
called_ul = t.status.isin(["L", "UL", "I", "PI"]).values
called_save = called.copy()
called = called_ul
rows.append(fit(g=ul, tag="uncertain losses counted as lost"))
called = called_save

# substitution rate: root-to-tip distance in the 447-way substitution-scaled tree (all tips contemporaneous)
z = Phylo.read(str(Z447), "newick")
rt = {}
for tip in z.get_terminals():
    rt.setdefault(" ".join(tip.name.split("_")[:2]), []).append(z.distance(tip))
rt = {k: float(np.mean(v)) for k, v in rt.items()}
key = t.Species.str.split().str[:2].str.join(" ")
rtt = key.map(rt)
rtt = rtt.fillna(t.binom.str.split().str[:2].str.join(" ").map(rt)).values.astype(float)
has = ~np.isnan(rtt)
r_no = fit(mask=has, ml=True, tag="species with a substitution-rate value")
r_rate = fit(mask=has, extra=np.log10(np.where(has, rtt, np.nan)), ml=True, tag="plus substitution rate")
rows += [r_no, r_rate]
base_rate = L.pgls_ml(y[has], np.column_stack([X0[has], np.log10(rtt[has])]), C[np.ix_(has, has)])
OUT["rate_species"] = int(has.sum())
OUT["rate_cov_beta"], OUT["rate_cov_p"] = float(base_rate["beta"][-1]), float(base_rate["p"][-1])

# leave one order out
loo = []
for o in sorted(set(t.order[(t.status == "L").values])):
    r = fit(mask=t.order.values != o, tag=f"without {o}")
    loo.append(dict(order=o, **{k: r[k] for k in ["n", "n_lost", "t", "p"]}))
loo = pd.DataFrame(loo).sort_values("p", ascending=False, kind="mergesort")
worst = loo.iloc[0]
rows.append(dict(model=f"worst order left out ({worst.order})", n=int(worst.n), n_lost=int(worst.n_lost), t=worst.t, p=worst.p,
                 lam=lam))
OUT["loo_order_worst"] = dict(order=worst.order, t=float(worst.t), p=float(worst.p))

# independent loss events (highest ancestor whose called descendants are all lost) and their intact sisters
tipnode = {x.name: x for x in tree.get_terminals()}
parents = {}
for cl in tree.find_clades(order="level"):
    for ch in cl.clades:
        parents[ch] = cl
st = dict(zip(t.upham_tip[called], t.status[called]))
res = dict(zip(t.upham_tip, t.resid))
calledset = set(st)
desc_cache = {}


def called_desc(node):
    if id(node) not in desc_cache:
        desc_cache[id(node)] = [x.name for x in node.get_terminals() if x.name in calledset]
    return desc_cache[id(node)]


events = {}
for tipname in [k for k, v in st.items() if v == "L"]:
    node = tipnode[tipname]
    best = node
    while node in parents:
        par = parents[node]
        if all(st[d] == "L" for d in called_desc(par)):
            best = par
            node = par
        else:
            break
    events[id(best)] = best
ev_rows = []
tip2sp = dict(zip(t.upham_tip, t.Species))
tip2order = dict(zip(t.upham_tip, t.order))
for e in events.values():
    members = called_desc(e)
    sis = [d for d in called_desc(parents[e]) if d not in set(members) and st[d] != "L"]
    ev_rows.append(dict(n_species=len(members), orders=",".join(sorted(set(tip2order[m] for m in members))),
                        species=";".join(sorted(tip2sp[m] for m in members)),
                        lost_resid=float(np.mean([res[m] for m in members])),
                        sister_n=len(sis), sister_resid=float(np.mean([res[s] for s in sis])),
                        sister_species=";".join(sorted(tip2sp[s] for s in sis)),
                        parent_n=len(called_desc(parents[e]))))
ev = pd.DataFrame(ev_rows).sort_values(["n_species", "species"], ascending=[False, True], kind="mergesort").reset_index(drop=True)
ev["diff"] = ev.lost_resid - ev.sister_resid
OUT["events"] = len(ev)
OUT["event_sizes"] = ev.n_species.tolist()
OUT["events_sharing_sister"] = int(ev.sister_species.duplicated(keep=False).sum())

# Independent sister contrasts. Several events have the same intact sister species (for example moles, shrews, and
# the solenodon all have the hedgehog as their only intact relative), and some sister sets are nested in others, so
# the 19 event-sister differences are not independent. Events with the same intact sister set are pooled into one
# contrast (the loss side is the mean of the event means), and contrasts are formed from the inside of the tree
# outward (smallest parent clade first), each dropping from its sister set the species already used by a contrast
# nested in it, so that every species enters at most one contrast.
spres = dict(zip(t.Species, t.resid))
con = {}
for x in ev.itertuples():
    cg = con.setdefault(x.sister_species, dict(events=[], lost_means=[], size=0))
    cg["events"].append(x.species)
    cg["lost_means"].append(x.lost_resid)
    cg["size"] = max(cg["size"], x.parent_n)
used, ct_rows = set(), []
for sis_key, cg in sorted(con.items(), key=lambda kv: (kv[1]["size"], kv[0])):
    sis = [s for s in sis_key.split(";") if s not in used]
    lost_sp = [m for e_ in cg["events"] for m in e_.split(";")]
    used |= set(sis) | set(lost_sp)
    if not sis:
        print(f"WARNING: contrast for {cg['events']} has no unused sister species; dropped", flush=True)
        continue
    ct_rows.append(dict(n_events=len(cg["events"]), n_lost=len(lost_sp), lost_events=" | ".join(cg["events"]),
                        lost_resid=float(np.mean(cg["lost_means"])), sister_n=len(sis),
                        sister_n_all=len(sis_key.split(";")), sister_species=";".join(sis),
                        sister_resid=float(np.mean([spres[s] for s in sis]))))
ct = pd.DataFrame(ct_rows).sort_values(["n_lost", "lost_events"], ascending=[False, True], kind="mergesort")
ct["diff"] = ct.lost_resid - ct.sister_resid
ct.to_csv(L.RES / "tnfrsf6b_contrasts.tsv", sep="\t", index=False, float_format="%.6g")
nneg = int((ct["diff"] < 0).sum())
OUT["contrasts"] = len(ct)
OUT["contrasts_pooled"] = int((ct.n_events > 1).sum())
OUT["contrasts_sister_trimmed"] = int((ct.sister_n < ct.sister_n_all).sum())
OUT["sister_lower"] = nneg
OUT["sign_p"] = float(stats.binomtest(nneg, len(ct), 0.5, alternative="greater").pvalue)
OUT["wilcoxon_p"] = float(stats.wilcoxon(ct["diff"], alternative="less").pvalue)
# leave one event out
leo = []
for i, e in ev.iterrows():
    drop = set(e.species.split(";"))
    r = fit(mask=~t.Species.isin(drop).values, tag="")
    leo.append(r["p"])
ev["p_without_event"] = leo
iw = int(np.argmax(leo))
rows.append(dict(model=f"worst loss event left out ({ev.species[iw].split(';')[0]})", n=np.nan, n_lost=np.nan,
                 t=np.nan, p=leo[iw], lam=lam))
OUT["loo_event_worst_p"] = float(leo[iw])
OUT["loo_event_worst_species"] = ev.species[iw]
ev.to_csv(L.RES / "tnfrsf6b_events.tsv", sep="\t", index=False, float_format="%.6g")

# zoo life expectancy (Vincze et al. 2022), matched to TOGA species
v = pd.read_csv(ZOO)
v["binom"] = v.Species.str.replace("_", " ")
v["mass"] = v[["FemaleMeanMass", "MaleMeanMass"]].mean(axis=1)
key1 = t.set_index("binom")
key2 = t.dropna(subset=["anage_name"]).set_index("anage_name")
vm = []
for r in v.itertuples():
    if r.binom in key1.index:
        sp = key1.loc[r.binom, "Species"]
    elif r.binom in key2.index:
        sp = key2.loc[r.binom, "Species"]
    else:
        continue
    if pd.notna(r.lifeexp) and r.lifeexp > 0 and pd.notna(r.mass):
        vm.append(dict(Species=sp, lifeexp=r.lifeexp, zmass=r.mass))
vm = pd.DataFrame(vm).drop_duplicates("Species")
zt = t.merge(vm, on="Species", how="inner")
zidx = t.Species.isin(set(zt.Species)).values
zy = np.full(len(t), np.nan)
zX = X0.copy()
mp = dict(zip(zt.Species, zip(zt.lifeexp, zt.zmass)))
for i, s in enumerate(t.Species):
    if s in mp:
        zy[i] = np.log10(mp[s][0])
        zX[i, 1] = np.log10(mp[s][1])
rz = fit(mask=zidx, yv=zy, X=zX, ml=True, tag="zoo life expectancy")
rows.append(rz)

models = pd.DataFrame(rows)
models.to_csv(L.RES / "tnfrsf6b_models.tsv", sep="\t", index=False, float_format="%.6g")
print(models.to_string())

# per-species table and order / family counts
t["lifespan_ratio"] = 10 ** t.resid
keep = ["Species", "common", "order", "anage_family", "status", "mls", "mass", "resid", "lifespan_ratio", "best_contigN50",
        "upham_tip"]
t[keep].sort_values(["order", "Species"], kind="mergesort").to_csv(L.RES / "tnfrsf6b_species.tsv", sep="\t", index=False,
                                                                    float_format="%.6g")
c = t[called]
oc = c.groupby("order").status.agg(called="size", lost=lambda s: int((s == "L").sum())).reset_index()
oc.to_csv(L.RES / "tnfrsf6b_orders.tsv", sep="\t", index=False)
rod = c[c.order == "Rodentia"]
HYST = {"Bathyergidae", "Caviidae", "Chinchillidae", "Dasyproctidae", "Dinomyidae", "Erethizontidae", "Hystricidae",
        "Myocastoridae", "Octodontidae", "Thryonomyidae", "Heterocephalidae", "Capromyidae", "Echimyidae", "Ctenomyidae",
        "Abrocomidae", "Cuniculidae", "Petromuridae"}
hy = rod[rod.anage_family.isin(HYST)]
OUT.update(n_called=int(called.sum()), n_lost=int(lost[called].sum()),
           lost_shorter=int(((t.status == "L") & (t.resid < 0)).sum()),
           intact_shorter=int((t.status.isin(["I", "PI"]) & (t.resid < 0)).sum()),
           n_intact=int(t.status.isin(["I", "PI"]).sum()),
           median_ratio_lost=float(np.median(10 ** t.resid[t.status == "L"])),
           median_ratio_intact=float(np.median(10 ** t.resid[t.status.isin(["I", "PI"])])),
           rodents_called=len(rod), rodents_lost=int((rod.status == "L").sum()),
           hystricognath_called=len(hy), hystricognath_lost=int((hy.status == "L").sum()),
           nonhyst_rodents_called=int(len(rod) - len(hy)), nonhyst_rodents_lost=int((rod.status == "L").sum() - (hy.status == "L").sum()),
           orders_with_loss=int((oc.lost > 0).sum()), ul_species=int((t.status == "UL").sum()),
           zoo_species=int(rz["n"]), zoo_lost=int(rz["n_lost"]))
print(json.dumps(OUT, indent=1))
json.dump(OUT, open(L.RES / "tnfrsf6b_summary.json", "w"), indent=1, sort_keys=True)
