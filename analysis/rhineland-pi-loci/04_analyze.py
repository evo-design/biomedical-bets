"""Step 4: the tests behind the page. Reads results/ tables from step 2, the aligned summary-statistic rows from step 3,
and the Open Targets and GWAS Catalog extracts from step 1. Writes small tables to results/.

  signatures   strand ambiguity, flip consistency, problem regions, and coding content of RONLY23 against CTRL
  frequency    allele frequency in the complete-sample statistics against gnomAD; implied sample size
  subset       allele-frequency shift in the two PI species with the fewest measured participants, against the
               variants' effects on those species; the same in three low-n non-PI species
  replication  species-matched replication in CLSA and GCKD at half the discovery effect
  why PI       species with many missing measurements carry more RONLY23-led credible sets
  reach        Open Targets credible sets, locus-to-gene scores, evidence and colocalizations; GWAS Catalog rows
  faquih       a second Rhineland GWAS (Faquih 2026) against GCKD (Schlosser 2023): frequency-discordant
               low-frequency catalog leads
"""
import gzip
import hashlib
import json
import time
import urllib.request

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu, binomtest, norm, spearmanr

from common import RES, WORK, REG, VEP, studies, write_tsv

st = studies()
nmap = dict(zip(st.accession, st.n))
pi = pd.read_csv(RES / "rare_pi_leads.tsv", sep="\t")
ron = pi[pi["sub"] != "both"].copy()
ctrl = pd.read_csv(RES / "ctrl.tsv", sep="\t")
rare = pd.read_csv(RES / "rare_leads.tsv", sep="\t")
pictrl = pd.read_csv(RES / "pictrl.tsv", sep="\t")
E = pd.read_csv(WORK / "ebi_aligned.tsv.gz", sep="\t")
LOWN = {"GCST90830330": "PI 18:0/18:3", "GCST90830334": "PI 18:0/22:4"}
COMPLETE = ["GCST90829960", "GCST90829987"]
summary = {}

# ============================================================================================ signatures
def alleles(v):
    c, p, r, a = v.split("_")
    return c, int(p), r, a


for d in (ron, ctrl):
    d["ambig"] = [{alleles(v)[2], alleles(v)[3]} in ({"A", "T"}, {"C", "G"}) for v in d.leadVariantId]
pos = pd.concat([ron[["leadVariantId"]], ctrl[["leadVariantId"]]]).drop_duplicates()
want = {}
for v in pos.leadVariantId:
    c, p, _, _ = alleles(v)
    want.setdefault("chr" + c, []).append((p, v))
flags = {v: dict(segdup=False, blacklist=False, lowcplx50=False, umap_nonunique=True) for v in pos.leadVariantId}


def scan(path, cchr, cs, ce, flag, pad=0, filt=None):
    with gzip.open(path, "rt") as fh:
        for ln in fh:
            if ln.startswith("track") or ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            if f[cchr] not in want or (filt and not filt(f)):
                continue
            s, e = int(f[cs]), int(f[ce])
            for p, v in want[f[cchr]]:
                if s - pad <= p - 1 < e + pad:          # 1-based position inside a 0-based half-open interval
                    flags[v][flag] = (flag != "umap_nonunique")


scan(REG / "genomicSuperDups.txt.gz", 1, 2, 3, "segdup")
scan(REG / "hg38-blacklist.v2.bed.gz", 0, 1, 2, "blacklist")
scan(REG / "rmsk.txt.gz", 5, 6, 7, "lowcplx50", pad=50, filt=lambda f: f[11] in ("Simple_repeat", "Low_complexity"))
scan(REG / "k100.umap.bed.gz", 0, 1, 2, "umap_nonunique")
fl = pd.DataFrame(flags).T
fl["any_region"] = fl.any(axis=1)
for d in (ron, ctrl):
    for k in fl.columns:
        d[k] = fl.loc[d.leadVariantId, k].values
sig = []
for name, col in [("strand-ambiguous (A/T or C/G)", "ambig"), ("segmental duplication", "segdup"),
                  ("ENCODE blacklist", "blacklist"), ("simple repeat or low complexity within 50 bp", "lowcplx50"),
                  ("not uniquely mappable (Umap k100)", "umap_nonunique"), ("any problem region", "any_region"),
                  ("coding or splice-site variant", "coding")]:
    a1, n1, a0, n0 = int(ron[col].sum()), len(ron), int(ctrl[col].sum()), len(ctrl)
    p = fisher_exact([[a1, n1 - a1], [a0, n0 - a0]], alternative="greater")[1]
    sig.append(dict(feature=name, key=col, ronly=a1, n_ronly=n1, ctrl=a0, n_ctrl=n0, p_greater=p,
                    ratio=(a1 / n1) / (a0 / n0) if a0 else np.nan))
sig = pd.DataFrame(sig)
write_tsv(sig, "signatures.tsv")
ron["flip_consistent"] = (ron.file_af - (1 - ron.gn)).abs() < (ron.file_af - ron.gn).abs()
ron["sign_concordant"] = np.sign(ron.beta_lead) == np.sign(np.log(ron.file_af / ron.gn))
summary.update(flip_consistent=int(ron.flip_consistent.sum()), sign_concordant=int(ron.sign_concordant.sum()),
               sign_p=binomtest(int(ron.sign_concordant.sum()), len(ron), 0.5).pvalue,
               excess_positive=int(((ron["sub"] == "EXCESS") & (ron.beta_lead > 0)).sum()),
               coding_excess=int(ron[ron["sub"] == "EXCESS"].coding.sum()),
               coding_deficit=int(ron[ron["sub"] == "DEFICIT"].coding.sum()))

# ============================================================================================ frequency
lc = E[(E.read == "lown_complete") & E.accession.isin(COMPLETE)]
caf = lc.groupby("variant").af.mean()
ctrl["file_af"] = ctrl.leadVariantId.map(caf)
# minor-allele frequencies, so that a palindromic control reported on the other strand is compared like for like
ctrl["fold_gnomad"] = np.minimum(ctrl.file_af, 1 - ctrl.file_af) / np.minimum(ctrl.gn, 1 - ctrl.gn)
assert ((pi.file_af < 0.5) & (pi.gn < 0.5)).all()
pts = pd.concat([pi[["leadVariantId", "file_af", "gn", "fold_gnomad", "n_ratio", "sub", "canon_genes", "aa"]],
                 ctrl[["leadVariantId", "file_af", "gn", "fold_gnomad", "canon_genes"]].assign(sub="CTRL")])
write_tsv(pts.sort_values(["sub", "leadVariantId"]), "frequency_points.tsv")
for s in ("EXCESS", "DEFICIT", "both", "CTRL"):
    x = pts[pts["sub"] == s].fold_gnomad
    summary[f"fold_{s}_min"], summary[f"fold_{s}_max"], summary[f"n_{s}"] = x.min(), x.max(), len(x)
summary["ctrl_within_067_15"] = int(ctrl.fold_gnomad.between(0.67, 1.5).sum())
summary["nratio_ronly_min"], summary["nratio_ronly_max"] = ron.n_ratio.min(), ron.n_ratio.max()
summary["nratio_both_min"], summary["nratio_both_max"] = pi[pi["sub"] == "both"].n_ratio.min(), pi[pi["sub"] == "both"].n_ratio.max()
summary["ronly_ambig_absent_1000g"] = None

# ============================================================================================ subset signature
def afshift(variants, group):
    out = []
    sub = E[(E.read == "lown_complete") & E.variant.isin(variants)]
    for v, d in sub.groupby("variant"):
        comp = d[d.accession.isin(COMPLETE)].af
        if len(comp) < 2:
            continue
        fc = comp.mean()
        for r in d[d.accession.isin(LOWN)].itertuples():
            out.append(dict(group=group, variant=v, accession=r.accession, species=LOWN[r.accession], z=r.beta / r.se,
                            af=r.af, af_complete=fc, log_ratio=np.log(r.af / fc)))
    return out


S = pd.DataFrame(afshift(ron.leadVariantId, "RONLY23") + afshift(pictrl.leadVariantId, "PICTRL") +
                 afshift(ctrl.leadVariantId, "CTRL"))
S["sub"] = S.variant.map(dict(zip(ron.leadVariantId, ron["sub"])))
S["beta_lead"] = S.variant.map(dict(zip(ron.leadVariantId, ron.beta_lead)))
write_tsv(S.sort_values(["group", "variant", "accession"]), "subset_shift_points.tsv")
for acc, lab in LOWN.items():
    a = S[(S.group == "RONLY23") & (S.accession == acc)]
    c = S[(S.group == "CTRL") & (S.accession == acc)]
    k = lab.split()[1].replace(":", "").replace("/", "_")
    summary[f"shift_{k}_median_log"] = a.log_ratio.median()
    summary[f"shift_{k}_median_fold"] = float(np.exp(a.log_ratio.median()))
    summary[f"shift_{k}_median_absz"] = a.z.abs().median()
    summary[f"shift_{k}_ctrl_median_log"] = c.log_ratio.median()
    summary[f"shift_{k}_mwu_abs_p"] = mannwhitneyu(a.log_ratio.abs(), c.log_ratio.abs(), alternative="greater").pvalue
    summary[f"shift_{k}_excess_median_fold"] = float(np.exp(a[a["sub"] == "EXCESS"].log_ratio.median()))
    summary[f"shift_{k}_deficit_median_fold"] = float(np.exp(a[a["sub"] == "DEFICIT"].log_ratio.median()))
summary["shift_ronly_max_absz"] = S[S.group == "RONLY23"].z.abs().max()
summary["shift_pictrl_max_abslog"] = S[S.group == "PICTRL"].log_ratio.abs().max()
summary["shift_ronly_n_absz_ge4"] = int((S[S.group == "RONLY23"].z.abs() >= 4).sum())
# per-variant mean shift across the two low-n PI species, against the lead PI effect
pv = S[S.group == "RONLY23"].groupby("variant").agg(log_ratio=("log_ratio", "mean"), beta_lead=("beta_lead", "first"))
r = spearmanr(pv.log_ratio, pv.beta_lead)
summary["shift_beta_spearman"], summary["shift_beta_spearman_p"] = r.correlation, r.pvalue
summary["shift_sign_agree"] = int((np.sign(pv.log_ratio) == np.sign(pv.beta_lead)).sum())
# three low-n non-PI species
N = E[E.read == "lown_nonpi"]
nonpi_rows = []
for acc, d in N.groupby("accession"):
    y = []
    for r in d.itertuples():
        if r.variant in caf.index:
            y.append(dict(group="RONLY23" if r.variant in set(ron.leadVariantId) else "CTRL", variant=r.variant,
                          log_ratio=np.log(r.af / caf[r.variant]), z=r.beta / r.se))
    y = pd.DataFrame(y)
    a, c = y[y.group == "RONLY23"], y[y.group == "CTRL"]
    nonpi_rows.append(dict(accession=acc, species=d.species.iloc[0], n=nmap[acc], ronly_median_abs=a.log_ratio.abs().median(),
                           ctrl_median_abs=c.log_ratio.abs().median(),
                           ratio=a.log_ratio.abs().median() / c.log_ratio.abs().median(),
                           mwu_p=mannwhitneyu(a.log_ratio.abs(), c.log_ratio.abs(), alternative="greater").pvalue,
                           ronly_median_absz=a.z.abs().median()))
nonpi = pd.DataFrame(nonpi_rows).sort_values("n")
write_tsv(nonpi, "subset_shift_nonpi.tsv")

# ============================================================================================ replication
L = E[E.read == "species"]
R = E[E.read == "replication"]
groups = {**{v: "RONLY23" for v in ron.leadVariantId}, **{v: "PICTRL" for v in pictrl.leadVariantId}}
pairs = []
for v, g in groups.items():
    lv = L[L.variant == v]
    for coh in ("CLSA", "GCKD"):
        rv = R[(R.variant == v) & (R.cohort == coh)]
        for r in lv.itertuples():
            if r.p >= 1e-6:
                continue
            m = rv[rv.species == r.species]
            rec = dict(group=g, variant=v, cohort=coh, species=r.species, beta_L=r.beta, p_L=r.p, present=len(m) > 0)
            if len(m):
                x = m.iloc[0]
                maf = min(x.af, 1 - x.af)
                zexp = 0.5 * abs(r.beta) * np.sqrt(2 * maf * (1 - maf) * nmap[x.accession])
                rec.update(af_rep=x.af, n_rep=nmap[x.accession], zexp=zexp, testable=bool(maf >= 0.005 and zexp >= 4),
                           z_rep=x.beta / x.se, signed_z=np.sign(r.beta) * x.beta / x.se, p_rep=x.p,
                           rep=bool(x.p < 1e-3 and np.sign(x.beta) == np.sign(r.beta)))
            pairs.append(rec)
P = pd.DataFrame(pairs)
write_tsv(P.sort_values(["group", "variant", "cohort", "species"]), "replication_pairs.tsv")
Z = norm.isf(1e-3 / 2)
T = P[(P.present) & (P.testable == True)]
for coh in ("CLSA", "GCKD"):
    a = T[(T.group == "RONLY23") & (T.cohort == coh)]
    per = a.groupby("variant").agg(zexp_max=("zexp", "max"), rep=("rep", "any"), mean_signed_z=("signed_z", "mean"))
    summary[f"rep_{coh}_variants"] = len(per)
    summary[f"rep_{coh}_pairs"] = len(a)
    summary[f"rep_{coh}_observed"] = int(per.rep.sum())
    summary[f"rep_{coh}_expected"] = float(norm.sf(Z - per.zexp_max).sum())
    summary[f"rep_{coh}_mean_signed_z"] = float(per.mean_signed_z.mean())
    summary[f"rep_{coh}_min_signed_z"] = float(per.mean_signed_z.min())
    summary[f"rep_{coh}_max_signed_z"] = float(per.mean_signed_z.max())
    summary[f"rep_{coh}_zexp_mean"] = float(a.zexp.mean())
    m = P[(P.variant == "19_54171328_C_T") & (P.cohort == coh) & (P.present)]
    for r in m.itertuples():
        summary[f"mboat7_{coh}_{r.species.replace(':', '').replace('/', '_')}_z"] = r.signed_z
# the same rule applied to the other (common) PI loci, as a check of how well real PI loci transfer across platforms
for coh in ("CLSA", "GCKD"):
    a = T[(T.group == "PICTRL") & (T.cohort == coh)]
    per = a.groupby("variant").agg(zexp_max=("zexp", "max"), rep=("rep", "any"))
    summary[f"rep_pictrl_{coh}_variants"] = len(per)
    summary[f"rep_pictrl_{coh}_observed"] = int(per.rep.sum())
    summary[f"rep_pictrl_{coh}_expected"] = float(norm.sf(Z - per.zexp_max).sum())
tp = T[T.group == "PICTRL"].groupby("variant").rep.any()
summary["rep_pictrl_testable_variants"] = int(len(tp))
summary["rep_pictrl_testable_replicated"] = int(tp.sum())
pp = P[(P.group == "PICTRL") & (P.present)].groupby("variant").rep.any()
summary["rep_pictrl_discovery_variants"] = int(len(pp))
summary["rep_pictrl_any_replicated"] = int(pp.sum())
summary["rep_ronly_variants_any"] = int(T[T.group == "RONLY23"].variant.nunique())
summary["ronly_present_clsa"] = int(R[(R.cohort == "CLSA") & R.variant.isin(ron.leadVariantId)].variant.nunique())
# allele frequencies of RONLY23 in CLSA against gnomAD
cl = R[(R.cohort == "CLSA") & R.variant.isin(ron.leadVariantId)].groupby("variant").af.median()
ca = ron.set_index("leadVariantId")[["gn", "file_af", "sub"]].join(cl.rename("clsa_af"))
ca["clsa_fold"] = ca.clsa_af / ca.gn
write_tsv(ca.reset_index().sort_values("leadVariantId"), "clsa_frequency.tsv")
pres = ca[ca.clsa_af.notna()]
summary["clsa_present"] = len(pres)
summary["clsa_within_067_15"] = int(pres.clsa_fold.between(0.67, 1.5).sum())
summary["clsa_excess_absent"] = int(((ca["sub"] == "EXCESS") & ca.clsa_af.isna()).sum())
ex = pres[pres["sub"] == "EXCESS"]
summary["clsa_excess_af_min"], summary["clsa_excess_af_max"] = ex.clsa_af.min(), ex.clsa_af.max()
summary["clsa_excess_land_af_min"], summary["clsa_excess_land_af_max"] = ex.file_af.min(), ex.file_af.max()

# ============================================================================================ why PI
cs = pd.read_csv(WORK / "ot_lipid_cs.tsv.gz", sep="\t", dtype={"pubmedId": str})
lm = st[(st.pmid == "42069741") & st.trait.str.contains("Model 1", regex=False)].copy()
lm["klass"] = lm.trait.str.extract(r"^([A-Za-z\- ]+)")[0].str.strip()
lm["PI"] = lm.trait.str.startswith("Phosphatidylinositol")
hit = set(cs[cs.leadVariantId.isin(ron.leadVariantId)].studyId)
lm["hit"] = lm.accession.isin(hit)
lm["low"] = lm.n < 6000
whypi = []
for lab, d in (("all", lm), ("non-PI", lm[~lm.PI]), ("PI", lm[lm.PI])):
    a, b = d[d.low], d[~d.low]
    o, p = fisher_exact([[a.hit.sum(), len(a) - a.hit.sum()], [b.hit.sum(), len(b) - b.hit.sum()]])
    whypi.append(dict(species=lab, low_hit=int(a.hit.sum()), low_n=len(a), high_hit=int(b.hit.sum()), high_n=len(b),
                      odds_ratio=o, p=p))
write_tsv(pd.DataFrame(whypi), "why_pi.tsv")
cls = lm.groupby("klass").agg(species=("accession", "size"), median_n=("n", "median"), hit=("hit", "sum")).reset_index()
write_tsv(cls.sort_values("median_n"), "class_median_n.tsv")
write_tsv(lm[["accession", "trait", "klass", "n", "PI", "hit"]].sort_values("accession"), "species_n_hits.tsv")
summary["pi_class_median_n"] = float(cls[cls.klass == "Phosphatidylinositols"].median_n.iloc[0])
summary["n_classes"] = len(cls)
summary["pi_class_rank_lowest"] = int((cls.median_n < summary["pi_class_median_n"]).sum()) + 1

# ============================================================================================ reach
led = pd.read_csv(WORK / "ot_reach_led.tsv.gz", sep="\t", dtype={"pubmedId": str})
led = led[led.leadVariantId.isin(ron.leadVariantId)]
summary["ot_cs_led"] = len(led)
summary["ot_cs_led_landstra"] = int((led.pubmedId == "42069741").sum())
summary["ot_cs_led_qtl"] = int(led.publicationFirstAuthor.isna().sum())
l2g = pd.read_csv(WORK / "ot_reach_l2g.tsv.gz", sep="\t")
l2g = l2g[l2g.credibleSetId.isin(led.id)]
top = l2g.sort_values(["credibleSetId", "score", "geneId"], ascending=[True, False, True]).groupby("credibleSetId").head(1)
top = top.merge(led[["id", "leadVariantId"]], left_on="credibleSetId", right_on="id")
summary["ot_cs_with_l2g"] = int(top.credibleSetId.nunique())
summary["ot_cs_top_l2g_ge05"] = int((top.score >= 0.5).sum())
lg = top.groupby("leadVariantId").apply(lambda d: pd.Series(dict(
    top_gene=d.sort_values(["score", "approvedSymbol"], ascending=[False, True]).approvedSymbol.iloc[0],
    max_score=d.score.max(), n_cs=len(d))), include_groups=False).reset_index()
lg = lg.merge(ron[["leadVariantId", "sub", "canon_genes", "aa"]], on="leadVariantId").sort_values("max_score", ascending=False)
write_tsv(lg, "l2g_by_lead.tsv")
ev = pd.read_csv(WORK / "ot_reach_evidence.tsv.gz", sep="\t")
ev = ev[ev.studyLocusId.isin(led.id)]
summary["ot_evidence_rows"] = len(ev)
summary["ot_evidence_targets"] = int(ev.targetId.nunique())
summary["ot_evidence_targets_ge05"] = int(ev[ev.score >= 0.5].targetId.nunique())
co = pd.read_csv(WORK / "ot_reach_coloc.tsv.gz", sep="\t")
ids = set(led[led.pubmedId == "42069741"].id)
co = co[co.leftLocusId.isin(ids) | co.rightLocusId.isin(ids)]
strong = co[(co.h4 >= 0.8) | (co.clpp >= 0.01)]
sq = strong[strong.rightStudyType != "gwas"]
lid = dict(zip(led.id, led.leadVariantId))
sq_leads = {lid.get(a) or lid.get(b) for a, b in zip(sq.leftLocusId, sq.rightLocusId)}
summary["ot_coloc_strong_qtl"] = len(sq)
summary["ot_coloc_strong_qtl_leads"] = len(sq_leads - {None})
gc = pd.read_csv(WORK / "gc_assoc_subset.tsv.gz", sep="\t", dtype=str)
cp = {f"{v.split('_')[0]}_{v.split('_')[1]}": v for v in ron.leadVariantId}
g = gc[gc.cp.isin(cp)]
summary["gc_rows"] = len(g)
summary["gc_variants"] = int(g.cp.nunique())
summary["gc_rows_other_studies"] = int((g.PUBMEDID != "42069741").sum())

# ============================================================================================ Faquih vs Schlosser
gc["raf"] = pd.to_numeric(gc["RISK ALLELE FREQUENCY"], errors="coerce")
sel = gc[gc.PUBMEDID.isin(["42426908", "37277652"])].copy()
sel = sel[(sel.raf <= 0.05) | (sel.raf >= 0.95)]
sel["ra"] = sel["STRONGEST SNP-RISK ALLELE"].str.split("-").str[-1]
sel = sel[sel.SNPS.str.match(r"^rs\d+$", na=False) & sel.ra.isin(list("ACGT"))].drop_duplicates(["PUBMEDID", "SNPS"])
rsids = sorted(set(sel.SNPS))
res = []
for i in range(0, len(rsids), 150):
    chunk = rsids[i:i + 150]
    cp_ = VEP / f"vep_ids_{hashlib.sha1(','.join(chunk).encode()).hexdigest()[:16]}.json"
    if cp_.exists():
        d = json.loads(cp_.read_text())
    else:
        req = urllib.request.Request("https://rest.ensembl.org/vep/human/id?af_gnomade=1&af_gnomadg=1",
                                     data=json.dumps({"ids": chunk}).encode(),
                                     headers={"Content-Type": "application/json", "Accept": "application/json",
                                              "User-Agent": "generic-research-client/1.0"})
        with urllib.request.urlopen(req, timeout=300) as fh:
            d = json.load(fh)
        cp_.write_text(json.dumps(d))
        time.sleep(1.5)
    res.extend(d)
fr = {}
for d in res:
    for cvar in d.get("colocated_variants", []) or []:
        if cvar.get("id") == d.get("id") and cvar.get("frequencies"):
            fr[d["id"]] = cvar["frequencies"]


def nfe(x):
    v = x.get("gnomadg_nfe")
    return v if v is not None else x.get("gnomade_nfe")


def gnomad_nfe(rid, allele):
    f = fr.get(rid, {})
    if allele in f and nfe(f[allele]) is not None:
        return nfe(f[allele])
    others = [nfe(x) for a, x in f.items() if a != allele]
    others = [o for o in others if o is not None]
    return 1 - sum(others) if others else np.nan


sel["gn"] = [gnomad_nfe(a, b) for a, b in zip(sel.SNPS, sel.ra)]
# compare minor allele frequencies, so that a variant reported by its major allele is judged on the same scale
sel["log2_ratio"] = np.log2(np.minimum(sel.raf, 1 - sel.raf).clip(1e-6) / np.minimum(sel.gn, 1 - sel.gn).clip(1e-6))
sel["discordant"] = sel.log2_ratio.abs() > 1
sel = sel[sel.gn.notna()]
write_tsv(sel[["PUBMEDID", "SNPS", "MAPPED_GENE", "DISEASE/TRAIT", "raf", "gn", "log2_ratio", "discordant"]]
          .sort_values(["PUBMEDID", "SNPS"]), "faquih_schlosser_lowfreq.tsv")
for pm, k in (("42426908", "faquih"), ("37277652", "schlosser")):
    x = sel[sel.PUBMEDID == pm]
    summary[f"{k}_lowfreq"], summary[f"{k}_discordant"] = len(x), int(x.discordant.sum())

write_tsv(ron.sort_values(["sub", "leadVariantId"]), "ronly23.tsv")
# reported sample sizes (GWAS Catalog initial sample) of the summary statistics that were read, for 05_numbers.py
used = pd.read_csv(RES / "ebi_read_log.tsv", sep="\t")
used = sorted(used[used.status == "ok"].accession.unique())
write_tsv(pd.DataFrame({"accession": used, "n": [int(nmap[a]) for a in used]}), "study_n.tsv")
summary = {k: v for k, v in summary.items() if v is not None}
json.dump({k: (float(v) if isinstance(v, (np.floating, float)) else int(v) if isinstance(v, (np.integer, int)) else v)
           for k, v in summary.items()}, open(RES / "summary.json", "w"), indent=1, sort_keys=True)
print(sig.to_string(index=False))
print(nonpi.to_string(index=False))
print(pd.DataFrame(whypi).to_string(index=False))
print(lg.head(12).to_string(index=False))
for k, v in sorted(summary.items()):
    print(k, v)
