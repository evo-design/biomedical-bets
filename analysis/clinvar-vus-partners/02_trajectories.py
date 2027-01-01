"""Follow pairs of uncertain ClinVar submissions across monthly releases, and run the broader test.

    python3 analysis/clinvar-vus-partners/02_trajectories.py

Paired cohorts (baseline -> middle -> end; COHORTS in common.py):
  baseline  aggregate "Uncertain significance" at two stars ("criteria provided, multiple submitters, no
            conflicts"), NumberSubmitters 2, one gene symbol, germline origin, and exactly two eligible submissions
            (clinical testing with assertion criteria), both uncertain and from two different submitter names.
  middle    aggregate starts with "Conflicting"; one of the two submissions (the first mover) is now in the
            pathogenic (P) or benign (B) family and eligible, the other (the partner) is still uncertain and eligible.
  end       the partner's family: same direction as the first mover (followed), the other family (opposite),
            still uncertain, or unavailable (withdrawn, no longer eligible, or another class).
Controls: baseline pairs in which both submissions were still uncertain at the middle release and the aggregate was
still uncertain; each submission's family at the end gives the base rate of moves to P and to B.
Broader test (BROAD): every GRCh38 single-nucleotide variant with a conflicting aggregate at the start whose eligible
clinical submissions include at least one uncertain call and calls in exactly one of the P and B families; each
uncertain submission is followed to the end release.

Writes results/events.tsv, results/cohort_outcomes.tsv, results/controls.tsv, results/matched_controls.tsv,
results/broad.tsv and results/summary.json.
"""
import json
import re

import numpy as np
import pandas as pd

from common import B_TERMS, BROAD, COHORTS, GROUP_RX, NO_CRITERIA, P_TERMS, PQ, RES, SNAPSHOTS

RES.mkdir(exist_ok=True)
FAM = {**{t: "P" for t in P_TERMS}, **{t: "B" for t in B_TERMS}, "uncertain significance": "V"}


def load(month):
    vs = pd.read_parquet(PQ / f"{month}_vs.parquet")
    vs = vs.drop_duplicates("VariationID")  # GRCh38 rows; one per VariationID
    ss = pd.read_parquet(PQ / f"{month}_ss.parquet")
    ss["root"] = ss.SCV.str.split(".").str[0]
    ss["ver"] = pd.to_numeric(ss.SCV.str.split(".").str[1], errors="coerce")
    ss["fam"] = ss.ClinicalSignificance.str.strip().str.lower().map(FAM).fillna("O")
    clin = ss.CollectionMethod.str.contains("clinical testing", case=False, regex=False)
    crit = ~ss.ReviewStatus.str.lower().isin(NO_CRITERIA)
    ss["elig"] = clin & crit
    ss["group"] = ss.Submitter.str.contains(GROUP_RX.pattern, case=False, regex=True)
    ss = ss.drop_duplicates(["VariationID", "root"])
    print(f"{month}: {len(vs)} variants, {len(ss)} submissions", flush=True)
    return vs, ss


def grp(name):
    """Normalized submitter name, with the corporate group's names merged into one."""
    x = re.sub(r"\s+", " ", re.sub(r"[^a-z0-9 ]", " ", str(name).lower())).strip()
    return "GROUP" if GROUP_RX.search(x) else x


def cohort(b, m, e, R):
    vsB, ssB = R[b]
    vsM, ssM = R[m]
    vsE, ssE = R[e]
    base = vsB[(vsB.ClinicalSignificance == "Uncertain significance")
               & (vsB.ReviewStatus == "criteria provided, multiple submitters, no conflicts")
               & (vsB.NumberSubmitters == "2")
               & ~vsB.GeneSymbol.str.contains(r"[;,|]", regex=True) & (vsB.GeneSymbol.str.len() > 0)
               & (vsB.GeneSymbol != "-")
               & vsB.OriginSimple.str.contains("germline", case=False, regex=False)]
    s = ssB[ssB.VariationID.isin(base.VariationID) & ssB.elig & (ssB.fam == "V")]
    g = s.groupby("VariationID").agg(n=("root", "size"), nsub=("Submitter", "nunique"))
    ok = g[(g.n == 2) & (g.nsub == 2)].index
    pairs = s[s.VariationID.isin(ok)].sort_values(["VariationID", "root"])
    gene = base.set_index("VariationID").GeneSymbol
    mid = ssM[["VariationID", "root", "fam", "elig", "ver"]].rename(
        columns={"fam": "famM", "elig": "eligM", "ver": "verM"})
    p = pairs[["VariationID", "root", "Submitter", "ver"]].merge(mid, on=["VariationID", "root"], how="left")
    p["famM"] = p.famM.fillna("NA")
    p["eligM"] = p.eligM.fillna(False).astype(bool)
    p["aggM"] = p.VariationID.map(vsM.set_index("VariationID").ClinicalSignificance).fillna("NA")
    e_ = ssE[ssE.VariationID.isin(set(pairs.VariationID))]
    # (family if eligible else INELIG, version, family as recorded even if no longer eligible)
    end = {(v, r): ((f if el else "INELIG"), ver, f)
           for v, r, f, el, ver in zip(e_.VariationID, e_.root, e_.fam, e_.elig, e_.ver)}

    def at_end(vid, r):
        return end.get((vid, r), ("NA", np.nan, "NA"))

    rows, ctl_rows = [], []
    for vid, d in p.groupby("VariationID", sort=True):
        if len(d) != 2:
            continue
        f, el, sub, root = d.famM.tolist(), d.eligM.tolist(), d.Submitter.tolist(), d.root.tolist()
        agg = d.aggM.iloc[0]
        if agg.startswith("Conflicting"):
            moved = [i for i in range(2) if f[i] in ("P", "B") and el[i]]
            still = [i for i in range(2) if f[i] == "V" and el[i]]
            if len(moved) == 1 and len(still) == 1:
                i, j = moved[0], still[0]
                rows.append(dict(VariationID=vid, gene=gene.get(vid, ""), dir=f[i], lead_root=root[i],
                                 foll_root=root[j], lead_sub=sub[i], foll_sub=sub[j], foll_verM=d.verM.iloc[j]))
        elif agg == "Uncertain significance" and all(x == "V" for x in f) and all(el):
            for i, j in ((0, 1), (1, 0)):
                ctl_rows.append(dict(VariationID=vid, gene=gene.get(vid, ""), lead_sub=sub[i], foll_sub=sub[j],
                                     foll_root=root[j]))
    ev = pd.DataFrame(rows)
    fe = [at_end(v, r) for v, r in zip(ev.VariationID, ev.foll_root)]
    ev["foll_famE"] = [x[0] for x in fe]
    ev["foll_verE"] = [x[1] for x in fe]
    ev["foll_famE_raw"] = [x[2] for x in fe]
    ev["lead_famE"] = [at_end(v, r)[0] for v, r in zip(ev.VariationID, ev.lead_root)]
    ev["aggE"] = ev.VariationID.map(vsE.set_index("VariationID").ClinicalSignificance).fillna("NA")
    ev["outcome"] = [("followed" if fo == dr else "opposite" if fo in ("P", "B") else
                      "still_uncertain" if fo == "V" else "unavailable") for fo, dr in zip(ev.foll_famE, ev.dir)]
    ev["lead_group"] = ev.lead_sub.str.contains(GROUP_RX.pattern, case=False, regex=True)
    ev["foll_group"] = ev.foll_sub.str.contains(GROUP_RX.pattern, case=False, regex=True)
    ev["conflict_end"] = ev.aggE.str.startswith("Conflicting")
    ev["cohort"] = f"{b}>{m}>{e}"
    ctl = pd.DataFrame(ctl_rows)
    ctl["foll_famE"] = [at_end(v, r)[0] for v, r in zip(ctl.VariationID, ctl.foll_root)]
    ctl["cohort"] = f"{b}>{m}>{e}"
    print(f"{b}>{m}>{e}: baseline pairs {len(ok)}, trajectories {len(ev)}, control orientations {len(ctl)}",
          flush=True)
    return ev, ctl, set(ok)


def matched(ev, ctl):
    """Move rate of partners after a first move, against controls matched on ordered submitter pair and gene."""
    ctl = ctl.copy()
    ctl["key"] = [(grp(a), grp(c), g) for a, c, g in zip(ctl.lead_sub, ctl.foll_sub, ctl.gene)]
    ck = ctl.groupby("key").groups
    keys = [(grp(a), grp(c), g) for a, c, g in zip(ev.lead_sub, ev.foll_sub, ev.gene)]
    out = []
    for d in ("B", "P"):
        rates, moves, n = [], 0, 0
        for k, (_, r) in zip(keys, ev.iterrows()):
            if r.dir != d or r.outcome == "unavailable" or k not in ck:
                continue
            c = ctl.loc[ck[k]]
            c = c[c.foll_famE.isin(["P", "B", "V"])]   # same rule as cases: absent, ineligible, or other class dropped
            if len(c) == 0:
                continue
            rates.append((c.foll_famE == d).mean())
            n += 1
            moves += int(r.outcome == "followed")
        out.append(dict(dir=d, matched_cases=n, moves=moves, case_rate=moves / n if n else np.nan,
                        control_rate=float(np.mean(rates)) if rates else np.nan))
    return out


def broad(m, e, R):
    vsM, ssM = R[m]
    vsE, ssE = R[e]
    v = vsM[(vsM.Type == "single nucleotide variant") & vsM.ClinicalSignificance.str.startswith("Conflicting")]
    s = ssM[ssM.VariationID.isin(v.VariationID) & ssM.elig]
    fams = s.groupby("VariationID").fam.agg(lambda x: set(x))
    hasP = fams.map(lambda x: "P" in x)
    hasB = fams.map(lambda x: "B" in x)
    hasV = fams.map(lambda x: "V" in x)
    one = fams[hasV & (hasP ^ hasB)]
    direction = one.map(lambda x: "P" if "P" in x else "B")
    vus = s[s.VariationID.isin(one.index) & (s.fam == "V")][["VariationID", "root"]].copy()
    vus["dir"] = vus.VariationID.map(direction)
    vus = vus.merge(ssE[["VariationID", "root", "fam", "elig"]], on=["VariationID", "root"], how="left")
    vus["famE"] = np.where(vus.elig.fillna(False).astype(bool), vus.fam.fillna("NA"), "NA")
    gM = set(ssM[ssM.elig & ssM.group].VariationID)
    gE = set(ssE[ssE.elig & ssE.group].VariationID)
    vus["group_variant"] = vus.VariationID.isin(gM | gE)
    res = dict(interval=f"{m}>{e}", variants=len(one), vus_scv=len(vus))
    for tag, x in (("all", vus), ("excl", vus[~vus.group_variant])):
        mv = x[x.famE.isin(["P", "B"])]
        res[f"{tag}_vus"] = len(x)
        res[f"{tag}_moved"] = len(mv)
        res[f"{tag}_same"] = int((mv.famE == mv.dir).sum())
        for d in ("P", "B"):
            md = mv[mv.dir == d]
            res[f"{tag}_moved_dir{d}"] = len(md)
            res[f"{tag}_same_dir{d}"] = int((md.famE == d).sum())
    print(res, flush=True)
    return res


R = {k: load(k) for k in SNAPSHOTS}
evs, ctls, n_pairs, mrows, base_sets = [], [], {}, [], []
for b, m, e in COHORTS:
    ev, ctl, bset = cohort(b, m, e, R)
    npairs = len(bset)
    base_sets.append(bset)
    evs.append(ev)
    ctls.append(ctl)
    n_pairs[f"{b}>{m}>{e}"] = npairs
    for r in matched(ev, ctl):
        mrows.append(dict(cohort=f"{b}>{m}>{e}", **r))
ev = pd.concat(evs, ignore_index=True)
ctl = pd.concat(ctls, ignore_index=True)

# Tables (submitter names are reduced to a flag for the corporate group)
cols = ["cohort", "VariationID", "gene", "dir", "lead_root", "foll_root", "lead_group", "foll_group", "foll_verM",
        "foll_famE", "foll_verE", "foll_famE_raw", "lead_famE", "aggE", "conflict_end", "outcome"]
ev[cols].sort_values(["cohort", "VariationID"]).to_csv(RES / "events.tsv", sep="\t", index=False)
co = ev.groupby(["cohort", "dir", "outcome"]).size().rename("n").reset_index()
co.sort_values(["cohort", "dir", "outcome"]).to_csv(RES / "cohort_outcomes.tsv", sep="\t", index=False)
crow = []
for c, d in ctl.groupby("cohort", sort=True):
    crow.append(dict(cohort=c, control_variants=d.VariationID.nunique(), orientations=len(d),
                     to_P=int((d.foll_famE == "P").sum()), to_B=int((d.foll_famE == "B").sum()),
                     unavailable=int((~d.foll_famE.isin(["P", "B", "V"])).sum())))   # absent, ineligible, or other class
pd.DataFrame(crow).to_csv(RES / "controls.tsv", sep="\t", index=False)
pd.DataFrame(mrows).to_csv(RES / "matched_controls.tsv", sep="\t", index=False, float_format="%.6f")
br = [broad(m, e, R) for m, e in BROAD]
pd.DataFrame(br).to_csv(RES / "broad.tsv", sep="\t", index=False)

f = ev[ev.outcome == "followed"]
unav = ev[ev.outcome == "unavailable"]
inel = ev[ev.foll_famE == "INELIG"]
# the cohorts share releases: first-cohort control variants seen again in the second cohort (as controls or trajectories)
C1, C2 = ["{}>{}>{}".format(*c) for c in COHORTS]
ctl1 = set(ctl[ctl.cohort == C1].VariationID)
again = set(ctl[ctl.cohort == C2].VariationID) | set(ev[ev.cohort == C2].VariationID)
agree = f[f.lead_famE == f.dir]
role = {"lead_only": int((f.lead_group & ~f.foll_group).sum()), "follow_only": int((~f.lead_group & f.foll_group).sum()),
        "both": int((f.lead_group & f.foll_group).sum()), "neither": int((~f.lead_group & ~f.foll_group).sum())}
summary = dict(
    baseline_pairs=n_pairs,
    # the cohorts share the December 2022 release: variants that are baseline pairs in both cohorts
    baseline_variants_both=len(base_sets[0] & base_sets[1]),
    baseline_variants_distinct=len(base_sets[0] | base_sets[1]),
    trajectories=len(ev),
    trajectories_by_cohort={k: int(v) for k, v in ev.groupby("cohort").size().items()},
    outcomes={k: int(v) for k, v in ev.outcome.value_counts().sort_index().items()},
    followed=len(f), opposite=int((ev.outcome == "opposite").sum()),
    followed_by_dir={d: int((f.dir == d).sum()) for d in ("B", "P")},
    opposite_by_dir={d: int(((ev.outcome == "opposite") & (ev.dir == d)).sum()) for d in ("B", "P")},
    followed_genes=int(f.gene.nunique()),
    followed_lead_same_at_end=len(agree),
    followed_lead_same_conflict_end=int(agree.conflict_end.sum()),
    trajectories_conflict_end=int(ev.conflict_end.sum()),
    followed_group_involved=int((f.lead_group | f.foll_group).sum()),
    followed_group_roles=role,
    followed_version_up=int((f.foll_verE > f.foll_verM).sum()),
    unavailable_by_dir={d: int((unav.dir == d).sum()) for d in ("B", "P")},
    # partners no longer eligible at the end (other collection method or no assertion criteria): recorded family
    ineligible_end={"uncertain": int((inel.foll_famE_raw == "V").sum()),
                    "same_dir": int((inel.foll_famE_raw == inel.dir).sum()),
                    "opposite_dir": int((inel.foll_famE_raw.isin(["P", "B"]) & (inel.foll_famE_raw != inel.dir)).sum()),
                    "other": int((~inel.foll_famE_raw.isin(["P", "B", "V"])).sum())},
    controls_first_cohort=len(ctl1),
    controls_first_cohort_in_second=len(ctl1 & again),
    controls_first_cohort_to_second_trajectories=len(ctl1 & set(ev[ev.cohort == C2].VariationID)),
)
(RES / "summary.json").write_text(json.dumps(summary, indent=1, sort_keys=True) + "\n")
print(json.dumps(summary, indent=1, sort_keys=True))
