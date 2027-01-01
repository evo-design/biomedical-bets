#!/usr/bin/env python3
"""Step 01: score Tahoe-100M drug signatures against CRISPRi knockdowns of their annotated targets.

Inputs (fetch_data.sh): the PIE preprocessed arrays of Tahoe-100M, the Replogle-Nadig essential-gene screens,
X-Atlas/Orion and the Arc Virtual Cell Challenge H1 screen, and the Tahoe-100M sample, cell-line and drug metadata.

What it does
  1. Verifies the SHA-256 of every array it reads against the checksums in each release's meta.json.
  2. Knockdown queries: for each CRISPRi context, the on-target check (target expressed, own log2FC <= -0.5 at
     FDR < 0.05) and the query of the top 50 up and top 50 down genes at FDR < 0.05.
  3. Drug signatures: per Tahoe cell line, log2 fold changes (|LFC| > 8 masked) centred by per-plate medians, then
     the median across a line set (all 50 lines, the colorectal lines, or HepG2/C3A).
  4. Connectivity (unweighted KS, Lamb 2006) of each drug-dose signature with every scoreable knockdown of each
     context where one of the drug's annotated targets passes the on-target check; ranks of the annotated target and
     of one randomly drawn eligible knockdown per drug-target pair (negative control, fixed across contexts and doses).
  5. The knockdown ceiling: the same targets' knockdowns scored against each other across contexts, with ranks.

Writes small tables to analysis/drug-knockdown-match/results/ and caches the drug signatures in
DATA/drug-knockdown-match/cache/. Set BB_TEST=1 for a quick run on a small slice (results go to DATA/.../test/).
"""
import ast
import hashlib
import json
import os
import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, PUBLIC  # noqa: E402

SLUG = "drug-knockdown-match"
HERE = Path(__file__).resolve().parent
PIE = PUBLIC / "data" / "perturb_pie"
DL = DATA / SLUG / "dl"
TEST = os.environ.get("BB_TEST", "0") == "1"
RES = (DATA / SLUG / "test") if TEST else (HERE / "results")
CACHE = DATA / SLUG / ("cache_test" if TEST else "cache")
RES.mkdir(parents=True, exist_ok=True)
CACHE.mkdir(parents=True, exist_ok=True)

LFC_MAX = 8.0          # |log2FC| above this is masked as an artefact
FDR = 0.05             # significance for query genes and for the on-target check
SELF_LFC = -0.5        # on-target check: target's own log2FC at or below this
CTRL_MIN = 0.01        # on-target check: target's control mean (log1p counts per 10,000) at least this
NQ = 50                # query size per direction
MINQ = 5               # minimum query genes per direction (after restricting to the shared universe)
MIN_PLATE_ROWS = 10    # minimum single-plate rows to estimate a plate median
SEED = 0

# CRISPRi contexts: name -> (PIE folder, PIE context ids, laboratory, Tahoe line set used for drug signatures)
CTX = {
    "K562": ("replogle_nadig", ["k562"], "Weissman", "all"),
    "RPE1": ("replogle_nadig", ["rpe1"], "Weissman", "all"),
    "Jurkat": ("replogle_nadig", ["jurkat"], "Weissman", "all"),
    "HepG2": ("replogle_nadig", ["hepg2"], "Weissman", "hepg2"),
    "HCT116": ("x_atlas_orion", ["hct116"], "Xaira", "crc"),
    "H1": ("arc_vcc_25", ["ARC_H1", "ARC_H1_VAL"], "Arc", "all"),
}
USED_ARRAYS = ["ctx_ids.npy", "pert_ids.npy", "ctrl_means.npy", "tested.npy", "fdr.npy", "lfc_true.npy"]


def log(*a):
    print(*a, flush=True)


# ------------------------------------------------------------------------------------------------ checksums
def sha256(path, chunk=1 << 24):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def verify(ds):
    meta = json.load(open(PIE / ds / "meta.json"))
    rows = []
    for f in USED_ARRAYS:
        want = meta["array_sha256"][f]
        got = want if TEST else sha256(PIE / ds / f)
        if got != want:
            raise RuntimeError(f"checksum mismatch for {ds}/{f}: {got} != {want}")
        rows.append(dict(dataset=ds, file=f, sha256=want, verified="skipped (test)" if TEST else "yes"))
    return rows


# ------------------------------------------------------------------------------------------------ KS connectivity
BIG = np.int64(1) << 40


def es_rows(P, n):
    """Unweighted KS enrichment score (Lamb 2006) of each row of positions P (0-based ranks in a list of n genes;
    -1 = gene absent). Returns (es, t) with t the number of query genes present."""
    P = np.where(P < 0, BIG, P).astype(np.int64)
    P = np.sort(P, axis=1)
    valid = P < BIG
    t = valid.sum(1)
    tt = np.maximum(t, 1)[:, None].astype(float)
    j = np.arange(1, P.shape[1] + 1, dtype=float)[None, :]
    Pf = np.where(valid, P, 0).astype(float)
    a = np.where(valid, j / tt - (Pf + 1) / n, -np.inf).max(1)
    b = np.where(valid, (Pf + 1) / n - (j - 1) / tt, -np.inf).max(1)
    es = np.where(a > b, a, -b)
    es[t == 0] = np.nan
    return es, t


def positions(ref):
    """Rank positions (0 = most up-regulated) of each entry of ref (NaN = outside the universe, -1)."""
    ok = np.isfinite(ref)
    idx = np.where(ok)[0]
    order = idx[np.argsort(-ref[idx], kind="stable")]
    pos = np.full(ref.shape[0], -1, dtype=np.int64)
    pos[order] = np.arange(order.size)
    return pos, int(order.size)


def connectivity(ref, UP, DN):
    """ref: reference signature over a gene space (NaN outside the universe). UP, DN: [K, NQ] query gene indices in
    the same space (-1 = padding or gene absent). Returns score = (ES_up - ES_dn) / 2 per query, NaN when fewer than
    MINQ genes of either query fall in the universe."""
    pos, n = positions(ref)
    def lookup(Q):
        return np.where(Q >= 0, pos[np.where(Q >= 0, Q, 0)], -1)
    eu, tu = es_rows(lookup(UP), n)
    ed, td = es_rows(lookup(DN), n)
    s = (eu - ed) / 2
    s[(tu < MINQ) | (td < MINQ)] = np.nan
    return s


# ------------------------------------------------------------------------------------------------ CRISPRi contexts
def load_ds(ds):
    m = json.load(open(PIE / ds / "meta.json"))
    return dict(
        meta=m, genes=np.array(m["genes"]), gidx={g: i for i, g in enumerate(m["genes"])},
        id2pert={v: k for k, v in m["pert_to_id"].items()}, id2ctx={v: k for k, v in m["context_to_id"].items()},
        pid=np.load(PIE / ds / "pert_ids.npy"), cid=np.load(PIE / ds / "ctx_ids.npy"),
        ctrl=np.load(PIE / ds / "ctrl_means.npy"),
        lfc=np.load(PIE / ds / "lfc_true.npy", mmap_mode="r"), fdr=np.load(PIE / ds / "fdr.npy", mmap_mode="r"),
        tested=np.load(PIE / ds / "tested.npy", mmap_mode="r"))


def build_context(name, D):
    ds, ctx_ids, lab, lineset = CTX[name]
    genes = D["genes"]
    rows, targets, ctrl_rows, seen = [], [], [], set()
    for c in ctx_ids:
        ci = D["meta"]["context_to_id"][c]
        r = np.where(D["cid"] == ci)[0]
        for k in r:
            t = D["id2pert"][int(D["pid"][k])]
            if t in seen:   # a target present in both H1 files: keep the first (training split)
                continue
            seen.add(t); rows.append(k); targets.append(t); ctrl_rows.append(ci)
    rows = np.array(rows)
    if TEST and name == "HCT116":
        rows, targets, ctrl_rows = rows[:600], targets[:600], ctrl_rows[:600]
    order = np.argsort(rows)  # read in file order
    rows = rows[order]; targets = [targets[i] for i in order]; ctrl_rows = [ctrl_rows[i] for i in order]
    L = np.asarray(D["lfc"][rows], dtype=np.float32)
    F = np.asarray(D["fdr"][rows], dtype=np.float32)
    T = np.asarray(D["tested"][rows], dtype=bool)
    L[~T] = np.nan
    L[np.abs(L) > LFC_MAX] = np.nan
    K = len(rows)
    UP = np.full((K, NQ), -1, dtype=np.int64)
    DN = np.full((K, NQ), -1, dtype=np.int64)
    info = []
    for k in range(K):
        t = targets[k]
        ti = D["gidx"].get(t)
        l = L[k]; f = F[k]
        sig = np.isfinite(l) & (f < FDR)
        if ti is not None:
            sig[ti] = False
        up = np.where(sig & (l > 0))[0]; dn = np.where(sig & (l < 0))[0]
        up = up[np.argsort(-l[up], kind="stable")][:NQ]; dn = dn[np.argsort(l[dn], kind="stable")][:NQ]
        UP[k, :up.size] = up; DN[k, :dn.size] = dn
        if ti is None:
            self_lfc, self_fdr, cm = np.nan, np.nan, np.nan
        else:
            self_lfc = float(D["lfc"][rows[k], ti]) if T[k, ti] else np.nan
            self_fdr = float(F[k, ti]) if T[k, ti] else np.nan
            cm = float(D["ctrl"][ctrl_rows[k], ti])
        on_target = bool(ti is not None and np.isfinite(self_lfc) and cm >= CTRL_MIN and self_lfc <= SELF_LFC
                         and self_fdr < FDR)
        info.append(dict(context=name, target=t, n_up=int((sig & (l > 0)).sum()), n_dn=int((sig & (l < 0)).sum()),
                         self_lfc=self_lfc, self_fdr=self_fdr, ctrl_mean=cm, on_target=on_target,
                         scoreable=bool(up.size >= MINQ and dn.size >= MINQ)))
    info = pd.DataFrame(info)
    info["n_sig"] = info.n_up + info.n_dn
    log(f"context {name}: {K} knockdowns, {int(info.scoreable.sum())} scoreable, "
        f"{int((info.scoreable & info.on_target).sum())} scoreable with on-target knockdown")
    return dict(name=name, lab=lab, lineset=lineset, genes=genes, gidx=D["gidx"], L=L, UP=UP, DN=DN,
                targets=targets, tidx={t: i for i, t in enumerate(targets)}, info=info)


# ------------------------------------------------------------------------------------------------ Tahoe
def norm_pert(drug, dose):
    return re.sub(r"\s+", " ", drug).strip() + "_" + dose


def tahoe_signatures(T, smeta, clmeta):
    """Plate-centred per-line signatures, then medians over line sets. Returns (perts, {lineset: [P, G] float32})."""
    m = T["meta"]
    perts = sorted(m["pert_to_id"], key=lambda p: m["pert_to_id"][p])
    pid2i = {m["pert_to_id"][p]: i for i, p in enumerate(perts)}
    keyed = {}
    for p in perts:
        d, dose = p.rsplit("_", 1)
        keyed[p] = norm_pert(d, dose)

    def skey(s):
        x = ast.literal_eval(s)
        if len(x) != 1:
            return None
        name, conc, unit = x[0]
        return norm_pert(name, f"{float(conc)}{unit}")
    smeta = smeta.assign(key=smeta.drugname_drugconc.map(skey)).dropna(subset=["key"])
    plates = smeta.groupby("key").plate.apply(lambda x: tuple(sorted(set(x)))).to_dict()
    pert_plates = [plates.get(keyed[p], ()) for p in perts]
    n_noplate = sum(1 for x in pert_plates if not x)
    log(f"Tahoe: {len(perts)} drug-dose conditions, {n_noplate} without a plate in the sample metadata")

    lines = sorted(m["context_to_id"], key=lambda c: m["context_to_id"][c])
    cl = clmeta.drop_duplicates("Cell_ID_Cellosaur").set_index("Cell_ID_Cellosaur")
    crc = [c for c in lines if c in cl.index and cl.loc[c, "Organ"] == "Bowel"]
    if TEST:
        lines = [c for c in lines if c in ("CVCL_1098", crc[0], crc[1], "CVCL_0023")]
        crc = [c for c in crc if c in lines]
    LINESETS = {"all": lines, "crc": crc, "hepg2": ["CVCL_1098"]}
    G = len(T["genes"])
    C = np.full((len(lines), len(perts), G), np.nan, dtype=np.float32)
    centre_stats = []
    for li, line in enumerate(lines):
        ci = m["context_to_id"][line]
        rows = np.where(T["cid"] == ci)[0]
        X = np.asarray(T["lfc"][rows], dtype=np.float32)
        Tt = np.asarray(T["tested"][rows], dtype=bool)
        X[~Tt] = np.nan
        X[np.abs(X) > LFC_MAX] = np.nan
        pi = np.array([pid2i[int(T["pid"][r])] for r in rows])
        pl = [pert_plates[i] for i in pi]
        med = {}
        for plate in sorted({q for x in pl for q in x}):
            sel = [k for k, x in enumerate(pl) if len(x) == 1 and x[0] == plate]
            if len(sel) >= MIN_PLATE_ROWS:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)
                    med[plate] = np.nanmedian(X[sel], axis=0)
        n_unc = 0
        for k in range(len(rows)):
            ps = [q for q in pl[k] if q in med]
            if ps:
                X[k] -= np.mean([med[q] for q in ps], axis=0)
            else:
                n_unc += 1
        C[li, pi] = X
        centre_stats.append(dict(line=line, rows=len(rows), plates_with_median=len(med), rows_not_centred=n_unc))
        if li % 10 == 0:
            log(f"  line {li + 1}/{len(lines)} {line}: {len(rows)} rows, {len(med)} plate medians")
    # reproducibility of each drug-dose response: Pearson r between the medians over two fixed halves of the lines
    ha = [i for i in range(len(lines)) if i % 2 == 0]
    hb = [i for i in range(len(lines)) if i % 2 == 1]
    rep = np.full(len(perts), np.nan)
    for s in range(0, len(perts), 64):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            ma = np.nanmedian(C[ha, s:s + 64], axis=0)
            mb = np.nanmedian(C[hb, s:s + 64], axis=0)
        for j in range(ma.shape[0]):
            ok = np.isfinite(ma[j]) & np.isfinite(mb[j])
            if ok.sum() > 100:
                rep[s + j] = np.corrcoef(ma[j][ok], mb[j][ok])[0, 1]
    activity = pd.DataFrame(dict(pert=perts, split_half_r=rep))
    sigs = {}
    for ls, members in LINESETS.items():
        idx = [lines.index(c) for c in members]
        S = np.full((len(perts), G), np.nan, dtype=np.float32)
        for s in range(0, len(perts), 64):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                S[s:s + 64] = np.nanmedian(C[idx, s:s + 64], axis=0)
        sigs[ls] = S
        np.save(CACHE / f"sig_{ls}.npy", S)
    del C
    log(f"line sets: all {len(lines)}, colorectal {len(crc)} ({', '.join(crc)}), HepG2/C3A 1")
    return perts, keyed, sigs, LINESETS, pd.DataFrame(centre_stats), activity


# ------------------------------------------------------------------------------------------------ main
def main():
    checks = []
    for ds in ["tahoe100m", "replogle_nadig", "x_atlas_orion", "arc_vcc_25"]:
        checks += verify(ds)
        log(f"checksums {ds}: {'skipped (test)' if TEST else 'verified'}")
    pd.DataFrame(checks).to_csv(RES / "checksums.tsv", sep="\t", index=False)

    smeta = pd.read_parquet(DL / "tahoe" / "sample_metadata.parquet")
    clmeta = pd.read_parquet(DL / "tahoe" / "cell_line_metadata.parquet")
    dmeta = pd.read_parquet(DL / "tahoe" / "drug_metadata.parquet")

    # ---- annotated targets
    dmeta = dmeta.assign(drug_key=dmeta.drug.map(lambda s: re.sub(r"\s+", " ", s).strip()))
    ann = []
    for _, r in dmeta.iterrows():
        if not isinstance(r.targets, str) or not r.targets.strip():
            continue
        ts = sorted({t.strip() for t in r.targets.split(",") if t.strip()})
        for t in ts:
            ann.append(dict(drug=r.drug_key, target=t, n_targets=len(ts), moa=r["moa-fine"]))
    ann = pd.DataFrame(ann).sort_values(["drug", "target"]).reset_index(drop=True)
    log(f"annotated drug-target pairs: {len(ann)} over {ann.drug.nunique()} drugs")

    # ---- CRISPRi contexts
    dsets = {ds: load_ds(ds) for ds in sorted({v[0] for v in CTX.values()})}
    ctxs = {name: build_context(name, dsets[CTX[name][0]]) for name in CTX}
    kd = pd.concat([c["info"] for c in ctxs.values()], ignore_index=True)
    kd.to_csv(RES / "knockdowns.tsv", sep="\t", index=False, float_format="%.6g")

    # ---- Tahoe signatures
    T = load_ds("tahoe100m")
    perts, keyed, sigs, LINESETS, cstats, activity = tahoe_signatures(T, smeta, clmeta)
    cstats.to_csv(RES / "tahoe_centring.tsv", sep="\t", index=False)
    activity.assign(key=[keyed[p] for p in activity.pert]).to_csv(RES / "tahoe_activity.tsv", sep="\t", index=False,
                                                                  float_format="%.6g")
    rep = dict(zip(activity.pert, activity.split_half_r))
    tgenes = T["genes"]
    tg_idx = {g: i for i, g in enumerate(tgenes)}
    pert_drug = {p: keyed[p].rsplit("_", 1)[0] for p in perts}
    pert_dose = {p: keyed[p].rsplit("_", 1)[1] for p in perts}
    drug_perts = {}
    for i, p in enumerate(perts):
        drug_perts.setdefault(pert_drug[p], []).append(i)
    missing = sorted(set(ann.drug) - set(drug_perts))
    if missing:
        raise RuntimeError(f"annotated drugs without Tahoe conditions: {missing}")
    if TEST:
        keep = ["Bortezomib", "Ixazomib", "Selinexor", "Pitavastatin (Calcium)", "Everolimus", "Trametinib"]
        keep += sorted(set(ann.drug) - set(keep))[:20]
        ann = ann[ann.drug.isin(keep)].reset_index(drop=True)

    # map each context's genes into the Tahoe gene space
    ctx2t = {n: np.array([tg_idx.get(g, -1) for g in c["genes"]]) for n, c in ctxs.items()}

    def drug_ref(pi, cname):
        """Drug signature on the context's gene space (NaN where not in Tahoe or not measured)."""
        S = sigs[ctxs[cname]["lineset"]][pi]
        m = ctx2t[cname]
        v = np.where(m >= 0, S[np.where(m >= 0, m, 0)], np.nan).astype(np.float64)
        return v

    # ---- drug-target pairs and retrieval
    elig = {(r.context, r.target) for r in kd.itertuples() if r.on_target and r.scoreable}
    psmb5_drugs = sorted(set(ann.drug[ann.target == "PSMB5"]))
    # strength of each drug-dose signature: genes with |log2FC| >= 0.5 in the line-set median
    strength = {ls: (np.abs(np.nan_to_num(S)) >= 0.5).sum(1) for ls, S in sigs.items()}
    # negative control: for each drug-target pair, one randomly drawn knockdown (seed 0) that is not an annotated
    # target of the drug, passes the on-target check and is scoreable in every context where the target does, and has
    # a finite score against every dose of the drug in those contexts. It is held fixed across contexts and doses, so
    # it is summarized exactly like the annotated target (median over doses, then contexts); a fresh draw per row
    # would make its median shrink toward the middle of the list.
    elig_by_ctx = {}
    for cn, t in elig:
        elig_by_ctx.setdefault(cn, set()).add(t)
    rng = np.random.default_rng(SEED)
    pc_rows, bg_rows = [], []
    for drug, sub in ann.groupby("drug", sort=True):
        tlist = list(sub.target)
        scored = {}   # (context, condition index) -> (scores, ranks, number scored, median score)
        for cname, c in ctxs.items():
            if not any((cname, t) in elig for t in tlist):
                continue
            cand = c["info"].scoreable.to_numpy()
            names = np.array(c["targets"])
            for pi in drug_perts[drug]:
                ref = drug_ref(pi, cname)
                s = connectivity(ref, c["UP"], c["DN"])
                s[~cand] = np.nan
                ok = np.isfinite(s)
                rk = np.full(s.shape, np.nan)
                rk[ok] = rankdata(-s[ok], method="average")
                nok = int(ok.sum())
                scored[(cname, pi)] = (s, rk, nok, float(np.nanmedian(s)))
                if drug in psmb5_drugs and cname == "RPE1":
                    for k in np.where(ok)[0]:
                        bg_rows.append(dict(drug=drug, dose=pert_dose[perts[pi]], knockdown=names[k], score=s[k],
                                            rank=rk[k], n_cand=nok))
        rand_of = {}
        for t in dict.fromkeys(tlist):
            have = [n for n in ctxs if (n, t) in elig]
            if not have:
                continue
            pool = sorted(set.intersection(*[elig_by_ctx[n] for n in have]) - set(tlist))
            pool = [g for g in pool if all(np.isfinite(scored[(n, pi)][0][ctxs[n]["tidx"][g]])
                                           for n in have for pi in drug_perts[drug])]
            if not pool:
                log(f"warning: no random control knockdown for {drug} / {t} (contexts {have})")
            rand_of[t] = str(rng.choice(pool)) if pool else ""
        for cname, c in ctxs.items():
            tt = [t for t in tlist if (cname, t) in elig]
            if not tt:
                continue
            names = np.array(c["targets"])
            for pi in drug_perts[drug]:
                s, rk, nok, bg = scored[(cname, pi)]
                for t in tt:
                    k = c["tidx"][t]
                    kr = c["tidx"][rand_of[t]] if rand_of[t] else -1   # the pair's fixed random knockdown
                    pc_rows.append(dict(drug=drug, target=t, context=cname, dose=pert_dose[perts[pi]],
                                        score=s[k], rank=rk[k], n_cand=nok, frac_rank=rk[k] / nok if nok else np.nan,
                                        bg_median=bg, drug_n_genes_05=int(strength[c["lineset"]][pi]),
                                        drug_split_half_r=rep[perts[pi]],
                                        rand_target=names[kr] if kr >= 0 else "",
                                        rand_score=s[kr] if kr >= 0 else np.nan,
                                        rand_frac_rank=rk[kr] / nok if kr >= 0 else np.nan))
    pc = pd.DataFrame(pc_rows)
    pc = pc.sort_values(["drug", "target", "context", "dose"]).reset_index(drop=True)
    pc.to_csv(RES / "pair_context_dose.tsv", sep="\t", index=False, float_format="%.6g")
    pd.DataFrame(bg_rows).sort_values(["drug", "dose", "rank", "knockdown"]).to_csv(
        RES / "proteasome_vs_rpe1.tsv", sep="\t", index=False, float_format="%.6g")
    log(f"drug-target-context-dose rows: {len(pc)}; drug-target pairs: {pc.groupby(['drug', 'target']).ngroups}")

    # ---- knockdown ceiling: same targets across contexts
    targets = sorted(set(pc.target))
    names = list(ctxs)
    ccache = {}
    gg_rows, gr_rows = [], []

    def ref_in_space(cB, kB, cA):
        """Knockdown signature kB of context cB mapped onto context cA's gene space."""
        key = (cB, cA)
        if key not in ccache:
            gB = ctxs[cB]["gidx"]
            ccache[key] = np.array([gB.get(g, -1) for g in ctxs[cA]["genes"]])
        m = ccache[key]
        L = ctxs[cB]["L"][kB]
        return np.where(m >= 0, L[np.where(m >= 0, m, 0)], np.nan).astype(np.float64)

    for t in targets:
        have = [n for n in names if (n, t) in elig]
        for ia in range(len(have)):
            for ib in range(len(have)):
                if ia == ib:
                    continue
                A, B = have[ia], have[ib]
                cA, cB = ctxs[A], ctxs[B]
                # reference: t's knockdown in B; queries: every scoreable knockdown of A
                ref = ref_in_space(B, cB["tidx"][t], A)
                s = connectivity(ref, cA["UP"], cA["DN"])
                s[~cA["info"].scoreable.to_numpy()] = np.nan
                ok = np.isfinite(s)
                rk = np.full(s.shape, np.nan)
                rk[ok] = rankdata(-s[ok], method="average")
                k = cA["tidx"][t]
                nok = int(ok.sum())
                gr_rows.append(dict(target=t, query_context=A, ref_context=B, score=s[k], rank=rk[k], n_cand=nok,
                                    frac_rank=rk[k] / nok if nok else np.nan, bg_median=float(np.nanmedian(s)),
                                    cross_lab=cA["lab"] != cB["lab"]))
    gr = pd.DataFrame(gr_rows).sort_values(["target", "query_context", "ref_context"]).reset_index(drop=True)
    gr.to_csv(RES / "ceiling_directional.tsv", sep="\t", index=False, float_format="%.6g")
    log(f"knockdown ceiling: {len(gr)} directional comparisons over {gr.target.nunique() if len(gr) else 0} targets")

    meta = dict(n_perts=len(perts), linesets={k: v for k, v in LINESETS.items()},
                n_annotated_pairs=int(len(ann)), n_annotated_drugs=int(ann.drug.nunique()),
                test=TEST)
    ann.to_csv(RES / "annotated_targets.tsv", sep="\t", index=False)
    json.dump(meta, open(RES / "step01.json", "w"), indent=1, sort_keys=True)
    log("done")


if __name__ == "__main__":
    main()
