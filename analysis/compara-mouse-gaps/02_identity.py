#!/usr/bin/env python3
"""Are the gap pairs as similar as ordinary one-to-one orthologs?

Global protein identity (share of the human protein's residues matched by an identical mouse residue; BLOSUM62, gap
open 10, extend 0.5, free end gaps) between each human gene and its MGI partner, using the proteins Compara 116 uses,
the Ensembl canonical protein from the REST API where Compara has none, or a RefSeq protein where Ensembl has no
protein for the partner. Controls: for each gap gene in random order (seed 7), the 4 unused pool genes closest in
log human protein length, subsampled to 1,000 (seed 7). Positive controls are pairs with a known real human-mouse difference.

Writes results/identity.tsv, results/identity_summary.tsv, results/protein_choice.tsv.
"""
import gzip
import math
import random
import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from scipy.stats import mannwhitneyu
import rest
from common import DATA, RES, PEP_HUMAN, PEP_MOUSE, SEED, N_CONTROLS, REFSEQ_FALLBACK, NAMED

def load_pep(fn):
    seqs = {}
    with gzip.open(fn, "rt") as f:
        for rec in SeqIO.parse(f, "fasta"):
            seqs[rec.id.split(".")[0]] = str(rec.seq).rstrip("*")
    return seqs
hs, ms = load_pep(PEP_HUMAN), load_pep(PEP_MOUSE)
refseq = {r.id.split(".")[0]: str(r.seq) for r in SeqIO.parse(DATA / "refseq/refseq_fallback.faa", "fasta")}
if len(refseq) != len(REFSEQ_FALLBACK):
    raise SystemExit(f"expected {len(REFSEQ_FALLBACK)} RefSeq proteins, found {len(refseq)}")
d = pd.read_csv(RES / "gene_table.tsv", sep="\t", dtype=str)

# canonical proteins from the Ensembl REST API (release 116) for gap and positive-control genes Compara lacks
fb = {}
for r in d[d.group.isin(["gap", "poscontrol"]) & (d.hprot.isna() | d.mprot.isna())].itertuples():
    for sp, gid, sym, col in [("homo_sapiens", r.ensg, r.symbol, "hprot"), ("mus_musculus", r.mouse_ensg, r.mgi_symbol, "mprot")]:
        if isinstance(getattr(r, col), str):
            continue
        if not isinstance(gid, str):
            x = rest.get(f"/xrefs/symbol/{sp}/{sym}", {"object_type": "gene"})
            ids = [y["id"] for y in (x["json"] or []) if y.get("type") == "gene"]
            gid = ids[0] if ids else None
        prot = None
        if gid:
            j = rest.get(f"/lookup/id/{gid}", {"expand": 1})["json"] or {}
            can = [t for t in j.get("Transcript", []) if t.get("is_canonical") == 1]
            if can:
                prot = (can[0].get("Translation") or {}).get("id")
        fb[(r.ensg, sp)] = prot

def hseq(r):
    if isinstance(r.hprot, str):
        return hs.get(r.hprot), r.hprot, "compara"
    p = fb.get((r.ensg, "homo_sapiens"))
    if p:
        return hs.get(p), p, "rest_canonical"
    return None, None, "none"
def mseq(r):
    if isinstance(r.mprot, str):
        return ms.get(r.mprot), r.mprot, "compara"
    p = fb.get((r.ensg, "mus_musculus"))
    if p and p in ms:
        return ms.get(p), p, "rest_canonical"
    if r.ensg in REFSEQ_FALLBACK:
        return refseq[REFSEQ_FALLBACK[r.ensg]], REFSEQ_FALLBACK[r.ensg], "refseq"
    return None, None, "none"
d["hseq"], d["hprot_used"], d["hsrc"] = zip(*[hseq(r) for r in d.itertuples()])
d["mseq"], d["mprot_used"], d["msrc"] = zip(*[mseq(r) for r in d.itertuples()])
d["hlen"] = d.hseq.map(lambda s: len(s) if isinstance(s, str) else np.nan)
d["mlen"] = d.mseq.map(lambda s: len(s) if isinstance(s, str) else np.nan)
gap = d[d.group == "gap"].copy()
pool = d[(d.group == "pool") & d.hseq.notna() & d.mseq.notna()].copy()
if gap.hseq.isna().any() or gap.mseq.isna().any():
    raise SystemExit(f"gap genes without a protein: {list(gap.symbol[gap.hseq.isna() | gap.mseq.isna()])}")
d[d.group.isin(["gap", "poscontrol"])][["ensg", "symbol", "mgi_symbol", "hprot_used", "hsrc", "mprot_used", "msrc"]].to_csv(
    RES / "protein_choice.tsv", sep="\t", index=False)

# length-matched controls
rng = random.Random(SEED)
order = list(gap.index); rng.shuffle(order)
plog = np.log(pool.hlen.values.astype(float)); pidx = list(pool.index); used = np.zeros(len(pool), bool)
chosen = []
for i in order:
    dist = np.abs(plog - math.log(gap.at[i, "hlen"])); dist[used] = np.inf
    for j in np.argsort(dist, kind="stable")[:4]:
        used[j] = True; chosen.append(pidx[j])
ctrl = pool.loc[sorted(random.Random(SEED).sample(chosen, N_CONTROLS))].copy()

al = PairwiseAligner(mode="global", substitution_matrix=substitution_matrices.load("BLOSUM62"),
                     open_gap_score=-10, extend_gap_score=-0.5)
al.end_gap_score = 0.0
def clean(s):
    return "".join(c if c in "ACDEFGHIKLMNPQRSTVWYX" else "X" for c in s.upper())
def ident(a, b):
    a, b = clean(a), clean(b)
    aln = next(iter(al.align(a, b)))
    n = sum(sum(x == y for x, y in zip(a[ts:te], b[qs:qe])) for (ts, te), (qs, qe) in zip(*aln.aligned))
    return 100 * n / len(a)

rows = []
for grp, df in [("gap", gap), ("control", ctrl), ("poscontrol", d[d.group == "poscontrol"])]:
    for r in df.itertuples():
        rows.append(dict(group=grp, ensg=r.ensg, symbol=r.symbol, mgi_symbol=r.mgi_symbol, mouse_ensg=r.mouse_ensg,
                         persistent=r.persistent, present_rel=r.present_rel, hprot=r.hprot_used, hsrc=r.hsrc,
                         mprot=r.mprot_used, msrc=r.msrc, hlen=r.hlen, mlen=r.mlen, id_human=ident(r.hseq, r.mseq)))
res = pd.DataFrame(rows)
res.to_csv(RES / "identity.tsv", sep="\t", index=False, float_format="%.6g")

G = res[res.group == "gap"]; C = res[res.group == "control"]; PC = res[res.group == "poscontrol"]
p5 = C.id_human.quantile(0.05)
bs = []
rb = np.random.default_rng(SEED)
gv, cv = G.id_human.values, C.id_human.values
for _ in range(5000):
    bs.append(np.median(rb.choice(cv, len(cv))) - np.median(rb.choice(gv, len(gv))))
out = dict(n_gap=len(G), n_control=len(C), gap_median=G.id_human.median(), control_median=C.id_human.median(),
           gap_q25=G.id_human.quantile(.25), gap_q75=G.id_human.quantile(.75),
           control_q25=C.id_human.quantile(.25), control_q75=C.id_human.quantile(.75),
           median_diff=C.id_human.median() - G.id_human.median(), ci_low=np.percentile(bs, 2.5), ci_high=np.percentile(bs, 97.5),
           mannwhitney_p=mannwhitneyu(gv, cv, alternative="two-sided")[1], control_p5=p5,
           gap_below_p5=int((G.id_human < p5).sum()), poscontrol_below_p5=int((PC.id_human < p5).sum()),
           gap_hlen_median=G.hlen.median(), control_hlen_median=C.hlen.median(),
           persistent_median=G[G.persistent == "True"].id_human.median(), intermittent_median=G[G.persistent == "False"].id_human.median())
for s in NAMED:
    out[f"id_{s}"] = float(G.id_human[G.symbol == s].iloc[0])
pd.DataFrame([out]).T.reset_index().rename(columns={"index": "key", 0: "value"}).to_csv(RES / "identity_summary.tsv", sep="\t", index=False)
for k, v in out.items():
    print(k, v)
print(PC[["symbol", "mgi_symbol", "id_human"]].to_string())
