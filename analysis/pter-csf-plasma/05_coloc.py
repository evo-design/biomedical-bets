"""Step 5. Colocalisation of CSF and plasma N-acetyl-beta-alanine signals across chr10:16.30-16.60 Mb.

coloc.abf (Giambartolomei et al. 2014; Wakefield approximate Bayes factors for quantitative traits, prior SD 0.15 x
sdY, sdY estimated from the variance of beta, allele frequency and N; priors p1 = p2 = 1e-4, p12 = 1e-5), in Python.
Both studies are first conditioned on rs1055338-C (the second, concordant signal) and rs28876746-A (the rarer
background) with summary-statistic conditioning on 1000 Genomes EUR LD; SNVs nearly collinear with the conditioning
set (R^2 >= 0.9) are dropped. SNVs: shared biallelic SNVs present in the panel with matching alleles, minor allele
frequency >= 1% in both studies, palindromic SNVs with minor allele frequency above 40% removed.
Controls: two plasma cohorts (CLSA x GCKD), CSF x brain (expected to share a variant), and CSF N-acetyl-beta-alanine x
plasma N-acetylalanine (expected not to). A prior sensitivity run varies p12.

Output: results/coloc.tsv, results/coloc_prior.tsv, results/coloc_lead_ld.tsv (r^2 of the primary leads with
rs12572781 and rs10795395)."""
import numpy as np

from common import MARK, RES, dosage, get, load, panel

P1, P2 = 1e-4, 1e-4
variants, H = panel()
G = dosage(H).astype(float)
kg = {}
for i, v in enumerate(variants):
    kg.setdefault(v[0], []).append(i)
pal = lambda a, b: {a, b} in ({"A", "T"}, {"C", "G"})


def kg_find(pos, a1, a2):
    for i in kg.get(pos, []):
        if {variants[i][1], variants[i][2]} == {a1, a2}:
            return i
    return None


def harmonise(s1, s2):
    rows = []
    for pos in sorted(set(s1) & set(s2)):
        for r1 in s1[pos]:
            if len(r1["ea"]) != 1 or len(r1["oa"]) != 1:
                continue
            i = kg_find(pos, r1["oa"], r1["ea"])
            if i is None:
                continue
            ref, alt = variants[i][1], variants[i][2]
            g1, g2 = get(s1, pos, ref, alt), get(s2, pos, ref, alt)
            if g1 is None or g2 is None or g1["eaf_alt"] is None or g2["eaf_alt"] is None:
                continue
            m1, m2 = min(g1["eaf_alt"], 1 - g1["eaf_alt"]), min(g2["eaf_alt"], 1 - g2["eaf_alt"])
            if m1 < 0.01 or m2 < 0.01:
                continue
            if pal(ref, alt) and (m1 > 0.4 or m2 > 0.4):
                continue
            rows.append((pos, ref, alt, i, g1, g2))
            break
    return rows


def sdY_est(vb, maf, n):
    oneover = 1 / vb
    nvx = 2 * n * maf * (1 - maf)
    return np.sqrt((oneover @ nvx) / (oneover @ oneover))


def labf(z, V, sdY):
    W = (0.15 * sdY) ** 2
    r = W / (W + V)
    return 0.5 * (np.log(1 - r) + r * z ** 2)


def logsum(x):
    m = x.max()
    return m + np.log(np.exp(x - m).sum())


def logdiff(a, b):
    m = max(a, b)
    return m + np.log(np.exp(a - m) - np.exp(b - m))


def coloc(l1, l2, p12):
    lH = np.array([0.0, np.log(P1) + logsum(l1), np.log(P2) + logsum(l2),
                   np.log(P1) + np.log(P2) + logdiff(logsum(l1) + logsum(l2), logsum(l1 + l2)),
                   np.log(p12) + logsum(l1 + l2)])
    return np.exp(lH - logsum(lH))


def prepare(lab1, lab2, cond):
    s1, s2 = load(lab1), load(lab2)
    rows = harmonise(s1, s2)
    if cond:   # SNVs monomorphic in the European panel carry no LD information and are dropped before conditioning
        mono = [r for r in rows if G[r[3]].std() == 0]
        if mono:
            print(f"  {lab1} x {lab2}: dropping {len(mono)} SNV(s) monomorphic in the panel: {[r[0] for r in mono]}")
        rows = [r for r in rows if G[r[3]].std() > 0]
    pos = np.array([r[0] for r in rows])
    idx = np.array([r[3] for r in rows])
    b1 = np.array([r[4]["beta_alt"] for r in rows]); se1 = np.array([r[4]["se"] for r in rows])
    b2 = np.array([r[5]["beta_alt"] for r in rows]); se2 = np.array([r[5]["se"] for r in rows])
    f1 = np.array([r[4]["eaf_alt"] for r in rows]); f2 = np.array([r[5]["eaf_alt"] for r in rows])
    n1 = np.array([r[4]["n"] for r in rows], float); n2 = np.array([r[5]["n"] for r in rows], float)
    sd1 = sdY_est(se1 ** 2, np.minimum(f1, 1 - f1), n1)
    sd2 = sdY_est(se2 ** 2, np.minimum(f2, 1 - f2), n2)
    z1, z2, V1, V2 = b1 / se1, b2 / se2, se1 ** 2, se2 ** 2
    if cond:
        ci = []
        for m in cond:
            p0, ref, alt = MARK[m]
            k = [j for j, r in enumerate(rows) if r[0] == p0 and {r[1], r[2]} == {ref, alt}]
            if not k:
                raise RuntimeError(f"{lab1} x {lab2}: conditioning marker {m} not in the SNV set")
            ci.append(k[0])
        Gi = G[[r[3] for r in rows]]
        Gi = (Gi - Gi.mean(1, keepdims=True)) / Gi.std(1, keepdims=True)
        RjS = (Gi @ Gi[ci].T) / Gi.shape[1]
        A = RjS @ np.linalg.inv(RjS[ci])
        q = np.clip(np.einsum("ij,ij->i", A, RjS), 0, 0.999)
        z1 = (z1 - A @ z1[ci]) / np.sqrt(1 - q)
        z2 = (z2 - A @ z2[ci]) / np.sqrt(1 - q)
        V1, V2 = V1 / (1 - q), V2 / (1 - q)
        keep = np.ones(len(rows), bool)
        keep[ci] = False
        keep &= q < 0.9
        z1, z2, V1, V2, pos, idx = z1[keep], z2[keep], V1[keep], V2[keep], pos[keep], idx[keep]
    return pos, idx, z1, z2, V1, V2, sd1, sd2


def r2(i, j):
    """Squared dosage correlation of two panel variants in the 503 Europeans."""
    return float(np.corrcoef(G[i], G[j])[0, 1] ** 2)


ia, ib = (kg_find(MARK[m][0], MARK[m][1], MARK[m][2]) for m in ("A", "B"))
if ia is None or ib is None:
    raise RuntimeError("rs12572781 or rs10795395 missing from the panel")


plan = [("primary", "CSF_NABA", "CLSA_NABA", ("D", "C")),
        ("control: two plasma cohorts", "CLSA_NABA", "GCKDp_NABA", ("D", "C")),
        ("control: CSF and brain", "CSF_NABA", "cortex_NABA", ("D", "C")),
        ("control: N-acetylalanine", "CSF_NABA", "CLSA_NAAla", ("D", "C")),
        ("unconditioned", "CSF_NABA", "CLSA_NABA", ())]
with open(RES / "coloc.tsv", "w") as fo, open(RES / "coloc_prior.tsv", "w") as fp, \
        open(RES / "coloc_lead_ld.tsv", "w") as fl:
    fo.write("analysis\ttrait1\ttrait2\tconditioned_on\tn_snv\tPP.H0\tPP.H1\tPP.H2\tPP.H3\tPP.H4\tlead1_pos\tlead1_z\t"
             "lead2_pos\tlead2_z\ttop_shared_pos\tsign_product\n")
    fp.write("analysis\tp12\tPP.H3\tPP.H4\n")
    fl.write("analysis\tlead\ttrait\tpos\tr2_with_rs12572781\tr2_with_rs10795395\n")
    for tag, a, b, c in plan:
        pos, idx, z1, z2, V1, V2, sd1, sd2 = prepare(a, b, c)
        l1, l2 = labf(z1, V1, sd1), labf(z2, V2, sd2)
        pp = coloc(l1, l2, 1e-5)
        jt, j1, j2 = np.argmax(l1 + l2), np.argmax(np.abs(z1)), np.argmax(np.abs(z2))
        fo.write(f"{tag}\t{a}\t{b}\t{'+'.join(c) or 'none'}\t{len(z1)}\t" + "\t".join(f"{x:.6f}" for x in pp) +
                 f"\t{pos[j1]}\t{z1[j1]:.3f}\t{pos[j2]}\t{z2[j2]:.3f}\t{pos[jt]}\t{int(np.sign(z1[jt] * z2[jt]))}\n")
        if tag == "primary":   # linkage disequilibrium of each conditioned lead with the tag and the common background
            for lead, trait, j in (("lead1", a, j1), ("lead2", b, j2)):
                fl.write(f"{tag}\t{lead}\t{trait}\t{pos[j]}\t{r2(idx[j], ia):.6f}\t{r2(idx[j], ib):.6f}\n")
            for p12 in (1e-6, 5e-6, 1e-5, 2e-5, 5e-5):
                q = coloc(l1, l2, p12)
                fp.write(f"{tag}\t{p12:g}\t{q[3]:.6f}\t{q[4]:.6f}\n")
        print(tag, a, b, len(z1), " ".join(f"{x:.4f}" for x in pp))
