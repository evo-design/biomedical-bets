"""Step 4. Regional comparison of CSF and plasma effects within 120 kb of rs12572781 (chr10:16,441,082).
For every SNV in both studies (allele frequency 2.5-97.5% in each), the effect of the alphabetically first allele is
compared: Spearman correlation over the region, and the sign test restricted to SNVs with CSF P < 1e-30 (the CSF
signal). LD (1000 Genomes EUR dosage r) with rs12572781-A and rs1055338-C is attached for plotting.

Outputs: results/regional_effects.tsv (one row per SNV), results/regional_stats.tsv."""
import numpy as np
from scipy.stats import spearmanr

from common import RES, dosage, load, panel

IDX, W = 16441082, 120000


def table(label):
    out, dup = {}, set()
    for pos, rows in load(label).items():
        if abs(pos - IDX) > W:
            continue
        for r in rows:
            if len(r["ea"]) != 1 or len(r["oa"]) != 1:
                continue
            a1, a2 = sorted((r["ea"], r["oa"]))
            k = (pos, a1, a2)
            b1 = r["beta"] if r["ea"] == a1 else -r["beta"]
            f1 = None if r["eaf"] is None else (r["eaf"] if r["ea"] == a1 else 1 - r["eaf"])
            if k in out:
                dup.add(k)
            out[k] = (b1, r["se"], f1, r["p"])
    for k in dup:
        del out[k]
    return out


T = {k: table(k) for k in ("CSF_NABA", "CLSA_NABA", "cortex_NABA", "Knight_NABA", "GCKDp_NABA", "CSF_NAT", "CLSA_NAT")}
variants, H = panel()
D = dosage(H).astype(float)
vix = {(v[0], *sorted((v[1], v[2]))): i for i, v in enumerate(variants)}


def nd(pos, allele):
    i = next(i for i, v in enumerate(variants) if v[0] == pos and allele in (v[1], v[2]))
    return D[i] if variants[i][2] == allele else 2 - D[i]


dA, dD = nd(16441082, "A"), nd(16513465, "C")
ok = lambda f: f is not None and 0.025 <= f <= 0.975

stats_rows = []


def compare(l1, l2, tag):
    a, b = T[l1], T[l2]
    ks = sorted(k for k in set(a) & set(b) if ok(a[k][2]) and ok(b[k][2]))
    r, _ = spearmanr([a[k][0] for k in ks], [b[k][0] for k in ks])
    far = [k for k in ks if abs(k[0] - IDX) > 20000]
    rf, _ = spearmanr([a[k][0] for k in far], [b[k][0] for k in far])
    strong = [k for k in ks if a[k][3] is not None and a[k][3] < 1e-30]
    opp = sum(np.sign(a[k][0]) != np.sign(b[k][0]) for k in strong)
    rs, _ = spearmanr([a[k][0] for k in strong], [b[k][0] for k in strong]) if len(strong) > 2 else (float("nan"), 0)
    stats_rows.append((tag, l1, l2, len(ks), r, len(far), rf, len(strong), int(opp), rs))
    return ks


ks = compare("CSF_NABA", "CLSA_NABA", "csf_vs_clsa")
compare("CSF_NABA", "Knight_NABA", "csf_vs_knight")
compare("cortex_NABA", "CLSA_NABA", "cortex_vs_clsa")
compare("CLSA_NABA", "Knight_NABA", "clsa_vs_knight")
compare("CSF_NAT", "CLSA_NAT", "csf_vs_clsa_NAT")
with open(RES / "regional_stats.tsv", "w") as fo:
    fo.write("comparison\tstudy1\tstudy2\tn_snv\tspearman\tn_snv_beyond_20kb\tspearman_beyond_20kb\t"
             "n_snv_study1_p_lt_1e-30\tn_opposite_sign\tspearman_strong\n")
    for r in stats_rows:
        fo.write("\t".join(f"{x:.4f}" if isinstance(x, float) else str(x) for x in r) + "\n")

with open(RES / "regional_effects.tsv", "w") as fo:
    fo.write("pos\tallele1\tallele2\tbeta_csf\tse_csf\tp_csf\tbeta_clsa\tse_clsa\tp_clsa\tr_with_A\tr_with_D\n")
    for k in ks:
        i = vix.get(k)
        if i is not None:
            x = D[i] if variants[i][2] == k[1] else 2 - D[i]     # dosage of allele1
            rA, rD = float(np.corrcoef(x, dA)[0, 1]), float(np.corrcoef(x, dD)[0, 1])
            rA, rD = f"{rA:+.4f}", f"{rD:+.4f}"
        else:
            rA = rD = "NA"
        c, p = T["CSF_NABA"][k], T["CLSA_NABA"][k]
        fo.write(f"{k[0]}\t{k[1]}\t{k[2]}\t{c[0]:.6f}\t{c[1]:.6f}\t{c[3]:.4g}\t{p[0]:.6f}\t{p[1]:.6f}\t{p[3]:.4g}\t{rA}\t{rD}\n")
print("\n".join("\t".join(map(str, r)) for r in stats_rows))
