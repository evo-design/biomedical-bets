"""Same-species discordance of TOGA gene-loss calls, by contig N50 of the assembly.

For every species with two or more TOGA hg38-reference assemblies, the most contiguous assembly (highest contig N50;
assemblies missing from the overview table, the HL...T telomere-to-telomere assemblies of 20 primates and the northern
tree shrew, have no N50 and rank first) is the comparison
assembly and every other assembly is a test assembly. For each pair, over genes called in both:
  forward discordance f = share of the test assembly's loss (L) calls that the comparison assembly calls intact (I)
  reverse discordance r = share of the comparison assembly's L calls that the test assembly calls I
  excess = f - r  (false losses in the test assembly beyond the symmetric disagreement of two assemblies)
Pairs are grouped by the test assembly's contig N50 and the N50 ratio; one value per species (the mean of its pairs),
medians over species with a bootstrap over species. The similar-contiguity baseline (N50 ratio below 2) leaves out
haplotype pairs and pairs that are GenBank and RefSeq copies of one assembly.

Writes results/assemblies.tsv, L_share_by_bin.tsv, pairs.tsv, pair_bins.tsv, robustness.tsv, known_losses.tsv.
"""
import re

import numpy as np
import pandas as pd

from common import CODE, BINS, BIN_LABELS, DL, RES, class_matrix, assembly_table, save_matrix

RES.mkdir(parents=True, exist_ok=True)
m, W = class_matrix()
save_matrix(W)
print("matrix", W.shape)
A = assembly_table(m, W)
print("class totals", A[["I", "PI", "UL", "L", "M", "PM", "PG"]].sum().to_dict())
A.drop(columns=["lineage"]).sort_values("assembly").to_csv(RES / "assemblies.tsv", sep="\t", index=False, float_format="%.6g")

# ---- share of all loss calls by contig N50 bin
sh = A.groupby("bin").agg(n_assemblies=("L", "size"), L=("L", "sum"), median_L_inflation=("L_inflation", "median"))
sh["share"] = sh.L / A.L.sum()
sh = sh.reindex(BIN_LABELS + ["no N50"])
sh.to_csv(RES / "L_share_by_bin.tsv", sep="\t", float_format="%.6g")
print(sh)

# ---- same-species pairs
I_, PI_, L_ = CODE["I"], CODE["PI"], CODE["L"]
CORE = [CODE[c] for c in ("I", "PI", "L", "UL")]
A["rank_n50"] = A.n50.fillna(1e13)
# two siamang assemblies lack an N50; the main T2T assembly (HLsymSynT) is ranked above the other (HLsymSynEET)
A.loc[A.assembly == "HLsymSynEET", "rank_n50"] = 1e12
rows = []
for sp, sub in A.groupby("species_dir"):
    if len(sub) < 2:
        continue
    sub = sub.sort_values(["rank_n50", "assembly"], ascending=[False, True])  # equal N50: first name wins
    best = sub.iloc[0]
    for t in sub.iloc[1:].itertuples(index=False):
        b, x = W[best.assembly].values, W[t.assembly].values
        ok = (b >= 0) & (x >= 0)
        b, x = b[ok], x[ok]
        tL, bL = x == L_, b == L_
        core = np.isin(b, CORE) & np.isin(x, CORE)
        pair = f"{best.assembly}|{t.assembly}"
        hap = bool(re.search(r"(1A\|.*1B|1B\|.*1A|2A\|.*2B|2B\|.*2A)", pair)) or (
            best.assembly.rstrip("B") == t.assembly.rstrip("B") and (best.assembly.endswith("B") or t.assembly.endswith("B")))
        # GenBank (GCA) and RefSeq (GCF) copies of one assembly: same accession number and same contig N50
        acc_b, acc_t = (re.search(r"GC[AF]_(\d+)", str(a_)) for a_ in (best.accession, t.accession))
        same = bool(acc_b and acc_t and acc_b.group(1) == acc_t.group(1) and best.n50 == t.n50)
        rows.append(dict(
            species=sp, best=best.assembly, test=t.assembly, best_n50=best.n50, test_n50=t.n50, best_no_n50=bool(best.no_n50),
            haplotype_pair=hap, same_assembly=same, n_both=int(ok.sum()),
            test_L=int(tL.sum()), fwd_n=int((tL & (b == I_)).sum()), fwd_ipi_n=int((tL & np.isin(b, [I_, PI_])).sum()),
            best_L=int(bL.sum()), rev_n=int((bL & (x == I_)).sum()), rev_ipi_n=int((bL & np.isin(x, [I_, PI_])).sum()),
            core_test_L=int((tL & core).sum()), core_fwd_n=int((tL & core & (b == I_)).sum()),
            core_best_L=int((bL & core).sum()), core_rev_n=int((bL & core & (x == I_)).sum()),
            test_L_total=int(t.L), best_L_total=int(best.L)))
P = pd.DataFrame(rows)
P["f"] = P.fwd_n / P.test_L
P["r"] = P.rev_n / P.best_L
P["excess"] = P.f - P.r
P["excess_ipi"] = P.fwd_ipi_n / P.test_L - P.rev_ipi_n / P.best_L
P["excess_core"] = P.core_fwd_n / P.core_test_L - P.core_rev_n / P.core_best_L
P["ratio"] = np.where(P.best_no_n50, np.inf, P.best_n50 / P.test_n50)
P["test_bin"] = pd.cut(P.test_n50, bins=BINS, labels=BIN_LABELS, right=False).astype(str)
P = P.sort_values(["species", "test"]).reset_index(drop=True)
P.to_csv(RES / "pairs.tsv", sep="\t", index=False, float_format="%.6g")
print(f"pairs {len(P)}, species {P.species.nunique()}")

rng = np.random.default_rng(20261227)


# counts behind each excess metric: forward hits, test losses, reverse hits, comparison losses
METRIC_COLS = {"excess": ("fwd_n", "test_L", "rev_n", "best_L"),
               "excess_ipi": ("fwd_ipi_n", "test_L", "rev_ipi_n", "best_L"),
               "excess_core": ("core_fwd_n", "core_test_L", "core_rev_n", "core_best_L")}


def summarize(q, label, col="excess", B=4000):
    q = q.dropna(subset=[col])
    fn, tn, rn, bn = METRIC_COLS[col]
    q = q.assign(f_m=q[fn] / q[tn], r_m=q[rn] / q[bn])
    s = q.groupby("species")[["f_m", "r_m", col]].mean()
    if len(s) == 0:
        return dict(selection=label, n_pairs=0, n_species=0)
    bs = np.median(rng.choice(s[col].values, size=(B, len(s)), replace=True), axis=1)
    return dict(selection=label, metric=col, n_pairs=len(q), n_species=len(s), median_f=s.f_m.median(),
                median_r=s.r_m.median(), median_excess=s[col].median(), ci_lo=np.percentile(bs, 2.5),
                ci_hi=np.percentile(bs, 97.5), pooled_f=q[fn].sum() / q[tn].sum(), pooled_r=q[rn].sum() / q[bn].sum(),
                pooled_excess=q[fn].sum() / q[tn].sum() - q[rn].sum() / q[bn].sum(),
                n_species_ge_020=int((s[col] >= 0.20).sum()))


# haplotype pairs (an incomplete alternate haplotype against its primary) and GenBank/RefSeq copies of one assembly
# are left out of every contiguity comparison; at ratio >= 10 this removes two 50-500 kb pairs
r10 = (P.ratio >= 10) & ~P.haplotype_pair & ~P.same_assembly
out = [summarize(P[r10 & (P.test_bin == lb)], f"ratio>=10 & test {lb}") for lb in BIN_LABELS]
out.append(summarize(P[r10], "ratio>=10 & any test N50"))
# the similar-contiguity baseline leaves out haplotype pairs and GenBank/RefSeq copies of one assembly
out.append(summarize(P[(P.ratio < 2) & ~P.haplotype_pair & ~P.same_assembly], "ratio<2 & not haplotype pair"))
out.append(summarize(P[(P.ratio < 2) & ~P.same_assembly], "ratio<2 & all"))
out.append(summarize(P[(P.ratio >= 2) & (P.ratio < 10) & (P.test_bin == "<50kb")], "2<=ratio<10 & test <50kb"))
out.append(summarize(P[P.test_bin == "<50kb"], "all ratios & test <50kb"))
Bt = pd.DataFrame(out)
Bt.to_csv(RES / "pair_bins.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 250)
pd.set_option("display.max_columns", 30)
print(Bt.to_string())

# ---- robustness of the headline bin (test contig N50 < 50 kb, ratio >= 10)
F = P[r10 & (P.test_bin == "<50kb")]
s = F.groupby("species").excess.mean()
loso = [s.drop(k).median() for k in s.index]
rob = [summarize(F, "headline", "excess"), summarize(F, "intact = I or PI", "excess_ipi"),
       summarize(F, "genes called I, PI, L, or UL in both", "excess_core"),
       summarize(F[~F.best_no_n50], "comparison assembly has an N50 (no T2T partner)", "excess")]
R = pd.DataFrame(rob)
# leave-one-species-out range of the headline median (headline row only)
R["loso_min"] = np.where(R.selection == "headline", min(loso), np.nan)
R["loso_max"] = np.where(R.selection == "headline", max(loso), np.nan)
R.to_csv(RES / "robustness.tsv", sep="\t", index=False, float_format="%.6g")
print(R.to_string())
G5 = P[r10 & (P.test_bin == ">=5Mb")]
print(">=5Mb ratio>=10 pairs:", len(G5), "with a no-N50 (T2T) comparison:", int(G5.best_no_n50.sum()))

# ---- known losses as positive controls: no assembly of the species should call them intact
ms = pd.read_csv(DL / "mane" / "MANE.GRCh38.v1.5.summary.txt.gz", sep="\t")
ms = ms[ms.MANE_status == "MANE Select"]
sym2g = dict(zip(ms.symbol, ms.Ensembl_Gene.str.split(".").str[0]))
multi = A.groupby("species_dir").filter(lambda d: len(d) >= 2)
crow = []
for a in multi.itertuples(index=False):
    lin = a.lineage if isinstance(a.lineage, str) else ""
    tests = []
    if "Cetacea" in lin:
        tests += ["UCP1", "KLK8", "MMP12"]
    if ("Pholidota" in lin) or ("Xenarthra" in lin) or ("Pilosa" in lin):
        tests += ["UCP1"]
    if "Felidae" in lin:
        tests.append("TAS1R2")
    for g in tests:
        eg = sym2g[g]
        code = int(W.at[eg, a.assembly]) if eg in W.index else -1
        crow.append(dict(species=a.species_dir, assembly=a.assembly, contig_n50=a.n50, gene=g,
                         cls=("no call" if code < 0 else list(CODE)[code])))
C = pd.DataFrame(crow).sort_values(["species", "gene", "assembly"])
C.to_csv(RES / "known_losses.tsv", sep="\t", index=False)
inst = C.groupby(["species", "gene"]).cls.apply(lambda x: not x.isin(["I", "PI"]).any())
print("known-loss instances never called intact:", int(inst.sum()), "of", len(inst))
print(inst[~inst])
