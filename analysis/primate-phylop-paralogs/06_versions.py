"""Step 06. How the regime exons score in other primate tracks: the authors' corrected primate phyloP (2026), the
primate likelihood-ratio subtrack UCSC serves beside the 2023 track, and the independent multiz 30-way phyloP.
  absolute rule:          pos12 mean <= 0.15 (the regime's own primate cut-off)
  quantile-matched rule:  q0 = share of all scored exons with 2023 primate pos12 mean <= 0.15; an exon is relaxed in
                          track X if its pos12 mean is at or below the q0 quantile of track X over all scored exons
Writes results/versions_table.tsv, results/versions_tests.tsv, results/regime_exons.tsv, results/scatter_hist.tsv,
results/example_bases.tsv and DATA/.../scored_all.tsv.gz."""
import numpy as np, pandas as pd, pyBigWig
from scipy.stats import pearsonr, mannwhitneyu
from common import OWN, RES, TRACKS, REGIME_PRIM

sc = pd.read_csv(OWN / "sets.tsv.gz", sep="\t")
for n in ["prim2026", "p30", "primLRT2023"]:
    s = pd.read_csv(OWN / f"scores_{n}.tsv.gz", sep="\t")
    sc = sc.merge(s[["exon_id", f"{n}_p12", f"{n}_cov12"]], on="exon_id", how="left")
sc = sc.merge(pd.read_csv(OWN / "dupflags.tsv", sep="\t"), on="exon_id", how="left")
tracks = ["prim2023", "prim2026", "primLRT2023", "p30", "mam2023"]
q0 = (sc.prim2023_p12 <= REGIME_PRIM).mean()
thr = {t: sc[f"{t}_p12"].quantile(q0) for t in tracks}
for t in tracks:
    sc[f"{t}_pct"] = sc[f"{t}_p12"].rank(pct=True) * 100
print(f"06_versions: scored exons {len(sc)}; q0 {q0:.5f}; thresholds", {k: round(v, 4) for k, v in thr.items()})
sets = {"regime": sc.regime, "regime_dup": sc.regime & (sc.dup == True), "regime_single": sc.regime & (sc.single == True),
        "regime_inter": sc.regime & (sc.inter == True), "matched": sc.matched, "fast_controls": sc.pc_dd,
        "named_controls": sc.pc_named}
rows = []
for nm, m in sets.items():
    s = sc[m]
    for t in tracks:
        v = s[f"{t}_p12"]
        nn = int(v.notna().sum())
        rows.append(dict(set=nm, track=t, n=len(s), n_scored=nn, median=v.median(), threshold_q=thr[t],
                         n_relaxed_q=int((v <= thr[t]).sum()), frac_relaxed_q=(v <= thr[t]).sum() / max(1, nn),
                         n_le015=int((v <= REGIME_PRIM).sum()), frac_le015=(v <= REGIME_PRIM).sum() / max(1, nn),
                         n_neg=int((v < 0).sum()), median_pct=s[f"{t}_pct"].median()))
V = pd.DataFrame(rows)
V.to_csv(RES / "versions_table.tsv", sep="\t", index=False, float_format="%.6f")
pd.set_option("display.width", 220)
print(V[V.set.isin(["regime", "matched", "fast_controls", "named_controls"])].round(3).to_string())

tests = []
tests.append(dict(test="q0_share_prim2023_le015_all", value=q0, n=len(sc)))
nr = sc[~sc.regime & sc.prim2023_p12.notna() & sc.prim2026_p12.notna()]
tests.append(dict(test="r_prim2023_prim2026_nonregime", value=pearsonr(nr.prim2023_p12, nr.prim2026_p12)[0], n=len(nr)))
lr = sc[~sc.regime & sc.prim2023_p12.notna() & sc.primLRT2023_p12.notna()]
tests.append(dict(test="r_prim2023_primLRT2023_nonregime", value=pearsonr(lr.prim2023_p12, lr.primLRT2023_p12)[0], n=len(lr)))
reg, mat = sc[sc.regime], sc[sc.matched]
for t in ["prim2026", "primLRT2023", "p30"]:
    a, b = reg[f"{t}_p12"].dropna(), mat[f"{t}_p12"].dropna()
    tests.append(dict(test=f"mannwhitney_p_regime_vs_matched_{t}", value=mannwhitneyu(a, b).pvalue, n=len(a)))
still = reg[reg.prim2026_p12 <= REGIME_PRIM]
tests += [dict(test="still_le015_prim2026_n", value=len(still), n=len(reg)),
          dict(test="still_le015_prim2026_frac_dup", value=(still.dup == True).mean(), n=len(still)),
          dict(test="still_le015_prim2026_frac_single", value=(still.single == True).mean(), n=len(still)),
          dict(test="still_le015_prim2026_frac_relaxed_p30", value=(still.p30_p12 <= thr["p30"]).mean(), n=len(still))]
allx = reg[(reg.prim2026_p12 <= REGIME_PRIM) & (reg.primLRT2023_p12 <= REGIME_PRIM) & (reg.p30_p12 <= thr["p30"])]
tests.append(dict(test="relaxed_in_prim2026_LRT_p30_n", value=len(allx), n=len(reg),
                  note=",".join(sorted(allx.gene_name.unique()))))
T = pd.DataFrame(tests)
T.to_csv(RES / "versions_tests.tsv", sep="\t", index=False, float_format="%.6g")
print(T.to_string())

keep = ["exon_id", "gene_name", "chrom", "start", "end", "strand", "length", "dup", "single", "inter",
        "named_pseudogene_parent"] + [f"{t}_p12" for t in tracks]
reg[keep].sort_values("exon_id").to_csv(RES / "regime_exons.tsv", sep="\t", index=False, float_format="%.4f")
sc[keep + ["regime", "matched", "pc_dd", "pc_named"]].to_csv(OWN / "scored_all.tsv.gz", sep="\t", index=False)

# 2D histogram of all scored exons (figure panel), 0.25-wide bins
xe = np.arange(-6, 12.01, 0.25); ye = np.arange(-6, 3.01, 0.25)
x = sc.mam2023_p12.clip(xe[0], xe[-1] - 1e-9); y = sc.prim2023_p12.clip(ye[0], ye[-1] - 1e-9)
H, _, _ = np.histogram2d(x, y, bins=[xe, ye])
hx, hy = np.meshgrid(xe[:-1], ye[:-1], indexing="ij")
pd.DataFrame({"mam_lo": hx.ravel(), "prim_lo": hy.ravel(), "n": H.ravel().astype(int)}).query("n > 0").to_csv(
    RES / "scatter_hist.tsv", sep="\t", index=False)

# per-base values at the example exon (FBXO38 exon 7, chr5:148409124-148409217)
ex_id = "chr5:148409124-148409217:+"
r = sc[sc.exon_id == ex_id].iloc[0]
p12 = set(np.load(OWN / "pos12.npz")[ex_id].tolist())
out = {"pos": np.arange(r.start, r.end + 1)}
for t in tracks:
    bw = pyBigWig.open(str(TRACKS[t])); c = r.chrom if r.chrom in bw.chroms() else f"hg38.{r.chrom}"
    out[t] = np.array(bw.values(c, int(r.start) - 1, int(r.end)), dtype=float)
E = pd.DataFrame(out); E["pos12"] = (E.pos - 1).isin(p12)
E.to_csv(RES / "example_bases.tsv", sep="\t", index=False, float_format="%.4f")
print("06_versions: example exon", r.gene_name, {t: round(float(r[f"{t}_p12"]), 3) for t in tracks})
