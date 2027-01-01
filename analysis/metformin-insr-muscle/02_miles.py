"""Step 02: MILES crossover (SRA SRP126485), INSR exon 11 and FAS exon 6 PSI from recount3 junction counts.

Per run: reads on the skip and the two inclusion junctions. Per subject, period and tissue: runs summed, then
PSI = mean inclusion / (mean inclusion + skip). A pair is evaluable with at least 10 denominator reads in both periods;
the change (metformin minus placebo) gets a paired t 95% CI. Two exploratory artifact filters:
  library filter: drop a pair if either library has discordant inclusion junctions (binomial p < 0.001 against equal
                  counts) or no inclusion reads with at least 20 skip reads;
  run filter:     drop sequencing runs in which more than 2% of well-covered annotated junctions (expected count >= 20
                  given the run's depth and the tissue's mean junction profile) have zero reads, then re-sum.
Writes results/tables/miles_run_counts.tsv, miles_subject_psi.tsv, miles_run_complexity.tsv and
results/miles_summary.tsv.
"""
import numpy as np
import pandas as pd
from scipy import io, stats

from common import EVENTS, IN, RES, TAB, paired_ci, parse_miles_title, psi, read_tsv

P = IN / "recount3"
rr = read_tsv(P / "sra.junctions.SRP126485.ALL.RR.gz", usecols=["chromosome", "start", "end", "annotated"])
ids = read_tsv(P / "sra.junctions.SRP126485.ALL.ID.gz")
md = read_tsv(P / "sra.sra.SRP126485.MD.gz").set_index("rail_id").loc[ids.rail_id]
mm = io.mmread(P / "sra.junctions.SRP126485.ALL.MM.gz").tocsr()
assert mm.shape == (len(rr), len(ids)) and len(ids) == 100

# ---------------- per-run junction counts ----------------
rows = []
for ev, (ch, sk, inc) in EVENTS.items():
    for lab, (s, e) in [("skip", sk), ("inc1", inc[0]), ("inc2", inc[1])]:
        hit = np.where((rr.chromosome == ch) & (rr.start == s) & (rr.end == e))[0]
        if len(hit) != 1:
            raise SystemExit(f"{ev} {lab} {ch}:{s}-{e} matched {len(hit)} junction rows")
        v = np.asarray(mm[hit[0]].todense()).ravel()
        rows += [dict(event=ev, lab=lab, run=r, title=t, count=c)
                 for r, t, c in zip(md.external_id, md.sample_title, v)]
rc = pd.DataFrame(rows).pivot_table(index=["event", "run", "title"], columns="lab", values="count").reset_index()
rc[["subject", "arm", "tissue"]] = pd.DataFrame([parse_miles_title(t) for t in rc.title], index=rc.index)
rc.to_csv(TAB / "miles_run_counts.tsv", sep="\t", index=False)

# ---------------- run complexity (exploratory run filter) ----------------
ann = np.where(rr.annotated.values == 1)[0]
X = mm[ann].toarray().astype(float)
tot = X.sum(0)
tissue = np.array(["Muscle" if "Muscle" in t else "Adipose" for t in md.sample_title])
cx = []
for t in ["Muscle", "Adipose"]:
    cols = np.where(tissue == t)[0]
    prop = (X[:, cols] / tot[cols]).mean(1)  # tissue mean share of junction reads per junction
    for j in cols:
        sel = prop * tot[j] >= 20
        cx.append(dict(run=md.external_id.values[j], title=md.sample_title.values[j], tissue=t, jx_total=int(tot[j]),
                       n_sel=int(sel.sum()), zero_frac=round((X[sel, j] == 0).mean(), 4)))
cx = pd.DataFrame(cx).sort_values(["tissue", "zero_frac"])
cx.to_csv(TAB / "miles_run_complexity.tsv", sep="\t", index=False)
bad_runs = set(cx.run[cx.zero_frac > 0.02])
del X, mm


def subject_table(counts):
    s = counts.groupby(["event", "tissue", "subject", "arm"])[["inc1", "inc2", "skip"]].sum().reset_index()
    s["psi"], s["den"] = psi(s.inc1, s.inc2, s.skip)
    w = s.pivot(index=["event", "tissue", "subject"], columns="arm", values=["inc1", "inc2", "skip", "den", "psi"])
    w.columns = [f"{a}_{'met' if b == 'Metformin' else 'pla'}" for a, b in w.columns]
    return w.reset_index()


def libflag(sk, i1, i2):
    if i1 + i2 > 0 and stats.binomtest(int(i1), int(i1 + i2), 0.5).pvalue < 0.001:
        return "discordant_inc"
    if i1 + i2 == 0 and sk >= 20:
        return "zero_inc"
    return ""


sp = subject_table(rc)
for a in ("pla", "met"):
    sp[f"flag_{a}"] = [libflag(*x) for x in zip(sp[f"skip_{a}"], sp[f"inc1_{a}"], sp[f"inc2_{a}"])]
sp["evaluable"] = (sp.den_pla >= 10) & (sp.den_met >= 10)
sp["dpsi"] = sp.psi_met - sp.psi_pla
sp.to_csv(TAB / "miles_subject_psi.tsv", sep="\t", index=False)

out = []
for (ev, ti), d in sp.groupby(["event", "tissue"]):
    e = d[d.evaluable]
    sets = {"all": e, "library_filter": e[(e.flag_pla == "") & (e.flag_met == "")]}
    for name, x in sets.items():
        if len(x) < 2:
            out.append(dict(event=ev, tissue=ti, set=name, n_pairs=len(x)))
            continue
        r = paired_ci(x.dpsi)
        out.append(dict(event=ev, tissue=ti, set=name, n_pairs=r["n"], psi_pla=x.psi_pla.mean(), psi_met=x.psi_met.mean(),
                        dpsi=r["est"], lo=r["lo"], hi=r["hi"], half=r["half"], p=r["p"],
                        median_den=float(np.median(np.r_[x.den_pla, x.den_met])),
                        flagged=";".join(f"{s}:{fp or '-'}/{fm or '-'}" for s, fp, fm in
                                         zip(e.subject, e.flag_pla, e.flag_met) if fp or fm) if name != "all" else ""))
sq = subject_table(rc[~rc.run.isin(bad_runs)])
sq["evaluable"] = (sq.den_pla >= 10) & (sq.den_met >= 10)
for (ev, ti), d in sq.groupby(["event", "tissue"]):
    x = d[d.evaluable]
    if len(x) < 3:
        continue
    r = paired_ci(x.psi_met - x.psi_pla)
    out.append(dict(event=ev, tissue=ti, set="run_filter", n_pairs=r["n"], psi_pla=x.psi_pla.mean(),
                    psi_met=x.psi_met.mean(), dpsi=r["est"], lo=r["lo"], hi=r["hi"], half=r["half"], p=r["p"],
                    median_den=float(np.median(np.r_[x.den_pla, x.den_met]))))
res = pd.DataFrame(out)
res.to_csv(RES / "miles_summary.tsv", sep="\t", index=False)
print(res.drop(columns="flagged").round(4).to_string(index=False))

# libraries flagged by the library filter among evaluable muscle INSR pairs; runs removed by the run filter
mu = sp[(sp.event == "INSR_ex11") & (sp.tissue == "Muscle") & sp.evaluable]
n_lib = 2 * len(mu)
n_flag = int((mu.flag_pla != "").sum() + (mu.flag_met != "").sum())
print(f"library filter: {n_flag} of {n_lib} evaluable muscle libraries flagged")
print(f"run filter: {len(bad_runs)} of {len(cx)} runs dropped "
      f"({(cx[cx.run.isin(bad_runs)].tissue == 'Muscle').sum()} muscle, {(cx[cx.run.isin(bad_runs)].tissue == 'Adipose').sum()} adipose)")
pd.DataFrame([dict(item="library_filter_flagged", value=n_flag), dict(item="library_filter_libraries", value=n_lib),
              dict(item="run_filter_dropped", value=len(bad_runs)), dict(item="runs", value=len(cx)),
              dict(item="run_filter_dropped_muscle", value=int((cx[cx.run.isin(bad_runs)].tissue == "Muscle").sum())),
              dict(item="run_filter_dropped_adipose", value=int((cx[cx.run.isin(bad_runs)].tissue == "Adipose").sum()))]
             ).to_csv(RES / "miles_filters.tsv", sep="\t", index=False)
