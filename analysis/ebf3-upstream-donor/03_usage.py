"""Donor usage at EBF3 exon 8 and at the two control loci, from Snaptron junction records.

For each locus, the "local" junctions share the acceptor-side anchor and end within 30 nt of the main donor. Reads
are summed per unit: GTEx donor x tissue (SMTSD), HDBR (ERP016243) individual x organism part, or single run for the
whole recount3 SRA compilation. Writes results/gtex_units.tsv, results/gtex_brain_units_all.tsv (every GTEx brain
donor x region in the sample table), results/hdbr_units.tsv, results/sra_runs.tsv, and
results/junction_ends.tsv (every local junction end with its read total, to show which ends occur).
"""
import collections
import csv

from common import SNAP, RES, LOCI, WINDOW

RES.mkdir(parents=True, exist_ok=True)


def load(db, locus):
    """Return {rail_id: [main, alt, local]} and a Counter of local junction ends."""
    L = LOCI[locus]
    cnt = collections.defaultdict(lambda: [0, 0, 0])
    ends = collections.Counter()
    seen = set()
    with open(SNAP / f"{L['file']}.{db}.snap") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hdr)}
        for line in f:
            x = line.rstrip("\n").split("\t")
            sid = x[ix["snaptron_id"]]
            if sid in seen:
                continue
            seen.add(sid)
            st, en = int(x[ix["start"]]), int(x[ix["end"]])
            if st != L["anchor"] or abs(en - L["main"]) > WINDOW:
                continue
            tot = 0
            for tok in x[ix["samples"]].strip(",").split(","):
                r, c = tok.split(":")
                c = int(c)
                tot += c
                cnt[r][2] += c
                if en == L["main"]:
                    cnt[r][0] += c
                elif L["alt"] is not None and en == L["alt"]:
                    cnt[r][1] += c
            if tot != int(x[ix["coverage_sum"]]):
                raise SystemExit(f"read total mismatch for junction {sid}")
            ends[(en, x[ix["annotated"]], x[ix["left_motif"]] + "-" + x[ix["right_motif"]])] += tot
    return cnt, ends


def attr(a, key):
    for kv in a.split("|"):
        if ";;" in kv:
            k, v = kv.split(";;", 1)
            if k.strip().lower() == key.lower():
                return v.strip()
    return ""


ends_rows = []
# ---------------- GTEx v8 ----------------
gmeta = {}
with open(SNAP / "gtexv2_samples.tsv") as f:
    for x in csv.DictReader(f, delimiter="\t"):
        # donor-tissue units only: the 204 K-562 leukemia cell line runs have no donor ID (SUBJID), and 133 runs have
        # no tissue (SMTSD); without this they would pool into one "unit" per tissue (K-562) or per donor
        if not x["SUBJID"] or not x["SMTSD"]:
            continue
        gmeta[x["rail_id"]] = (x["SUBJID"], x["SMTSD"])
gt_rows = []
for locus in LOCI:
    cnt, ends = load("gtexv2", locus)
    ends_rows += [("gtexv2", locus) + k + (v,) for k, v in ends.items()]
    unit = collections.defaultdict(lambda: [0, 0, 0])
    for rail, v in cnt.items():
        if rail in gmeta:
            for i in range(3):
                unit[gmeta[rail]][i] += v[i]
    gt_rows += [(locus, d, t, *v) for (d, t), v in unit.items()]
gt_rows.sort()
with open(RES / "gtex_units.tsv", "w") as o:
    o.write("locus\tdonor\ttissue\tmain\talt\tlocal\n")
    for r in gt_rows:
        o.write("\t".join(map(str, r)) + "\n")
# every GTEx brain donor x region unit in the sample table, with or without exon 8 junction reads
with open(RES / "gtex_brain_units_all.tsv", "w") as o:
    o.write("donor\ttissue\n")
    for d, t in sorted({u for u in gmeta.values() if u[1].startswith("Brain")}):
        o.write(f"{d}\t{t}\n")

# ---------------- recount3 SRA (srav3h) ----------------
cnts, rails = {}, set()
for locus in LOCI:
    cnt, ends = load("srav3h", locus)
    cnts[locus] = cnt
    rails |= set(cnt)
    ends_rows += [("srav3h", locus) + k + (v,) for k, v in ends.items()]
smeta = {}
with open(SNAP / "srav3h_samples.tsv", errors="replace") as f:
    hdr = f.readline().rstrip("\n").split("\t")
    ix = {h: i for i, h in enumerate(hdr)}
    for line in f:
        x = line.rstrip("\n").split("\t")
        if x[0] in rails:
            g = lambda k: x[ix[k]] if ix.get(k) is not None and ix[k] < len(x) else ""  # noqa: E731
            smeta[x[0]] = dict(run=g("external_id"), study=g("study"), attrs=g("sample_attributes"))
missing = len(rails - set(smeta))
print(f"srav3h runs with local reads: {len(rails)}; without metadata: {missing}")
if missing:
    raise SystemExit("some srav3h runs have no metadata row")

run_rows, hdbr = [], collections.defaultdict(lambda: {lo: [0, 0, 0] for lo in LOCI})
hdbr_stage = {}
for rail in sorted(rails, key=int):
    md = smeta[rail]
    rec = [rail, md["run"], md["study"]]
    for locus in LOCI:
        rec += list(cnts[locus].get(rail, (0, 0, 0)))
    run_rows.append(rec)
    if md["study"] == "ERP016243":
        key = (attr(md["attrs"], "individual"), attr(md["attrs"], "organism part"))
        stage = attr(md["attrs"], "developmental stage")
        if hdbr_stage.setdefault(key, stage) != stage:
            raise SystemExit(f"HDBR unit {key} has more than one stage")
        for locus in LOCI:
            for i in range(3):
                hdbr[key][locus][i] += cnts[locus].get(rail, (0, 0, 0))[i]
with open(RES / "sra_runs.tsv", "w") as o:
    o.write("rail\trun\tstudy\t" + "\t".join(f"{lo}_{s}" for lo in LOCI for s in ("main", "alt", "local")) + "\n")
    for r in run_rows:
        o.write("\t".join(map(str, r)) + "\n")
with open(RES / "hdbr_units.tsv", "w") as o:
    o.write("individual\tpart\tstage\t" + "\t".join(f"{lo}_{s}" for lo in LOCI for s in ("main", "alt", "local")) + "\n")
    for key in sorted(hdbr):
        o.write("\t".join([key[0], key[1], hdbr_stage[key]] + [str(v) for lo in LOCI for v in hdbr[key][lo]]) + "\n")
with open(RES / "junction_ends.tsv", "w") as o:
    o.write("db\tlocus\tend\tannotated\tmotif\treads\n")
    for e in sorted(ends_rows):
        o.write("\t".join(map(str, e)) + "\n")
print("gtex units", len(gt_rows), "sra runs", len(run_rows), "hdbr units", len(hdbr))
