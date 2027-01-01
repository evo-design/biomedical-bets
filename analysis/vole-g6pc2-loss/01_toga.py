"""TOGA calls for G6PC2 across 681 mammal assemblies: species-level calls, clades in which every species is lost, an
assembly-noise check, and the inactivating mutations of the focal clades.

Reads, under DATA/vole-g6pc2-loss/:
  toga/<order>/<assembly>/loss_summ_data.tsv.gz   GENE / TRANSCRIPT / PROJECTION status rows
  toga/<order>/<assembly>/geneInactivatingMutations.tsv.gz   (focal genera only, see fetch_data.sh)
  toga/overview.table.tsv                         taxonomic lineage of each assembly
  gnomad.v4.1.constraint_metrics.tsv, CRISPRInferredCommonEssentials.csv   background genes

Method
  * Species merge: TOGA's names are cut to the binomial (genus_species), so subspecies and several assemblies of one
    species count once; an assembly's GENE call is merged per species with precedence I > PI > UL > L > M > PM > PG >
    N (the best call wins). Called species are those whose merged call is I, PI, UL, or L; lost means L.
  * Background genes: DepMap 24Q4 common essential genes with gnomAD v4.1 LOEUF < 0.35 (MANE Select, Ensembl rows),
    kept if called in at least 100 species. A species' background loss rate is the share of these genes it has as L.
  * Lost clades: taxonomy nodes (lineage to genus level, then species) whose called species are all L, keeping the
    highest such node. A lost clade passes the noise check if it has at least 3 called species in at least 2 genera,
    or at least 2 called species none of which has a background loss rate above 1%.
  * Lesions: for focal assemblies, the inactivating mutations of the G6PC2 reference transcript ENST00000375363 in the
    projection(s) whose status equals the transcript's status.

Writes results/toga_calls.tsv, toga_species.tsv, toga_events.tsv, toga_lesions.tsv, toga_shared.tsv, and
toga_background.tsv (number of background genes and of species above the 1% rate).
"""
import csv
import gzip
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA  # noqa: E402

OWN = DATA / "vole-g6pc2-loss"
T = OWN / "toga"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

G6PC2 = "ENSG00000152254"
TX = "ENST00000375363.G6PC2"
PREC = ["I", "PI", "UL", "L", "M", "PM", "PG", "N"]
CALLED = {"I", "PI", "UL", "L"}
MUT_GENERA = {"Arvicola", "Ellobius", "Microtus", "Myodes", "Ondatra", "Echinops", "Tenrec", "Leontopithecus",
              "Saguinus", "Callithrix", "Callimico", "Rattus", "Mus"}
NO_MUT_TABLE = {"Callithrix_jacchus__white-tufted-ear_marmoset__HLcalJacT"}
# groups whose shared unmasked lesions are listed (all assemblies of these species)
SHARED_GROUPS = {
    "Microtus": ["Microtus_agrestis", "Microtus_arvalis", "Microtus_fortis", "Microtus_ochrogaster",
                 "Microtus_oeconomus"],
    "Ellobius": ["Ellobius_lutescens", "Ellobius_talpinus"],
    "Arvicolinae": ["Arvicola_amphibius", "Ellobius_lutescens", "Ellobius_talpinus", "Microtus_agrestis",
                    "Microtus_arvalis", "Microtus_fortis", "Microtus_ochrogaster", "Microtus_oeconomus",
                    "Myodes_glareolus", "Ondatra_zibethicus"],
    "Leontopithecus": ["Leontopithecus_chrysomelas", "Leontopithecus_rosalia"],
    "Saguinus": ["Saguinus_imperator", "Saguinus_midas", "Saguinus_oedipus"],
    "Tenrec": ["Tenrec_ecaudatus"],
    "Tenrecinae": ["Echinops_telfairi", "Tenrec_ecaudatus"],
    "Leontopithecus_Echinops": ["Leontopithecus_chrysomelas", "Leontopithecus_rosalia", "Echinops_telfairi"],
}

# ---- background genes ----
ess = set()
with open(OWN / "CRISPRInferredCommonEssentials.csv") as fh:
    next(fh)
    for line in fh:
        ess.add(re.sub(r" \(\d+\)$", "", line.strip().strip('"')))
null_ensg = set()
with open(OWN / "gnomad.v4.1.constraint_metrics.tsv") as fh:
    rd = csv.DictReader(fh, delimiter="\t")
    for r in rd:
        if r["mane_select"] != "true" or not r["transcript"].startswith("ENST"):
            continue
        try:
            loeuf = float(r["lof.oe_ci.upper"])
        except ValueError:
            continue
        if r["gene"] in ess and loeuf < 0.35:
            null_ensg.add(r["gene_id"])
print(f"common essentials {len(ess)}; background candidates (LOEUF < 0.35) {len(null_ensg)}", flush=True)
if G6PC2 in null_ensg:
    raise SystemExit("G6PC2 in background set")
WANT = null_ensg | {G6PC2}

# ---- TOGA tables ----
overview = {r["Assembly name"]: r for r in csv.DictReader(open(T / "overview.table.tsv"), delimiter="\t")}
assemblies = list(csv.DictReader(open(HERE / "toga_assemblies.tsv"), delimiter="\t"))
if len(assemblies) != 681:
    raise SystemExit(f"expected 681 assemblies, found {len(assemblies)}")

# TOGA files two species under two genus names each (the eastern gray squirrel and the white-bellied pangolin); their
# assemblies are merged under one name.
SYNONYMS = {"Neosciurus_carolinensis": "Sciurus_carolinensis", "Manis_tricuspis": "Phataginus_tricuspis"}
calls_asm = []          # (dir, order, species, assembly, ensg, cls)
g6_rows, lesions = [], []
for a in assemblies:
    d = T / a["order"] / a["dir"]
    taxon, _common, asm = a["dir"].split("__")
    sp = "_".join(taxon.split("_")[:2])   # subspecies merged into their species (binomial)
    sp = SYNONYMS.get(sp, sp)             # one species filed under two genus names
    proj, tx_cls, ngene = {}, None, 0
    with gzip.open(d / "loss_summ_data.tsv.gz", "rt") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[0] == "GENE":
                ngene += 1
                if p[1] in WANT:
                    calls_asm.append((a["dir"], a["order"], sp, asm, p[1], p[2]))
            elif p[0] == "TRANSCRIPT" and p[1] == TX:
                tx_cls = p[2]
            elif p[0] == "PROJECTION" and p[1].startswith(TX + "."):
                proj[p[1]] = p[2]
    if ngene < 15000:
        raise SystemExit(f"{d}: only {ngene} GENE rows")
    g6 = next((c[5] for c in calls_asm if c[0] == a["dir"] and c[4] == G6PC2), "NA")
    g6_rows.append({"order": a["order"], "dir": a["dir"], "species": sp, "taxon": taxon, "assembly": asm, "G6PC2": g6,
                    "transcript_call": tx_cls or "NA", "n_projections": len(proj)})
    genus = sp.split("_")[0]
    if genus in MUT_GENERA and a["dir"] not in NO_MUT_TABLE:
        chosen = {k for k, v in proj.items() if v == tx_cls}
        intact = {}
        with gzip.open(d / "geneInactivatingMutations.tsv.gz", "rt") as fh:
            for line in fh:
                if not line.startswith(f"# {TX}\t"):
                    continue
                p = line[2:].rstrip("\n").split("\t")
                pid = f"{p[0]}.{p[1]}"
                if pid not in chosen:
                    continue
                if len(p) == 3 and p[2].startswith("INTACT_CODONS_PROP"):
                    intact[pid] = float(p[2].split()[1])
                    continue
                if len(p) < 8 or not p[2].isdigit():
                    continue
                lesions.append({"order": a["order"], "dir": a["dir"], "species": sp, "status": tx_cls,
                                "projection": pid, "exon": int(p[2]), "codon": int(p[3]), "type": p[4],
                                "change": p[5], "mask": p[6]})
        for m in lesions:
            if m["dir"] == a["dir"]:
                m["intact_codons_prop"] = intact.get(m["projection"], "")
print(f"parsed {len(assemblies)} assemblies", flush=True)

# ---- species merge ----
rank = {c: i for i, c in enumerate(PREC)}
best = {}
for _d, _o, sp, _asm, e, c in calls_asm:
    if c not in rank:
        raise SystemExit(f"unknown class {c}")
    k = (sp, e)
    if k not in best or rank[c] < rank[best[k]]:
        best[k] = c

# background rate
called_by_gene = defaultdict(set)
for (sp, e), c in best.items():
    if e != G6PC2 and c in CALLED:
        called_by_gene[e].add(sp)
bg = {e for e, s in called_by_gene.items() if len(s) >= 100}
num, den = Counter(), Counter()
for (sp, e), c in best.items():
    if e in bg and c in CALLED:
        den[sp] += 1
        num[sp] += c == "L"
rate = {sp: num[sp] / den[sp] for sp in den}
n_high = sum(v > 0.01 for v in rate.values())
print(f"background genes called in >= 100 species: {len(bg)}; species with rate > 1%: {n_high} of {len(rate)}")

# lineage
# Species with no overview row and no congener in the overview: lineage from NCBI Taxonomy, trimmed to the overview's
# Mammalia root (Allochrocebus lhoesti, taxid 100224).
LINEAGE_EXTRA = {
    "Allochrocebus_lhoesti": "Mammalia; Theria; Eutheria; Boreoeutheria; Euarchontoglires; Primates; Haplorrhini; "
                             "Simiiformes; Catarrhini; Cercopithecoidea; Cercopithecidae; Cercopithecinae; Allochrocebus",
}
asm_lin = {asm: r["Taxonomic Lineage"] for asm, r in overview.items()}
sp_lin_ov = {"_".join(r["Species"].split()[:2]): r["Taxonomic Lineage"] for r in overview.values()}
lin = {}
for _d, _o, sp, asm, _e, _c in calls_asm:
    if sp not in lin and asm in asm_lin:
        lin[sp] = asm_lin[asm]
for sp in {c[2] for c in calls_asm}:
    if sp in lin:
        continue
    if sp in sp_lin_ov:
        lin[sp] = sp_lin_ov[sp]
        continue
    cands = [v for k, v in sp_lin_ov.items() if k.split("_")[0] == sp.split("_")[0]]
    if cands:
        lin[sp] = cands[0]
        print("lineage filled from genus for", sp)
    elif sp in LINEAGE_EXTRA:
        lin[sp] = LINEAGE_EXTRA[sp]
        print("lineage filled from NCBI Taxonomy for", sp)
    else:   # a species without a lineage would silently drop out of every count
        raise SystemExit(f"no lineage for {sp}; add it to LINEAGE_EXTRA")


def path(sp):
    parts = [p.strip() for p in lin[sp].split(";")]
    while parts and " " in parts[-1]:
        parts = parts[:-1]
    return tuple(parts) + (sp,)


def rank_name(p, suffix):
    hits = [x for x in p if x.endswith(suffix)]
    return hits[-1] if hits else ""


species_calls = {sp: c for (sp, e), c in best.items() if e == G6PC2 and sp in lin}
called = {sp: c for sp, c in species_calls.items() if c in CALLED}
n_L = sum(c == "L" for c in called.values())
print(f"G6PC2: species with a call {len(species_calls)}; called {len(called)}; L {n_L}; "
      f"UL {sum(c == 'UL' for c in called.values())}")

nodes = defaultdict(list)
for sp, c in called.items():
    p = path(sp)
    for i in range(1, len(p) + 1):
        nodes[p[:i]].append((sp, c))
allL = {n for n, v in nodes.items() if all(c == "L" for _, c in v)}
events = []
for n in allL:
    if n[:-1] in allL:
        continue
    spp = sorted(s for s, _ in nodes[n])
    genera = {s.split("_")[0] for s in spp}
    bad = [s for s in spp if rate.get(s, 0) > 0.01]
    passes = (len(spp) >= 3 and len(genera) >= 2) or (len(spp) >= 2 and not bad)
    events.append({"clade": n[-1], "depth": len(n), "n_called": len(spp), "n_genera": len(genera),
                   "passes_noise_check": passes, "family": rank_name(path(spp[0]), "idae"),
                   "species": ",".join(spp),
                   "high_background_species": ",".join(f"{s}:{rate[s]:.3f}" for s in bad)})
events.sort(key=lambda r: (not r["passes_noise_check"], -r["n_called"], r["clade"]))

# ---- write ----
for r in g6_rows:
    p = path(r["species"]) if r["species"] in lin else ()
    r["family"] = rank_name(p, "idae")
    r["subfamily"] = rank_name(p, "inae")
g6_rows.sort(key=lambda r: (r["order"], r["dir"]))
with open(RES / "toga_calls.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(g6_rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(g6_rows)

sp_order = {r["species"]: r["order"] for r in g6_rows}
sp_rows = []
for sp in sorted(species_calls):
    p = path(sp)
    sp_rows.append({"species": sp, "G6PC2": species_calls[sp], "family": rank_name(p, "idae"),
                    "subfamily": rank_name(p, "inae"), "toga_order": sp_order.get(sp, ""),
                    "background_L_rate": f"{rate[sp]:.4f}" if sp in rate else "",
                    "lineage": ";".join(p[:-1])})
with open(RES / "toga_species.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(sp_rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(sp_rows)

with open(RES / "toga_events.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=list(events[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(events)

lesions.sort(key=lambda r: (r["dir"], r["projection"], r["exon"], r["codon"], r["type"]))
cols = ["order", "dir", "species", "status", "projection", "exon", "codon", "type", "change", "mask",
        "intact_codons_prop"]
with open(RES / "toga_lesions.tsv", "w", newline="") as fo:
    w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(lesions)

with open(RES / "toga_shared.tsv", "w") as fo:
    fo.write("group\tn_assemblies\texon\tcodon\ttype\tchange\n")
    for g, spp in SHARED_GROUPS.items():
        dirs = sorted({r["dir"] for r in g6_rows if r["species"] in spp and r["dir"] not in NO_MUT_TABLE})
        sets = []
        for d in dirs:
            sets.append({(m["exon"], m["codon"], m["type"], m["change"]) for m in lesions
                         if m["dir"] == d and m["mask"] == "unmasked" and m["type"] != "ATG"})
        shared = set.intersection(*sets) if sets else set()
        if not shared:
            fo.write(f"{g}\t{len(dirs)}\tNA\tNA\tnone\tNA\n")
        for e, c, t, ch in sorted(shared, key=lambda x: (x[0], x[1])):
            fo.write(f"{g}\t{len(dirs)}\t{e}\t{c}\t{t}\t{ch}\n")

with open(RES / "toga_background.tsv", "w") as fo:
    fo.write("quantity\tvalue\n")
    fo.write(f"common_essential_genes\t{len(ess)}\n")
    fo.write(f"background_candidates\t{len(null_ensg)}\n")
    fo.write(f"background_genes_called_100\t{len(bg)}\n")
    fo.write(f"species_with_rate\t{len(rate)}\n")
    fo.write(f"species_rate_above_1pct\t{n_high}\n")

print("G6PC2 assembly classes:", dict(Counter(r["G6PC2"] for r in g6_rows)))
print("lost clades passing the noise check:",
      [(e["clade"], e["n_called"]) for e in events if e["passes_noise_check"]])
