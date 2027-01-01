"""TOGA gene-loss calls for F11 and its tandem paralog KLKB1 across the 64 bat assemblies, the inactivating mutations
of F11, the most widely shared mutation in each loss clade, and the minimum number of independent losses.

Reads DL/toga/overview.table.tsv and, for each bat assembly in toga_bats.tsv, loss_summ_data.tsv.gz (GENE and
PROJECTION calls) and geneInactivatingMutations.tsv.gz. Mutation positions use the human MANE Select transcript of
F11 (ENST00000403665, a 625-codon precursor), so a codon number is the residue number of human pre-pro-FXI.

Writes
  results/toga_calls.tsv        one row per bat assembly: species, family, genus, contig N50, F11 and KLKB1 calls
  results/toga_family.tsv       per family: number of assemblies and F11 / KLKB1 calls
  results/f11_lesions.tsv       every inactivating F11 mutation (stop codon, frameshift, splice-site mutation) in a
                                projection that TOGA did not call missing, with TOGA's masked/unmasked flag
  results/clade_lesions.tsv     per loss clade: assemblies called lost (L, UL, or PM) and the unmasked mutation shared
                                by the most of them
  results/named_lesions.tsv     assemblies carrying particular shared stops, by genus
  results/min_events.tsv        minimum number of independent losses (Dollo parsimony on a family-level tree) under
                                eight scenarios for the uncertain calls

TOGA gene classes: I intact, PI partially intact, UL uncertain loss, L lost, M missing, PM partially missing.
"""
import collections
import csv
import gzip
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "wild-mammal-knockouts" / "f11_bats" / "dl" / "toga"
RES = HERE / "results"
RES.mkdir(exist_ok=True)

GENES = {"ENSG00000088926": "F11", "ENSG00000164344": "KLKB1"}
TX = "ENST00000403665.F11"
INACT = {"STOP", "FS_DEL", "FS_INS", "SSM", "SSMD", "SSMA"}
LOSS = {"L", "UL", "PM"}

ov = {}
with open(DL / "overview.table.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        ov[r["Assembly name"]] = r

dirs = []
with open(HERE / "toga_bats.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        dirs.append(r["dir"])
if len(dirs) != 64:
    raise SystemExit(f"expected 64 bat assemblies, found {len(dirs)}")

calls, lesions = [], []
for d in dirs:
    asm = d.split("__")[-1]
    if asm not in ov:
        raise SystemExit(f"no overview row for {asm}")
    o = ov[asm]
    lin = [x.strip() for x in o["Taxonomic Lineage"].split(";")]
    fam = next((x for x in lin if x.endswith("idae")), None)
    if fam is None:
        raise SystemExit(f"no family in lineage of {asm}")
    gcls, pcls = {}, {}
    with gzip.open(DL / "Chiroptera" / d / "loss_summ_data.tsv.gz", "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] == "GENE" and f[1] in GENES:
                gcls[GENES[f[1]]] = f[2]
            elif f[0] == "PROJECTION" and f[1].startswith(TX + "."):
                pcls[f[1]] = f[2]
    n_mut_rows = 0
    with gzip.open(DL / "Chiroptera" / d / "geneInactivatingMutations.tsv.gz", "rt") as fh:
        for line in fh:
            if not line.startswith("# " + TX + "\t"):
                continue
            f = line[2:].rstrip("\n").split("\t")
            if len(f) != 8 or f[4] not in INACT:
                continue
            n_mut_rows += 1
            proj = f"{f[0]}.{f[1]}"
            if pcls.get(proj) == "M":
                continue
            lesions.append(dict(dir=d, species=o["Species"], family=fam, genus=o["Species"].split()[0],
                                chain=f[1], exon=int(f[2]), codon=int(f[3]), mut=f[4], change=f[5], masked=f[6]))
    calls.append(dict(dir=d, assembly=asm, accession=o["NCBI accession / source"], species=o["Species"],
                      family=fam, genus=o["Species"].split()[0], contig_n50=int(o["contig N50 (bp)"]),
                      F11=gcls.get("F11", "absent"), KLKB1=gcls.get("KLKB1", "absent")))


def write(name, rows, cols):
    with open(RES / name, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({c: r[c] for c in cols})


calls.sort(key=lambda r: (r["family"], r["species"], r["assembly"]))
write("toga_calls.tsv", calls, ["dir", "assembly", "accession", "species", "family", "genus", "contig_n50", "F11", "KLKB1"])
lesions.sort(key=lambda r: (r["family"], r["species"], r["dir"], r["exon"], r["codon"], r["mut"], r["change"]))
write("f11_lesions.tsv", lesions, ["dir", "species", "family", "genus", "chain", "exon", "codon", "mut", "change", "masked"])

CLASSES = ["I", "PI", "UL", "L", "M", "PM", "absent"]
fam_rows = []
for fam in sorted({r["family"] for r in calls}):
    sub = [r for r in calls if r["family"] == fam]
    row = dict(family=fam, n=len(sub))
    for g in ["F11", "KLKB1"]:
        c = collections.Counter(r[g] for r in sub)
        for k in CLASSES:
            row[f"{g}_{k}"] = c.get(k, 0)
    fam_rows.append(row)
write("toga_family.tsv", fam_rows, ["family", "n"] + [f"{g}_{k}" for g in ["F11", "KLKB1"] for k in CLASSES])

# most widely shared unmasked lesion per loss clade, among assemblies called lost (L, UL, or PM)
cls_of = {r["dir"]: r["F11"] for r in calls}
CLADES = {"Pteropodidae": ["Pteropodidae"], "Rhinolophidae+Hipposideridae": ["Rhinolophidae", "Hipposideridae"],
          "Vespertilionidae": ["Vespertilionidae"], "Molossidae": ["Molossidae"]}
clade_rows = []
for cn, fams in CLADES.items():
    lost = [r["dir"] for r in calls if r["family"] in fams and r["F11"] in LOSS]
    cnt = collections.defaultdict(set)
    for m in lesions:
        if m["family"] in fams and m["masked"] == "unmasked" and cls_of[m["dir"]] in LOSS:
            cnt[(m["exon"], m["codon"], m["mut"], m["change"])].add(m["dir"])
    top = sorted(cnt.items(), key=lambda kv: (-len(kv[1]), kv[0]))[0]
    fams_top = sorted({r["family"] for r in calls if r["dir"] in top[1]})
    genera = sorted({r["genus"] for r in calls if r["dir"] in top[1]})
    clade_rows.append(dict(clade=cn, n_assemblies=sum(r["family"] in fams for r in calls), n_lost=len(lost),
                           exon=top[0][0], codon=top[0][1], mut=top[0][2], change=top[0][3], n_carriers=len(top[1]),
                           families=",".join(fams_top), genera=",".join(genera)))
write("clade_lesions.tsv", clade_rows, ["clade", "n_assemblies", "n_lost", "exon", "codon", "mut", "change", "n_carriers",
                                        "families", "genera"])

# particular shared stops (unmasked), counted per genus
NAMED = [("Rhinolophus", "STOP", "CAA->TAA", 171), ("Pteropus", "STOP", "TGG->TAG", 425),
         ("Rousettinae", "STOP", "ACC->TGA", 408)]
ROUSETTINAE = {"Rousettus", "Eonycteris"}
named_rows = []
for grp, mut, change, codon in NAMED:
    members = [r for r in calls if (r["genus"] in ROUSETTINAE if grp == "Rousettinae" else r["genus"] == grp)]
    carriers = {m["dir"] for m in lesions if m["mut"] == mut and m["change"] == change and m["codon"] == codon
                and m["masked"] == "unmasked"}
    others = sorted({r["species"] for r in calls if r["dir"] in carriers and r not in members})
    named_rows.append(dict(group=grp, codon=codon, mut=mut, change=change, n_group=len(members),
                           n_group_carriers=sum(r["dir"] in carriers for r in members), other_carriers=";".join(others)))
write("named_lesions.tsv", named_rows, ["group", "codon", "mut", "change", "n_group", "n_group_carriers", "other_carriers"])

# Dollo minimum number of independent losses on a family-level tree. Yinpterochiroptera as usually resolved;
# Emballonuroidea sister to Vespertilionoidea (Morales et al. 2026); Miniopteridae sister to Vespertilionidae,
# Molossidae outside them (Miller-Butterworth et al. 2007). Pteronotus and Mormoops are separate tips of Mormoopidae.
TREE = ("((Pteropodidae,((Rhinopomatidae,Craseonycteridae),(Megadermatidae,(Rhinolophidae,Hipposideridae)))),"
        "((Noctilionidae,((Mormoops,Pteronotus),Phyllostomidae)),(Emballonuridae,(Molossidae,"
        "((Miniopterus_natalensis,Miniopterus_schreibersii),Vespertilionidae)))))")


def parse(s):
    if s[0] != "(":
        return s
    depth, parts, cur = 0, [], ""
    for ch in s[1:-1]:
        if ch == "," and depth == 0:
            parts.append(cur)
            cur = ""
            continue
        depth += ch == "("
        depth -= ch == ")"
        cur += ch
    parts.append(cur)
    return [parse(p) for p in parts]


tree = parse(TREE)


def dollo(node, state):
    """(status, events): a maximal clade whose tips with a known state are all lost counts as one loss."""
    if isinstance(node, str):
        return state.get(node, "none"), 0
    res = [dollo(c, state) for c in node]
    sts = [r[0] for r in res if r[0] != "none"]
    ev = sum(r[1] for r in res)
    if not sts:
        return "none", ev
    if all(s == "lost" for s in sts):
        return "lost", ev
    return "intact", ev + sum(1 for r in res if r[0] == "lost")


def total(state):
    st, ev = dollo(tree, state)
    return ev + (1 if st == "lost" else 0)


# tip states from the TOGA calls: lost if every informative assembly of the tip is L or UL, intact if every one is I or PI
tips = {"Mormoops": ["Mormoops"], "Pteronotus": ["Pteronotus"], "Miniopterus_natalensis": ["Miniopterus natalensis"],
        "Miniopterus_schreibersii": ["Miniopterus schreibersii"]}
tip_calls = collections.defaultdict(list)
for r in calls:
    key = None
    for t, names in tips.items():
        if r["genus"] in names or r["species"] in names:
            key = t
    tip_calls[key or r["family"]].append(r["F11"])
base = {}
for t, cl in tip_calls.items():
    inf = [c for c in cl if c not in {"PM", "M"}]   # partially missing (assembly gaps) carries no information
    if inf and all(c in {"L", "UL"} for c in inf):
        base[t] = "lost"
    elif inf and all(c in {"I", "PI"} for c in inf):
        base[t] = "intact"
SINGLE = ["Craseonycteridae", "Mormoops", "Noctilionidae"]  # losses resting on one assembly each
for t in SINGLE:
    if base.get(t) != "lost" or len(tip_calls[t]) != 1:
        raise SystemExit(f"expected a single lost assembly for {t}: {tip_calls[t]}")
scen = []
for single in [True, False]:
    for emb in [True, False]:
        for mnat in ["intact", "unknown"]:
            s = dict(base)
            s.pop("Miniopterus_schreibersii", None)   # uncertain call, treated as unknown throughout
            if not single:
                for t in SINGLE:
                    s.pop(t)
            if emb:
                s["Emballonuridae"] = "lost"        # Emballonuridae is not in TOGA; loss from the raw genome only
                                                    # (Saccopteryx remnant; 05_numbers.py checks the f11_locus.tsv call)
            if mnat == "unknown":
                s.pop("Miniopterus_natalensis", None)
            scen.append(dict(single_assembly_losses=single, emballonuridae=emb, miniopterus_natalensis=mnat,
                             min_events=total(s)))
write("min_events.tsv", scen, ["single_assembly_losses", "emballonuridae", "miniopterus_natalensis", "min_events"])
with open(RES / "tip_states.tsv", "w") as fh:
    fh.write("tip\tcalls\tstate\n")
    for t in sorted(tip_calls):
        fh.write(f"{t}\t{','.join(sorted(tip_calls[t]))}\t{base.get(t, 'mixed')}\n")
print("F11 calls:", dict(collections.Counter(r["F11"] for r in calls)))
print("KLKB1 calls:", dict(collections.Counter(r["KLKB1"] for r in calls)))
for r in clade_rows:
    print(r)
for r in scen:
    print(r)
