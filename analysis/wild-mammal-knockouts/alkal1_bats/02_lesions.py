"""Inactivating mutations that TOGA lists for ALKAL1 in the 34 bats of the high-quality placental set.

Reads DL/toga/Chiroptera/<assembly>/geneInactivatingMutations.tsv.gz for the canonical human transcript
ENST00000358543 (four coding exons) and writes

  results/bat_alkal1_lesions.tsv       one row per bat: species, suborder, family, TOGA call, the count of mutations
                                       TOGA marks "unmasked" (the ones it counts as inactivating), and two flags:
                                         stop96       an unmasked premature stop at codon 96 of exon 3 (human Arg96, CGA)
                                         all_deleted  a projection in which all four exons are listed as deleted, that
                                                      is, a whole-gene deletion at the expected position (masked or
                                                      unmasked rows, since TOGA masks some deleted-exon rows)
  results/bat_alkal1_shared.tsv        every unmasked lesion (exon, codon, type, change) seen in two or more bats, with
                                       the bats and families that carry it
"""
import csv
import gzip
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
from paths import DATA  # noqa: E402

DL = DATA / "wild-mammal-knockouts" / "alkal1_bats" / "dl" / "toga"
RES = HERE / "results"
TX = "ENST00000358543.ALKAL1"
N_EXONS = 4

asm = [r for r in csv.DictReader(open(RES / "toga_assemblies.tsv"), delimiter="\t")
       if r["order"] == "Chiroptera" and r["hq"] == "1"]
if len(asm) != 34:
    raise SystemExit(f"expected 34 high-quality bats, found {len(asm)}")

rows = []
carriers = defaultdict(set)    # (exon, codon, type, change) -> bats
for a in asm:
    unmasked, stop96 = set(), False
    deleted = defaultdict(set)   # projection -> exons listed as deleted
    n = 0
    with gzip.open(DL / "Chiroptera" / a["dir"] / "geneInactivatingMutations.tsv.gz", "rt") as fh:
        for line in fh:
            if not line.startswith("# " + TX + "\t"):
                continue
            p = line[2:].rstrip("\n").split("\t")
            if len(p) == 3:
                continue                 # per-projection summary rows ("INTACT_PERC_IGNORE_M 0.0" and the like)
            if len(p) < 8:
                raise SystemExit(f"{a['dir']}: unexpected mutation row {line!r}")
            n += 1
            tx, proj, exon, codon, kind, change, mask = p[:7]
            if kind == "Deleted exon":
                deleted[proj].add(int(exon))
            if mask != "unmasked":
                continue                 # masked rows count only toward whole-gene deletions
            carriers[(exon, codon, kind, change)].add(a["dir"])
            unmasked.add((exon, codon, kind, change))
            if kind == "STOP" and exon == "3" and codon == "96":
                stop96 = True
    if n == 0:
        print(f"warning: no {TX} mutation rows in {a['dir']}", flush=True)
    all_del = any(len(ex) == N_EXONS for ex in deleted.values())
    lin = a["lineage"]
    sub = "Yinpterochiroptera" if "Yinpterochiroptera" in lin else "Yangochiroptera" if "Yangochiroptera" in lin else ""
    if not sub:
        raise SystemExit(f"{a['dir']}: no suborder in lineage {lin!r}")
    rows.append([a["dir"], a["species"], sub, a["family"], a["ALKAL1"], len(unmasked), int(stop96), int(all_del)])

rows.sort(key=lambda r: (r[2], r[3], r[0]))
with open(RES / "bat_alkal1_lesions.tsv", "w") as fo:
    fo.write("dir\tspecies\tsuborder\tfamily\talkal1_call\tn_unmasked\tstop96\tall_deleted\n")
    for r in rows:
        fo.write("\t".join(map(str, r)) + "\n")
fam = {r[0]: r[3] for r in rows}
with open(RES / "bat_alkal1_shared.tsv", "w") as fo:
    fo.write("exon\tcodon\ttype\tchange\tn_bats\tn_families\tfamilies\n")
    for k, ds in sorted(carriers.items(), key=lambda kv: (-len({fam[d] for d in kv[1]}), -len(kv[1]), kv[0])):
        if len(ds) >= 2:
            fs = sorted({fam[d] for d in ds})
            fo.write("\t".join(k) + f"\t{len(ds)}\t{len(fs)}\t{','.join(fs)}\n")
print(f"bats {len(rows)}; stop at codon 96 in {sum(r[6] for r in rows)}; whole-gene deletion in {sum(r[7] for r in rows)}")
