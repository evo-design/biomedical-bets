"""Step 03: where R233W falls in the SLC25A34 carrier.

  - aligns the 53 reviewed human SLC25 carriers (UniProt) and the Ensembl one-to-one mammalian orthologs of SLC25A34
    with MAFFT L-INS-i and counts the residues aligned to SLC25A34 Arg233;
  - measures the solvent exposure and polar contacts of Arg233 in the AlphaFold DB model (AF-Q6PIV7-F1, v6);
  - reads the AlphaMissense score of R233W and ranks positions by their mean AlphaMissense score.
Writes results/structure.json, results/family_r233_column.tsv, results/alphamissense_by_position.tsv, and the
alignments under results/aln/.
"""
import collections
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA  # noqa: E402

HERE = Path(__file__).resolve().parent
DL = DATA / "slc25a34-alanine" / "dl"
RES = HERE / "results"
ALN = RES / "aln"
ALN.mkdir(parents=True, exist_ok=True)
PYBIN = Path(sys.executable).parent
MAFFT = str(PYBIN / "mafft") if (PYBIN / "mafft").exists() else shutil.which("mafft")
if not MAFFT:
    raise RuntimeError("mafft not found")


def fasta(path):
    h, s = None, []
    for line in open(path):
        line = line.rstrip()
        if line.startswith(">"):
            if h:
                yield h, "".join(s)
            h, s = line[1:], []
        else:
            s.append(line)
    if h:
        yield h, "".join(s)


def mafft(records, name):
    src = ALN / f"{name}.fa"
    with open(src, "w") as f:
        for k, s in records:
            f.write(f">{k}\n{s}\n")
    out = subprocess.run([MAFFT, "--localpair", "--maxiterate", "1000", "--thread", "1", "--quiet", str(src)],
                         capture_output=True, text=True, check=True).stdout
    (ALN / f"{name}.aln.fa").write_text(out)
    aln = {}
    for k, s in fasta(ALN / f"{name}.aln.fa"):
        aln[k] = s.upper()
    if len(aln) != len(records):
        raise RuntimeError(f"alignment {name}: {len(aln)} of {len(records)} sequences")
    return aln


def col_of(a, pos):
    c = 0
    for i, ch in enumerate(a):
        if ch != "-":
            c += 1
            if c == pos:
                return i
    raise ValueError(pos)


def res_at(a, col):
    return None if a[col] == "-" else (len(a[:col + 1].replace("-", "")), a[col])


S = {}
# ------------------------------------------------------------------ human SLC25 family
fam = {}
for h, s in fasta(DL / "uniprot" / "slc25_human_reviewed.fasta"):
    m = re.search(r"GN=(\S+)", h)
    g = m.group(1) if m else ""
    if re.match(r"^(SLC25A\d+|UCP\d|MTCH\d)$", g):
        fam[g] = s
fam = dict(sorted(fam.items()))
seq = fam["SLC25A34"]
if seq[232] != "R":
    raise RuntimeError("residue 233 of SLC25A34 is not Arg")
fa = mafft(list(fam.items()), "human_slc25")
q = fa["SLC25A34"]
c233 = col_of(q, 233)
col = {g: fa[g][c233] for g in fam}
cnt = collections.Counter(col.values())
pd.DataFrame(sorted(col.items()), columns=["gene", "residue"]).to_csv(RES / "family_r233_column.tsv", sep="\t", index=False)
ident = np.array([sum(fa[g][col_of(q, p)] == seq[p - 1] for g in fam) / len(fam) for p in range(1, len(seq) + 1)])
S["family"] = {"n": len(fam), "counts": dict(sorted(cnt.items())), "n_arg": cnt["R"], "n_arg_lys": cnt["R"] + cnt["K"],
               "identity_r233": float(ident[232]), "identity_rank": int((ident > ident[232]).sum() + 1),
               "n_positions": len(seq)}
S["aligned"] = {g: res_at(fa[g], c233) for g in ["SLC25A4", "UCP1", "SLC25A35"]}
# repeat-3 signature region of SLC25A34 and the AAC1 (SLC25A4) residues aligned to it
S["motif_slc25a34_226_233"] = seq[225:233]
S["motif_aac1_aligned"] = "".join(fa["SLC25A4"][col_of(q, p)] for p in range(226, 234))

# ------------------------------------------------------------------ mammalian orthologs
oj = json.load(open(DL / "ensembl" / "slc25a34_mammal_orthologs.json"))
orth = [("homo_sapiens", seq)]
for h in oj["data"][0]["homologies"]:
    if h["type"] == "ortholog_one2one" and h["target"]["species"] != "homo_sapiens":
        orth.append((h["target"]["species"], h["target"]["seq"]))
orth = [orth[0]] + sorted(orth[1:])
oa = mafft(orth, "slc25a34_mammals")
oc = col_of(oa["homo_sapiens"], 233)
ores = {sp: oa[sp][oc] for sp, _ in orth if sp != "homo_sapiens"}
oc_cnt = collections.Counter(ores.values())
S["orthologs"] = {"n": len(ores), "counts": dict(sorted(oc_cnt.items())), "n_arg": oc_cnt["R"],
                  "non_arg": {k: v for k, v in sorted(ores.items()) if v != "R"}}

# ------------------------------------------------------------------ AlphaFold model of human SLC25A34
st = PDBParser(QUIET=True).get_structure("af", str(DL / "afdb" / "AF-Q6PIV7-F1-model_v6.pdb"))
ch = list(st[0])[0]
res = {r.id[1]: r for r in ch}
r233 = res[233]
if r233.get_resname() != "ARG":
    raise RuntimeError("model residue 233 is not Arg")
sr = ShrakeRupley()
sr.compute(st[0], level="R")
gu = [r233[a] for a in ("NE", "NH1", "NH2")]
contacts = []
for r in ch:
    if r.id[1] == 233:
        continue
    for at in r:
        if at.element in ("O", "N"):
            dmin = min(float(np.linalg.norm(at.coord - g.coord)) for g in gu)
            if dmin <= 4.0:
                contacts.append({"res": f"{r.get_resname().title()}{r.id[1]}", "atom": at.get_id(), "dist": round(dmin, 2)})
plddt = np.array([r["CA"].get_bfactor() for r in ch])
S["model"] = {"plddt_r233": float(r233["CA"].get_bfactor()), "sasa_r233": float(r233.sasa),
              "rel_sasa_r233": float(r233.sasa / 274.0), "contacts": contacts, "mean_plddt": float(plddt.mean())}
salt = [c for c in contacts if c["res"].startswith(("Glu", "Asp")) and c["atom"] in ("OE1", "OE2", "OD1", "OD2")]
S["model"]["salt_bridge"] = salt

# ------------------------------------------------------------------ AlphaMissense
am = pd.read_csv(DL / "afdb" / "AF-Q6PIV7-F1-aa-substitutions.csv")
am.columns = [c.strip().lower() for c in am.columns]
vcol = [c for c in am.columns if "variant" in c or "protein" in c][0]
scol = [c for c in am.columns if "pathogenicity" in c or "score" in c][0]
am["pos"] = am[vcol].str[1:-1].astype(int)
bypos = am.groupby("pos")[scol].mean().rename("mean_am").reset_index()
bypos["rank"] = bypos.mean_am.rank(ascending=False, method="min").astype(int)
bypos.to_csv(RES / "alphamissense_by_position.tsv", sep="\t", index=False, float_format="%.6g")
r = am[am[vcol] == "R233W"].iloc[0]
S["alphamissense"] = {"r233w": float(r[scol]), "r233_mean": float(bypos.set_index("pos").loc[233, "mean_am"]),
                      "r233_rank": int(bypos.set_index("pos").loc[233, "rank"]), "n_positions": int(len(bypos)),
                      "class_r233w": str(r[[c for c in am.columns if "class" in c][0]]) if any("class" in c for c in am.columns) else None}
json.dump(S, open(RES / "structure.json", "w"), indent=1, sort_keys=True)
print(json.dumps(S, indent=1))
