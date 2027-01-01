"""Step 4: is the hamster gene next to Etv3 an FCRL3 or an FCRL5? A maximum-likelihood tree of FCRL proteins and a
reciprocal comparison with human FCRL1-6.

Proteins: human FCRL1-6, mouse Fcrl1 and Fcrl5 (UniProt), and RefSeq proteins of guinea pig (which keeps FCRL3),
thirteen-lined ground squirrel, golden hamster, and Chinese hamster (the FCRL proteins named in each annotation).
Alignment with MAFFT (--auto); tree with IQ-TREE (LG+G4, 1,000 ultrafast bootstraps, seed 1, one thread), rooted on
human FCRL6. Binaries come from MAFFT, IQTREE, and BLASTP (default: on PATH).
Outputs (results/): fcrl_tree.nwk, fcrl_tree_clades.tsv, hamster_blastp.tsv.
"""
import os
import shutil
import subprocess

import pandas as pd
from Bio import Phylo

from common import DL, RES, WORK, write_tsv

MAFFT = os.environ.get("MAFFT", "mafft")
IQTREE = os.environ.get("IQTREE", "iqtree")
BLASTP = os.environ.get("BLASTP", "blastp")
API = DL / "api"
W = WORK / "tree"
if W.exists():
    shutil.rmtree(W)
W.mkdir(parents=True)

TREE = ["Hsa_FCRL1", "Hsa_FCRL2", "Hsa_FCRL3", "Hsa_FCRL4", "Hsa_FCRL5", "Hsa_FCRL6", "Mmu_Fcrl1", "Mmu_Fcrl5",
        "Cpo_FCRL3", "Cpo_Fcrl5", "Cpo_Fcrl1", "Cpo_Fcrl2", "Itr_FCRL3", "Itr_FCRL5",
        "Mau_LOC101842634", "Mau_Fcrl1", "Mau_Fcrl2", "Cgr_LOC100760293", "Cgr_Fcrl1", "Cgr_Fcrl2"]


def seq(label):
    lines = (API / f"seq_{label}.fasta").read_text().strip().splitlines()
    assert lines[0].startswith(">") and len(lines) > 1, f"bad FASTA for {label}"
    return "".join(lines[1:])


fa = W / "fcrl.faa"
fa.write_text("".join(f">{k}\n{seq(k)}\n" for k in TREE))
with open(W / "fcrl.aln", "w") as out:
    subprocess.run([MAFFT, "--auto", "--thread", "1", str(fa)], stdout=out, stderr=subprocess.DEVNULL, check=True)
subprocess.run([IQTREE, "-s", str(W / "fcrl.aln"), "-m", "LG+G4", "-B", "1000", "-T", "1", "-seed", "1",
                "--prefix", str(W / "fcrl"), "-redo", "-quiet"], check=True)
tree = Phylo.read(W / "fcrl.treefile", "newick")
tree.root_with_outgroup("Hsa_FCRL6")
RES.mkdir(exist_ok=True)
Phylo.write(tree, RES / "fcrl_tree.nwk", "newick")


def clade(*names):
    c = tree.common_ancestor(*names)
    tips = sorted(t.name for t in c.get_terminals())
    return {"members_queried": " ".join(names), "support": c.confidence, "n_tips": len(tips), "tips": " ".join(tips)}


rows = [dict(clade("Mau_LOC101842634", "Mmu_Fcrl5"), label="hamster gene with mouse Fcrl5"),
        dict(clade("Mau_LOC101842634", "Cgr_LOC100760293"), label="golden and Chinese hamster genes"),
        dict(clade("Mau_LOC101842634", "Mmu_Fcrl5", "Hsa_FCRL5", "Cpo_Fcrl5", "Itr_FCRL5"), label="FCRL5 clade"),
        dict(clade("Hsa_FCRL3", "Cpo_FCRL3", "Itr_FCRL3"), label="FCRL3 clade")]
write_tsv(pd.DataFrame(rows), "fcrl_tree_clades.tsv")

# reciprocal comparison: golden hamster LOC101842634 against each human FCRL protein (best HSP bit score)
hq = W / "human.faa"
hq.write_text("".join(f">{k}\n{seq(k)}\n" for k in TREE if k.startswith("Hsa_")))
out = subprocess.run([BLASTP, "-query", str(API / "seq_Mau_LOC101842634.fasta"), "-subject", str(hq),
                      "-outfmt", "6 sseqid bitscore pident length", "-evalue", "1e-10"],
                     capture_output=True, text=True, check=True).stdout
b = pd.DataFrame([ln.split("\t") for ln in out.strip().splitlines()], columns=["human", "bits", "pident", "length"])
b["bits"] = b.bits.astype(float)
b = b.sort_values("bits", ascending=False).drop_duplicates("human")
write_tsv(b, "hamster_blastp.tsv")
print(pd.DataFrame(rows)[["label", "support", "n_tips", "tips"]].to_string(index=False))
print(b.to_string(index=False))
