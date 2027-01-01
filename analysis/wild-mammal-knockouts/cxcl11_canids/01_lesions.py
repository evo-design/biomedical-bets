"""Read CXCL11 codon 41, the exon-3 deletion, and the start codon in every genome region, and run the positive control.

The cat CXCL11 coding sequence (four exons, 101 codons; cat codon 41 = human K41, AAA) is split into exons on its own
genomic region and projected onto each region in analysis/wild-mammal-knockouts/cxcl11_canids/regions.tsv (8 dog assemblies, 13 other canid
assemblies of 11 species, 20 other caniform species, and cat). Rat Cxcl11 is read with the cat exons as well. Positive control: the mouse 129S1 Cxcl11 coding sequence
projected onto C57BL/6J (GRCm39), which carries a known 1-nt deletion in exon 1, and onto 129S1 itself.

Outputs: results/lesions_by_assembly.tsv, results/lesions_by_family.tsv, results/mouse_control.tsv
"""
import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "shared"))
sys.path.insert(0, str(HERE))
from paths import DATA  # noqa: E402
from exonproj import readfa, ref_exons, project, tr  # noqa: E402

D = DATA / "wild-mammal-knockouts" / "cxcl11_canids"
OUT = HERE / "results"
OUT.mkdir(exist_ok=True)


def one(f):
    return list(readfa(f).values())[0]


cat_cds = one(D / "ref" / "cat_CXCL11_cds.fna")
assert tr(cat_cds)[40] == "K" and cat_cds[120:123] == "AAA"
EX = ref_exons(cat_cds, one(D / "ref" / "cat_CXCL11_region.fna"))
print("cat CXCL11 exon lengths", [len(e) for e in EX])

rows = []
for r in csv.DictReader(open(HERE / "regions.tsv"), delimiter="\t"):
    seq = one(D / "regions" / f"{r['label']}.fna")
    p = project(EX, seq)
    e3 = p["gaps"][2]
    cod = p["codon41"]
    aa = tr(cod) if len(cod) == 3 and set(cod) <= set("ACGT") else "?"
    row = dict(label=r["label"], common_name=r["common_name"], species=r["species"], family=r["family"], group=r["group"],
               codon41=cod, aa41=aa, stop41=int(aa == "*"),
               exon3_len_diff=p["exon_len_diff"][2], exon3_del4=int("-4@q56" in e3),
               start_codon=p["start"], first_stop_codon=p["first_stop"] if p["first_stop"] else "none",
               ref_codons=p["ref_codons"], per_exon=p["per_exon"], min_identity=f"{p['min_ident']:.2f}")
    rows.append(row)
    print(r["label"], cod, aa, p["per_exon"], p["start"], p["first_stop"])

cols = list(rows[0].keys())
with open(OUT / "lesions_by_assembly.tsv", "w") as f:
    f.write("\t".join(cols) + "\n")
    for row in rows:
        f.write("\t".join(str(row[c]) for c in cols) + "\n")

# species-level summary: a species carries a lesion if every readable assembly of it does (canFam6 is excluded below)
fam = {}
for row in rows:
    sp = " ".join(row["species"].split()[:2])
    if row["label"] == "dog_canFam6":
        continue   # garbled exon 2 in this assembly; canFam3 is the same animal (see README)
    fam.setdefault(row["family"], {}).setdefault(sp, []).append(row)
with open(OUT / "lesions_by_family.tsv", "w") as f:
    f.write("family\tn_species\tn_assemblies\tn_species_stop41\tn_species_exon3_del4\tn_species_both\tgenera\n")
    for fa in sorted(fam, key=lambda x: (x != "Canidae", x != "Felidae", x)):
        sps = fam[fa]
        stop = sum(all(r["stop41"] for r in v) for v in sps.values())
        dele = sum(all(r["exon3_del4"] for r in v) for v in sps.values())
        both = sum(all(r["stop41"] and r["exon3_del4"] for r in v) for v in sps.values())
        nas = sum(len(v) for v in sps.values())
        genera = len({s.split()[0] for s in sps})
        f.write(f"{fa}\t{len(sps)}\t{nas}\t{stop}\t{dele}\t{both}\t{genera}\n")

# positive control
m129 = one(D / "ref" / "mouse_ENSMUST00200015507_cds.fna")
MEX = ref_exons(m129, one(D / "ref" / "region_mus_musculus_129s1svimj_Cxcl11.fna"))
with open(OUT / "mouse_control.tsv", "w") as f:
    f.write("target\tper_exon\texon_len_diff\tstart_codon\tfirst_stop_codon\tref_codons\n")
    for lab, fn in (("C57BL/6J (GRCm39)", "region_mus_musculus_Cxcl11.fna"), ("129S1/SvImJ", "region_mus_musculus_129s1svimj_Cxcl11.fna")):
        p = project(MEX, one(D / "ref" / fn))
        f.write(f"{lab}\t{p['per_exon']}\t{','.join(map(str, p['exon_len_diff']))}\t{p['start']}\t{p['first_stop'] or 'none'}\t{p['ref_codons']}\n")
        print("control", lab, p["per_exon"], p["first_stop"])
    # rat, with the cat exons (rat is a rodent species used in toxicology alongside the dog)
    p = project(EX, one(D / "ref" / "region_rattus_norvegicus_Cxcl11.fna"))
    f.write(f"rat (cat exons; codon 41 {p['codon41']})\t{p['per_exon']}\t{','.join(map(str, p['exon_len_diff']))}\t{p['start']}\t{p['first_stop'] or 'none'}\t{p['ref_codons']}\n")
    print("rat", p["codon41"], p["per_exon"], p["first_stop"])
