"""Collect every number the page shows into numbers.json.

Inputs : results/panel_hits.tsv, results/pfam.tsv, results/nell.tsv, results/genomes.tsv, results/lesions.tsv,
         results/hsps.tsv, results/external.json (query length and Ensembl records, written by 02_summarize.py)
Output : numbers.json
"""
import json

import pandas as pd

from common import HERE, RES

TOL = 2  # residues: lesions of the same kind within TOL count as one site
PLACENTAL = ["Euarchontoglires", "Laurasiatheria", "Afrotheria", "Xenarthra"]


def sites(les):
    """Single-linkage clusters of lesion positions of one kind across genomes."""
    out = []
    for kind, d in les.groupby("kind"):
        cur = []
        for r in d.sort_values("pos").itertuples():
            if cur and r.pos - cur[-1].pos > TOL:
                out.append((kind, cur))
                cur = []
            cur.append(r)
        if cur:
            out.append((kind, cur))
    return [dict(kind=k, pos=sorted({x.pos for x in c}), genomes=sorted({x.genome for x in c}),
                 groups=sorted({x.group for x in c})) for k, c in out]


def main():
    n = {}
    ext = json.load(open(RES / "external.json"))
    p = pd.read_csv(RES / "panel_hits.tsv", sep="\t")
    pl, npl = p[p["clade"] == "placental"], p[p["clade"] != "placental"]
    n["proteomes"] = len(p)
    n["proteomes_placental"] = len(pl)
    n["proteomes_placental_with_hit"] = int((pl["n_hits"] > 0).sum())
    n["proteomes_nonplacental"] = len(npl)
    n["proteomes_other_vertebrates"] = int((~npl["clade"].isin(["marsupial", "monotreme"])).sum())
    n["proteomes_nonplacental_reciprocal"] = int(npl["reciprocal"].fillna(False).astype(bool).sum())
    # the same counts without the query's own proteome (the opossum protein trivially finds itself)
    oth = npl[npl["proteome"] != "Monodelphis_domestica"]
    n["proteomes_nonplacental_other"] = len(oth)
    n["proteomes_nonplacental_other_reciprocal"] = int(oth["reciprocal"].fillna(False).astype(bool).sum())
    n["proteomes_nonplacental_no_hit"] = sorted(npl.loc[npl["n_hits"] == 0, "proteome"].tolist())
    n["clades_with_reciprocal"] = sorted(npl.loc[npl["reciprocal"].fillna(False).astype(bool), "clade"].unique().tolist())
    lam = p[p["clade"] == "lamprey"].iloc[0]
    n["lamprey_evalue"] = float(f"{lam['evalue']:.2g}")
    n["lamprey_pident"] = round(float(lam["pident"]), 1)
    n["lamprey_qcov"] = round(float(lam["qcov"]), 2)
    rec = npl[npl["reciprocal"].fillna(False).astype(bool) & (npl["proteome"] != "Monodelphis_domestica")]
    n["nonplacental_pident_min"] = round(float(rec["pident"].min()), 1)
    n["nonplacental_pident_max"] = round(float(rec["pident"].max()), 1)

    pf = pd.read_csv(RES / "pfam.tsv", sep="\t")
    o = pf[pf["query"] == "opossum"].sort_values("env_from")
    n["protein_len"] = ext["opossum_len"]
    n["pfam_tnfr_n"] = int((o["domain"] == "TNFR_c6").sum())
    n["pfam_domains"] = [dict(domain=r.domain, start=int(r.env_from), end=int(r.env_to), i_evalue=float(f"{r.i_evalue:.2g}"))
                         for r in o.itertuples()]
    x = pf[pf["query"] == "xenopus"]
    n["pfam_xenopus_tnfr_n"] = int((x["domain"] == "TNFR_c6").sum())

    ne = pd.read_csv(RES / "nell.tsv", sep="\t").set_index("subject")
    n["nell1_best_evalue"] = float(f"{ne.loc['human_NELL1', 'best_evalue']:.2g}")
    n["nell2_best_evalue"] = float(f"{ne.loc['human_NELL2', 'best_evalue']:.2g}")

    g = pd.read_csv(RES / "genomes.tsv", sep="\t")
    plg = g[g["group"].isin(PLACENTAL)]
    n["genomes"] = len(g)
    n["genomes_placental"] = len(plg)
    n["placental_remnant"] = int((plg["status"] == "remnant").sum())
    n["placental_none"] = int((plg["status"] == "none").sum())
    n["placental_intact"] = int((plg["status"] == "intact").sum())
    n["placental_remnant_species"] = plg.loc[plg["status"] == "remnant", "genome"].tolist()
    n["placental_none_species"] = plg.loc[plg["status"] == "none", "genome"].tolist()
    n["superorders_with_remnant"] = int(plg.loc[plg["status"] == "remnant", "group"].nunique())
    for grp in ["Marsupialia", "Monotremata"]:
        d = g[g["group"] == grp]
        n[f"{grp.lower()}_genomes"] = len(d)
        n[f"{grp.lower()}_intact"] = int((d["status"] == "intact").sum())
    n["anchors_same_contig"] = int(g["anchors_same_contig"].sum())
    n["echidna_mp_qcov"] = round(float(g.set_index("genome").loc["Tachyglossus_aculeatus", "mp_qcov"]), 2)
    gi = g.set_index("genome")
    for lab, key in [("Homo_sapiens", "human"), ("Loxodonta_africana", "elephant"), ("Trichechus_manatus", "manatee"),
                     ("Canis_lupus", "dog"), ("Dasypus_novemcinctus", "armadillo"), ("Choloepus_didactylus", "sloth"),
                     ("Tamandua_tetradactyla", "tamandua"), ("Orycteropus_afer", "aardvark"),
                     ("Chrysochloris_asiatica", "golden_mole")]:
        r = gi.loc[lab]
        n[f"{key}_tblastn_qcov"] = round(float(r["tblastn_qcov"]), 2)
        n[f"{key}_tblastn_stops"] = int(r["tblastn_stops"])
        n[f"{key}_tblastn_hsps"] = int(r["tblastn_hsps"])
        if pd.notna(r["mp_fs"]):
            n[f"{key}_mp_fs"] = int(r["mp_fs"])
            n[f"{key}_mp_stop"] = int(r["mp_stop"])
            n[f"{key}_mp_qcov"] = round(float(r["mp_qcov"]), 2)
    n["human_mp_locus"] = gi.loc["Homo_sapiens", "mp_locus"]
    n["human_mp_start"], n["human_mp_end"] = (int(x) for x in n["human_mp_locus"].split(":")[1].split("-"))
    n["human_mp_identity"] = round(float(gi.loc["Homo_sapiens", "mp_identity"]), 2)
    h = pd.read_csv(RES / "hsps.tsv", sep="\t")
    hh = h[h["genome"] == "Homo_sapiens"].sort_values("bitscore", ascending=False)
    first = h[h["genome"] == "Homo_sapiens"].sort_values("qstart").iloc[0]
    n["human_first_hsp"] = dict(qstart=int(first["qstart"]), qend=int(first["qend"]), pident=round(float(first["pident"]), 1))
    n["human_best_hsp_evalue"] = float(f"{hh.iloc[0]['evalue']:.2g}")

    les = pd.read_csv(RES / "lesions.tsv", sep="\t")
    les = les[les["group"].isin(PLACENTAL)]
    n["lesion_genomes"] = int(les["genome"].nunique())
    st = sites(les)
    n["max_genomes_sharing_site"] = max(len(s["genomes"]) for s in st)
    n["sites_in_all_lesion_genomes"] = sum(1 for s in st if len(s["genomes"]) == n["lesion_genomes"])
    afro3 = [s for s in st if s["groups"] == ["Afrotheria"] and len(s["genomes"]) >= 3]
    n["afrotheria_shared3"] = [dict(kind=s["kind"], pos=s["pos"], genomes=s["genomes"]) for s in afro3]

    for k in ["ensembl_biotype", "ensembl_start", "ensembl_end", "compara_nell3_type", "compara_nell3_human"]:
        n[k] = ext[k]
    with open(HERE / "numbers.json", "w") as f:
        json.dump(n, f, indent=1, sort_keys=True)
    for k, v in sorted(n.items()):
        print(k, v)


if __name__ == "__main__":
    main()
