#!/usr/bin/env python3
"""Why does Compara 116 leave the pair unlinked? A stratified random sample of 40 gap genes (20 absent in all four
releases, 20 intermittent; seed 7) is classified from the Ensembl REST release 116 gene-tree, lookup, and homology
endpoints, in this order: the mouse partner has no protein-coding model; the mouse partner is in no gene tree; the
human gene and the partner are in different trees ("split trees"); they share a tree but are called paralogs or are
joined only at a node called a duplication; they share a tree with no homology call.

Writes results/mechanism.tsv.
"""
import random
import pandas as pd
import rest
from common import RES, SEED

gap = pd.read_csv(RES / "gap_genes.tsv", sep="\t", dtype=str).set_index("ensg").sort_index()
pers = sorted(gap.index[gap.persistent == "True"]); inter = sorted(gap.index[gap.persistent == "False"])
rng = random.Random(SEED)
sample = [(e, "persistent") for e in rng.sample(pers, 20)] + [(e, "intermittent") for e in rng.sample(inter, 20)]
PRUNE = {"prune_species": ["homo_sapiens", "mus_musculus"], "sequence": "none", "aligned": 0}

def members(node, out):
    if "id" in node and isinstance(node["id"], dict):
        out.append(node["id"]["accession"])
    for c in node.get("children", []):
        members(c, out)
    return out
def lca_event(node, a, b):
    best = None
    def rec(n):
        nonlocal best
        ms = set(members(n, []))
        if a in ms and b in ms:
            best = ((n.get("events") or {}).get("type"), (n.get("taxonomy") or {}).get("scientific_name"))
            for c in n.get("children", []):
                rec(c)
    rec(node)
    return best

rows = []
for e, stratum in sample:
    r = gap.loc[e]; me = r.mouse_ensg if isinstance(r.mouse_ensg, str) else None
    out = dict(ensg=e, symbol=r.symbol, stratum=stratum, mgi_symbol=r.mgi_symbol, mouse_ensg=me)
    jh = rest.get(f"/genetree/member/id/homo_sapiens/{e}", PRUNE)["json"] or {}
    out["h_tree"] = jh.get("id")
    hm = members(jh["tree"], []) if "tree" in jh else []
    out["lca_event"] = out["lca_taxon"] = None
    if me and me in hm:
        ev = lca_event(jh["tree"], e, me)
        out["lca_event"], out["lca_taxon"] = ev if ev else (None, None)
    out["m_tree"] = out["m_biotype"] = out["m_lookup_err"] = None
    if me:
        jm = rest.get(f"/genetree/member/id/mus_musculus/{me}", PRUNE)["json"] or {}
        out["m_tree"] = jm.get("id")
        mm = members(jm["tree"], []) if "tree" in jm else []
        out["m_tree_has_human"] = any(x.startswith("ENSG") for x in mm)
        jl = rest.get(f"/lookup/id/{me}")["json"] or {}
        out["m_biotype"] = jl.get("biotype"); out["m_lookup_err"] = jl.get("error")
    H = rest.get(f"/homology/id/homo_sapiens/{e}", {"target_species": "mus_musculus", "type": "all", "sequence": "none", "format": "condensed"})
    jj = H["json"] or {}
    hom = (jj.get("data") or [{}])[0].get("homologies", []) if jj.get("data") else []
    out["partner_hom_type"] = ";".join(sorted({h.get("type") for h in hom if h.get("id") == me})) if me else ""
    if not me or out["m_biotype"] != "protein_coding" or out["m_lookup_err"]:
        cls = "no_protein_coding_model"
    elif not out["m_tree"]:
        cls = "mouse_not_in_any_tree"
    elif out["h_tree"] != out["m_tree"]:
        cls = "split_trees"
    elif "paralog" in out["partner_hom_type"] or out["lca_event"] == "duplication":
        cls = "same_tree_duplication_or_paralogue"
    else:
        cls = "same_tree_no_homology"
    out["class"] = cls
    rows.append(out)
df = pd.DataFrame(rows)
df.to_csv(RES / "mechanism.tsv", sep="\t", index=False)
print(df.groupby(["class", "stratum"]).size().unstack(fill_value=0))
print(df[df["class"] != "split_trees"][["symbol", "mgi_symbol", "class", "lca_event", "lca_taxon"]].to_string())
