"""Bat family tree used for the figure and for counting losses (Teeling et al. 2005, Science).

Within Yinpterochiroptera, fruit bats (Pteropodidae) are sister to Rhinolophoidea, in which Rhinopomatidae and
Craseonycteridae are sisters, and Megadermatidae is sister to Rhinolophidae plus Hipposideridae. Yangochiroptera is
drawn as its three superfamilies, and species within a family as a polytomy; neither choice changes the loss count,
because no yangochiropteran or within-family split separates an intact from a non-intact species.

A node is (name, children); a tip is a genome label from genomes.tsv.
"""

TREE = ("Chiroptera", [
    ("Yinpterochiroptera", [
        ("Pteropodidae", ["Rousettus_aegyptiacus", "Rousettus_leschenaultii", "Eidolon_dupreanum", "Pteropus_alecto",
                          "Pteropus_rufus", "Cynopterus_sphinx"]),
        ("Rhinolophoidea", [
            ("", [("Rhinopomatidae", ["Rhinopoma_microphyllum"]),
                  ("Craseonycteridae", ["Craseonycteris_thonglongyai"])]),
            ("", [("Megadermatidae", ["Megaderma_lyra"]),
                  ("", [("Rhinolophidae", ["Rhinolophus_ferrumequinum"]),
                        ("Hipposideridae", ["Hipposideros_armiger", "Hipposideros_larvatus",
                                            "Aselliscus_stoliczkanus"])])]),
        ]),
    ]),
    ("Yangochiroptera", [
        ("Emballonuridae", ["Saccopteryx_bilineata", "Rhynchonycteris_naso"]),
        ("Noctilionoidea", [("Noctilionidae", ["Noctilio_leporinus"]),
                            ("Mormoopidae", ["Pteronotus_mesoamericanus"]),
                            ("Phyllostomidae", ["Phyllostomus_discolor", "Desmodus_rotundus"])]),
        ("Vespertilionoidea", [("Miniopteridae", ["Miniopterus_natalensis"]),
                               ("Molossidae", ["Molossus_molossus"]),
                               ("Vespertilionidae", ["Myotis_myotis", "Pipistrellus_kuhlii", "Eptesicus_fuscus"])]),
    ]),
])


def tips(node):
    if isinstance(node, str):
        return [node]
    return [t for c in node[1] for t in tips(c)]


def loss_branches(node, intact):
    """Fewest losses with no regain (Dollo), given intact[tip] in {0, 1} and an intact ancestor at the root.

    Returns the list of nodes (or tips) on whose stem branch a loss is placed: every maximal subtree without an intact
    tip gets exactly one loss.
    """
    out = []
    for c in node[1]:
        if not any(intact[t] for t in tips(c)):
            out.append(c)
        elif not isinstance(c, str):
            out.extend(loss_branches(c, intact))
    return out
