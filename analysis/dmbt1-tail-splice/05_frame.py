"""Reading frame across the DMBT1 terminal-exon donor and the membrane-tail exon in 25 mammals.

For each species, fetch (Ensembl REST, cached under DATA/dmbt1-tail-splice/ensembl_xs/) the genomic window around
the 3' end of the Ensembl DMBT1 orthologue, locate by semi-global alignment the homologue of the human terminal
coding exon (GRCh38 chr10:122643122-122643394 plus donor) and of the mouse tail exon (GRCm39 chr7:130722798-130722964),
and compute the exon length and phase at the donor, the translation across the join in the species' own frame, the
open length after the join and the maximum 19-residue Kyte-Doolittle hydropathy of what follows. Also records the
length of the C run at the 3' end of the exon that sets the frame. Writes results/frame_species.tsv and
results/frame_human_mouse.tsv.
"""
import json
import time
import urllib.request

import pandas as pd
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq

from common import D, RES

DL = D / "ensembl_xs"
DL.mkdir(parents=True, exist_ok=True)
REST = "https://rest.ensembl.org"


def get(url, cache):
    p = DL / cache
    if p.exists():
        return p.read_text()
    for attempt in range(5):
        try:
            req = urllib.request.Request(url, headers={"Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=300) as r:
                txt = r.read().decode()
            p.write_text(txt)
            time.sleep(0.4)
            return txt
        except OSError as e:
            print("WARNING", url, e, "retry", attempt, flush=True)
            time.sleep(5 * (attempt + 1))
    raise RuntimeError("failed " + url)


def region(species, chrom, s, e, strand, tag):
    t = get(f"{REST}/sequence/region/{species}/{chrom}:{s}..{e}:{strand}?content-type=application/json",
            f"seq_{tag}.json")
    return json.loads(t)["seq"].upper()


H_EXON = region("human", "10", 122643122, 122643394, 1, "h_exon")     # 273 nt, terminal coding exon to the donor
H_DON = region("human", "10", 122643395, 122643420, 1, "h_don")
H_UP = region("human", "10", 122643092, 122643121, 1, "h_up")
H_TAIL = region("human", "10", 122645052, 122645260, 1, "h_tail")
H_TAILUP = region("human", "10", 122645022, 122645051, 1, "h_tailup")
M_EXON = region("mouse", "7", 130721136, 130721407, 1, "m_exon")      # 272 nt
M_DON = region("mouse", "7", 130721408, 130721433, 1, "m_don")
M_UP = region("mouse", "7", 130721106, 130721135, 1, "m_up")
M_TAILUP = region("mouse", "7", 130722768, 130722797, 1, "m_tailup")
M_TAIL = region("mouse", "7", 130722798, 130722964, 1, "m_tail")      # tail exon coding part through the stop
assert len(H_EXON) == 273 and len(M_EXON) == 272, (len(H_EXON), len(M_EXON))
RES.mkdir(exist_ok=True)
pd.DataFrame([dict(tag=t, sequence=v) for t, v in
              [("h_exon", H_EXON), ("h_don", H_DON), ("h_up", H_UP), ("h_tail", H_TAIL), ("h_tailup", H_TAILUP),
               ("m_exon", M_EXON), ("m_don", M_DON), ("m_up", M_UP), ("m_tailup", M_TAILUP), ("m_tail", M_TAIL)]]
             ).to_csv(RES / "frame_sequences.tsv", sep="\t", index=False)   # read by 09_fig2.py

KD = dict(A=1.8, R=-4.5, N=-3.5, D=-3.5, C=2.5, Q=-3.5, E=-3.5, G=-0.4, H=-3.2, I=4.5, L=3.8, K=-3.9, M=1.9,
          F=2.8, P=-1.6, S=-0.8, T=-0.7, W=-0.9, Y=-1.3, V=4.2)


def maxkd(p, w=19):
    if len(p) < w:
        return float("nan")
    return max(sum(KD.get(a, 0) for a in p[i:i + w]) / w for i in range(len(p) - w + 1))


def semiglobal(query, target):
    al = PairwiseAligner()
    al.mode = "global"
    al.match_score, al.mismatch_score = 2, -3
    al.open_gap_score, al.extend_gap_score = -5, -2
    al.end_gap_score = 0.0
    a = al.align(target, query)[0]
    qmap = {}
    for (ts, te), (qs, qe) in zip(*a.aligned):
        for k in range(qe - qs):
            qmap[qs + k] = ts + k
    ident = sum(1 for q, t in qmap.items() if query[q] == target[t]) / len(query)
    return qmap, ident


def translate(s):
    return str(Seq(s[:len(s) - len(s) % 3]).translate())


def c_run(exon):
    """Length of the longest C run in the last 40 nt of the exon (the run that is longer in human than in mouse)."""
    best = cur = 0
    for ch in exon[-40:]:
        cur = cur + 1 if ch == "C" else 0
        best = max(best, cur)
    return best


SPECIES = {
    "homo_sapiens": "ENSG00000187908", "pan_troglodytes": "ENSPTRG00000022758", "pongo_abelii": "ENSPPYG00000002717",
    "nomascus_leucogenys": "ENSNLEG00000017018", "macaca_mulatta": "ENSMMUG00000021138",
    "macaca_fascicularis": "ENSMFAG00000003903", "papio_anubis": "ENSPANG00000020483",
    "chlorocebus_sabaeus": "ENSCSAG00000004600", "callithrix_jacchus": "ENSCJAG00000001157",
    "carlito_syrichta": "ENSTSYG00000002122", "microcebus_murinus": "ENSMICG00000037150",
    "otolemur_garnettii": "ENSOGAG00000033009", "tupaia_belangeri": "ENSTBEG00000008207",
    "mus_musculus": "ENSMUSG00000047517", "rattus_norvegicus": "ENSRNOG00000074425",
    "marmota_marmota_marmota": "ENSMMMG00000001790", "heterocephalus_glaber_female": "ENSHGLG00000014651",
    "oryctolagus_cuniculus": "ENSOCUG00000013488", "sus_scrofa": "ENSSSCG00000055799", "bos_taurus": "ENSBTAG00000052092",
    "ovis_aries": "ENSOARG00020079531", "equus_caballus": "ENSECAG00000028966;ENSECAG00000028484;ENSECAG00000060192",
    "canis_lupus_familiaris": "ENSCAFG00845022418;ENSCAFG00845023612",
    "felis_catus": "ENSFCTG00005009823;ENSFCTG00005009836", "loxodonta_africana": "ENSLAFG00000027577",
}
rows = []
for sp, gids in SPECIES.items():
    best = None
    for gid in gids.split(";"):
        info = json.loads(get(f"{REST}/lookup/id/{gid}?content-type=application/json", f"lookup_{gid}.json"))
        chrom, s, e, strand = info["seq_region_name"], info["start"], info["end"], info["strand"]
        for wtag, up, dn in (("win", 40000, 25000), ("wide", 200000, 120000)):
            ws, we = (max(1, e - up), e + dn) if strand == 1 else (max(1, s - dn), s + up)
            seq = region(sp, chrom, ws, we, strand, f"{sp}_{gid}_{wtag}")
            hmap, hid = semiglobal(H_UP + H_EXON + H_DON, seq)
            mmap, mid = semiglobal(M_UP + M_EXON + M_DON, seq)
            cand = (hid, "human", hmap, 30 + len(H_EXON)) if hid >= mid else (mid, "mouse", mmap, 30 + len(M_EXON))
            if best is None or cand[0] > best[0][0]:
                best = (cand, gid, seq)
            if cand[0] >= 0.6:
                break
    (ident, qname, qmap, qlen), gid, seq = best
    acc, donor = qmap.get(30), qmap.get(qlen)
    row = dict(species=sp, gene=gid, exon_identity=round(ident, 3))
    if acc is None or donor is None:
        row["note"] = "exon ends not aligned"
        rows.append(row)
        continue
    L = donor - acc
    exon = seq[acc:donor]
    row.update(exon_len=L, phase_at_donor=(L - 1) % 3, donor_dinuc=seq[donor:donor + 2], c_run=c_run(exon),
               last10aa_in_exon=translate(exon[1:])[-10:])
    down = seq[donor:donor + 15000]
    tmap, tid = semiglobal(M_TAILUP + M_TAIL, down)
    hmap2, hid2 = semiglobal(H_TAILUP + H_TAIL[:167], down)
    tacc = tmap.get(30) if tid >= hid2 else hmap2.get(30)
    row.update(tail_identity_vs_mouse=round(tid, 3), tail_identity_vs_human=round(hid2, 3))
    if max(tid, hid2) < 0.5 or tacc is None:
        row["note"] = "tail exon not aligned"
        rows.append(row)
        continue
    row["tail_acceptor_dinuc"] = down[tacc - 2:tacc]
    tail = down[tacc:tacc + 400]
    prot = translate((exon + tail)[1:])
    after = prot[(L - 1) // 3:]
    row["aa_after_join"] = after.find("*") if "*" in after else len(after)
    row["peptide_after_join"] = after.split("*")[0][:70]
    row["maxKD19_after_join"] = round(maxkd(after.split("*")[0]), 2)
    tmf = translate(tail[2:])       # the tail read in the frame mouse uses (mouse phase at the donor is 1)
    row["tail_open_aa_mouse_frame"] = tmf.find("*") if "*" in tmf else len(tmf)
    row["maxKD19_tail_mouse_frame"] = round(maxkd(tmf.split("*")[0]), 2)
    rows.append(row)
    print({k: row.get(k) for k in ("species", "exon_len", "phase_at_donor", "c_run", "donor_dinuc", "aa_after_join",
                                    "maxKD19_after_join", "tail_open_aa_mouse_frame")}, flush=True)
pd.DataFrame(rows).to_csv(RES / "frame_species.tsv", sep="\t", index=False)

# Human and mouse in detail: the codons across the join and the unspliced stop
hm = []
for name, exon, don, tail in (("human", H_EXON, H_DON, H_TAIL), ("mouse", M_EXON, M_DON, M_TAIL)):
    L = len(exon)
    joined = translate((exon + tail)[1:])
    unspliced = translate((exon + don)[1:])
    hm.append(dict(species=name, exon_len=L, phase_at_donor=(L - 1) % 3, exon_3p_nt=exon[-24:],
                   tail_5p_nt=tail[:24], exon_aa_last10=translate(exon[1:])[-10:],
                   join_peptide=joined[(L - 1) // 3:].split("*")[0],
                   join_aa=len(joined[(L - 1) // 3:].split("*")[0]),
                   readthrough_end=unspliced[(L - 1) // 3 - 9:].split("*")[0],
                   readthrough_aa_past_exon=len(unspliced[(L - 1) // 3:].split("*")[0]),
                   readthrough_stops_within_donor_region="*" in unspliced[(L - 1) // 3:]))
pd.DataFrame(hm).to_csv(RES / "frame_human_mouse.tsv", sep="\t", index=False)
print(pd.DataFrame(hm).T.to_string())
