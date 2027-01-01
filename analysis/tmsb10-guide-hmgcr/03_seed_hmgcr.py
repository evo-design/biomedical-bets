"""Seed matches of CRISPRi spacers at the HMGCR promoter (hg38).

1. Every TMSB10 spacer in the hCRISPRi-v2 library (10), the primary CD4 T-cell library (2) and the VIPerturb-seq
   library (3; the same spacers as the hiPSC screen): best site within 1 kb of the HMGCR MANE TSS (NGG or NAG PAM).
2. Every guide pair of the K562 genome-wide library: sites with a PAM-proximal seed of 10 nt or more in the HMGCR
   promoter region (1 kb either side of the annotated transcription starts at chr5:75,336,329-75,337,348). The two
   bounds are typed in from GENCODE v44 (data/public/raw/gencode_v44_annotation.gtf.gz): the earliest HMGCR transcript
   start (ENST00000511206.5, 75,336,329) and the ninth (ENST00000681271.1, 75,337,348), which close the cluster of
   starts around the MANE Select start (ENST00000287936, 75,337,220). The next start, ENST00000681410.1 at 75,338,133,
   and the internal starts further downstream are left out.
3. Calibration: hCRISPRi-v2 spacers for genes other than HMGCR with a seed of 12 nt or more and an NGG PAM within 2 kb
   of the HMGCR TSS.
4. The +107 site and the spacers that seed it, for Fig. 1A.
5. The CD4 T-cell guides examined in 12_cd4.py and the VIPerturb-seq AAR2 guides examined in 10_bradu.py: best site
   in the HMGCR promoter region (NGG or NAG).

Outputs (results/): seed_hmgcr_tmsb10.tsv, seed_hmgcr_k562gw_pairs.tsv, seed_hmgcr_calibration.tsv,
seed_hmgcr_site.tsv, seed_hmgcr_cd4.tsv
"""
import sys
from pathlib import Path

import pandas as pd
from pyfaidx import Fasta

A = Path(__file__).resolve().parent
sys.path.insert(0, str(A.parents[1] / "shared"))
sys.path.insert(0, str(A))
from paths import DATA, PUBLIC  # noqa: E402
import seedlib as sl  # noqa: E402

DL = DATA / "tmsb10-guide-hmgcr" / "dl"
RES = A / "results"
RES.mkdir(exist_ok=True)
fa = Fasta(str(PUBLIC / "hg38" / "hg38.fa"), as_raw=True, sequence_always_upper=True)
mane = sl.mane_select(DL / "mane" / "MANE.GRCh38.v1.5.summary.txt.gz")
h = mane[mane.symbol == "HMGCR"].iloc[0]
TSS, CHROM, STRAND = int(h.tss), h.chrom, h.strand
assert STRAND == "+"
print("HMGCR MANE TSS", CHROM, TSS, flush=True)

# 1. TMSB10 spacers from three libraries ----------------------------------------------------------------------------
lib = pd.read_csv(DL / "lib" / "CRISPRi_v2_human_librarytable.txt", sep="\t")
sp = [("hCRISPRi-v2", r.sgId, r.sequence.upper()) for r in lib[lib.gene == "TMSB10"].itertuples()]
cd4 = pd.read_csv(DL / "lib" / "cd4_sgrna_library_metadata.suppl_table.csv", usecols=["sgRNA", "seq"])
sp += [("CD4 T cells", r.sgRNA, r.seq.upper()) for r in cd4[cd4.sgRNA.str.match(r"^TMSB10-\d$")].itertuples()]
bra = pd.read_csv(DL / "lib" / "sgrna_bradu.csv")
sp += [("VIPerturb-seq K562 / hiPSC", r.sgRNA, r.seq.upper()) for r in bra[bra.seq.notna() & bra.sgRNA.str.match(r"^TMSB10g\d$")].itertuples()]
win1 = sl.sites(fa, CHROM, TSS - 1000, TSS + 1000, STRAND, TSS)
rows = []
for libname, sid, seq in sp:
    b = sl.best_site(win1, seq)
    rows.append(dict(library=libname, guide=sid, spacer=seq[-20:], **b))
t = pd.DataFrame(rows)
rep = pd.read_csv(DL / "lib" / "sgrna_replogle.csv")
pair = rep[rep.gene == "TMSB10"].iloc[0]
t["in_atlas_pair"] = t.spacer.isin([pair["targeting sequence A"].upper(), pair["targeting sequence B"].upper()])
t.to_csv(RES / "seed_hmgcr_tmsb10.tsv", sep="\t", index=False)
print(t.to_string(), flush=True)

# 2. K562 genome-wide library pairs ---------------------------------------------------------------------------------
W0, W1 = 75336329 - 1000, 75337348 + 1000  # promoter region parameter (see docstring)
win2 = sl.sites(fa, CHROM, W0, W1, STRAND, TSS)
spacers = []
for r in rep.itertuples():
    spacers.append((f"{r[1]}|A", str(r[6]).upper()))
    spacers.append((f"{r[1]}|B", str(r[8]).upper()))
hits = pd.DataFrame(sl.seed_hits(win2, spacers, 10))
hits["pair"] = hits.spacer_id.str.rsplit("|", n=1).str[0]
hits["guide"] = hits.spacer_id.str.rsplit("|", n=1).str[1]
hits["gene"] = hits.pair.map(dict(zip(rep["unique sgRNA pair ID"], rep.gene)))
hits["same_site"] = hits.rel.between(106, 110)
hits = hits.sort_values(["pair", "guide", "seed_len", "mm_20"], ascending=[True, True, False, True])
hits.to_csv(RES / "seed_hmgcr_k562gw_pairs.tsv", sep="\t", index=False)
print("K562 GW pairs with a >=10-nt seed in the promoter region:", hits.pair.nunique(),
      "; same-site pairs:", hits[hits.same_site].pair.nunique(), flush=True)

# 3. calibration over the hCRISPRi-v2 library -----------------------------------------------------------------------
win3 = sl.sites(fa, CHROM, TSS - 2000, TSS + 2000, STRAND, TSS, pams=("GG",))
cal_sp = [(r.sgId, str(r.sequence).upper()) for r in lib.itertuples() if isinstance(r.sequence, str) and len(r.sequence) >= 20]
cal = pd.DataFrame(sl.seed_hits(win3, cal_sp, 12))
cal["gene"] = cal.spacer_id.map(dict(zip(lib.sgId, lib.gene)))
cal = cal[cal.gene != "HMGCR"].sort_values(["seed_len", "mm_20", "spacer_id"], ascending=[False, True, True])
cal["n_library_spacers"] = len(cal_sp)
cal.to_csv(RES / "seed_hmgcr_calibration.tsv", sep="\t", index=False)
print("hCRISPRi-v2 spacers (non-HMGCR) with >=12-nt seed + NGG within 2 kb:", cal.spacer_id.nunique(), "of", len(cal_sp))
print(cal.to_string(), flush=True)

# 4. the +107 site --------------------------------------------------------------------------------------------------
ga = t[(t.guide == pair["sgID_A"])].iloc[0]
site = dict(chrom=CHROM, tss=TSS, protospacer=ga.protospacer, PAM=ga.PAM, pam_pos=int(ga.pam_pos), rel=int(ga.rel),
            proto_start=int(ga.pam_pos) - 20, proto_end=int(ga.pam_pos) - 1, site_strand=ga.site_strand)
assert ga.site_strand == "+"
assert fa[CHROM][site["proto_start"] - 1:site["proto_end"]] == ga.protospacer
out = [dict(label="HMGCR site", sequence=ga.protospacer + ga.PAM, seed_len=20, mm_20=0, rel=site["rel"], **{k: site[k] for k in ("chrom", "proto_start", "proto_end", "tss")})]
ss = hits[hits.same_site & hits.site_strand.eq("+") & hits.PAM.str.endswith("GG")]
for gene, guide in [("TMSB10", "A"), ("TLK1", "A"), ("AAR2", "B")]:
    r = ss[(ss.gene == gene) & (ss.guide == guide)].iloc[0]
    out.append(dict(label=f"{gene} guide {guide}", sequence=r.spacer, seed_len=int(r.seed_len), mm_20=int(r.mm_20),
                    rel=int(r.rel), chrom=CHROM, proto_start=int(r.pam_pos) - 20, proto_end=int(r.pam_pos) - 1, tss=TSS))
pd.DataFrame(out).to_csv(RES / "seed_hmgcr_site.tsv", sep="\t", index=False)
print(pd.DataFrame(out).to_string())

# 5. CD4 T-cell focus guides ----------------------------------------------------------------------------------------
cd4all = pd.read_csv(DL / "lib" / "cd4_sgrna_library_metadata.suppl_table.csv", usecols=["sgRNA", "seq"])
focus = [f"{g}-{i}" for g in ("TMSB10", "HMGCR", "TLK1", "AAR2", "CLIP1", "TRABD2A") for i in (1, 2)]
rows = []
for g in focus:
    m = cd4all[cd4all.sgRNA == g]
    assert len(m) == 1, g
    rows.append(dict(library="CD4 T cells", guide=g, spacer=m.seq.iloc[0].upper()[-20:], **sl.best_site(win2, m.seq.iloc[0])))
for g in ("AAR2g0", "AAR2g1", "AAR2g2"):
    m = bra[bra.sgRNA == g]
    assert len(m) == 1, g
    rows.append(dict(library="VIPerturb-seq K562", guide=g, spacer=m.seq.iloc[0].upper()[-20:], **sl.best_site(win2, m.seq.iloc[0])))
c = pd.DataFrame(rows)
c.to_csv(RES / "seed_hmgcr_cd4.tsv", sep="\t", index=False)
print(c.to_string(), flush=True)
