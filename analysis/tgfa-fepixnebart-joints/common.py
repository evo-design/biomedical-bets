"""Shared settings for the tgfa-fepixnebart-joints analysis: paths, identifiers, and small helpers."""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "tgfa-fepixnebart-joints"
IN = DATA / SLUG
AN = REPO / "analysis" / SLUG
RES = AN / "results"
RES.mkdir(parents=True, exist_ok=True)

TGFA = "ENSG00000163235"
# GRCh38 lead variants at the TGFA osteoarthritis locus (chr:pos:ref:alt). The osteoarthritis risk allele is the
# reference allele at all three (rs3771501 A, rs2862851 T, rs7571789 T), so alt-allele effects are protective alleles.
LEADS = {"rs3771501": "2:70490521:A:G", "rs2862851": "2:70485670:T:C", "rs7571789": "2:70487661:T:C",
         "rs1523304": "2:70471634:G:A"}
FINNGEN = {"M13_ARTHTROSIS_COX": "Hip osteoarthritis (coxarthrosis)",
           "M13_ARTHROSIS_KNEE": "Knee osteoarthritis (gonarthrosis)",
           "M13_ARTHROSIS": "Any arthrosis"}
# "artrosis" catches FinnGen's spelling in "Artrosis, including avohilmo" (M13_ARTHROSIS_INCLAVO)
OA_RE = re.compile(r"osteoarthr|arthrosis|artrosis|gonarthrosis|coxarthrosis|joint replacement|arthroplasty|knee replacement|"
                   r"hip replacement", re.I)
# osteoarthritis-class GWAS whose trait also admits other conditions (reported separately as a sensitivity check)
COMPOSITE_RE = re.compile(r"and/or arthritis|dysplasia", re.I)
# Open Targets data version of the cached colocalization table (fetch_ot_coloc.py records it in the meta file)
OT_VERSION = "26.09"
# eQTL Catalogue release 8 bulk expression datasets that meet the dataset rule but could not be read (the FTP host
# refused connections; see README); they are not in eqtlcat_datasets.txt
EQTLCAT_NOT_READ = ["QTD001000", "QTD001003", "QTD001006", "QTD001030", "QTD001036", "QTD001042", "QTD001055",
                    "QTD001061", "QTD001067", "QTD001073", "QTD001079", "QTD001085", "QTD001091", "QTD001097",
                    "QTD001103", "QTD001109", "QTD001115", "QTD001121", "QTD001127", "QTD001133", "QTD001139",
                    "QTD001145", "QTD001151", "QTD001157", "QTD001163", "QTD001169", "QTD001175", "QTD001181",
                    "QTD001187", "QTD001193", "QTD001271"]
# "neocortex" and not "cortex", so that kidney cortex is not counted as brain
BRAIN_RE = re.compile(r"brain|neocortex|cerebell|hippocamp|amygdala|caudate|putamen|accumbens|nigra|hypothal|spinal", re.I)


def log(*a):
    print(*a, flush=True)
