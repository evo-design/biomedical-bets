"""Shared paths and helpers for analysis/fam117b-cystatin-c."""
import json
import math
import sys
from pathlib import Path

AN = Path(__file__).resolve().parent
sys.path.insert(0, str(AN.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402,F401

DL = DATA / "fam117b-cystatin-c" / "dl"
WORK = DATA / "fam117b-cystatin-c" / "work"
RES = AN / "results"
FIG = AN / "figures"
SITE = REPO / "site" / "assets" / "figures" / "fam117b-cystatin-c"

# lead variant and its proxy; G (rs10208580) and T (rs72926952) are the FAM117B-lowering alleles
LEAD = {"rsid": "rs10208580", "grch37": 203490441, "grch38": 202625718, "ref": "T", "alt": "G"}
PROXY = {"rsid": "rs72926952", "grch37": 203485086, "grch38": 202620363, "ref": "G", "alt": "T"}
BV_LEAD_GRCH37 = 203477868   # BloodVariome lead variant of the locus (GRCh38 chr2:202,613,145), lifted by the fixed offset
# Pan-UK Biobank alleles at the BloodVariome lead; the atlas effect allele is taken to be A, whose European frequency
# matches the atlas effect-allele frequency (29.6%) and whose Sysmex signs agree with rs10208580-G
BV_LEAD_ALLELES = {"ref": "C", "alt": "A"}

PANUKB = {"30720": ("biomarkers", "Cystatin C"), "30700": ("biomarkers", "Creatinine"),
          "30670": ("biomarkers", "Urea"), "30130": ("continuous", "Monocyte count"),
          "30000": ("continuous", "White cell count"), "30140": ("continuous", "Neutrophil count"),
          "30120": ("continuous", "Lymphocyte count")}
KIDNEY_FILTERED = ["B2M", "PTGDS", "AMBP"]
LYSOSOMAL = ["CTSB", "CTSC", "CTSD", "CTSH", "CTSL", "CTSS", "CTSZ", "LGMN", "GRN", "PSAP", "NPC2", "TPP1", "GLA",
             "GLB1", "GUSB", "GBA", "ASAH1", "ACP5", "FUCA1", "NAGA", "IDUA", "IDS", "ARSA", "ARSB", "SMPD1",
             "PLA2G15", "PPT1", "DPP7", "SCPEP1", "RNASET2", "CHIT1"]
EQTL_GENES = ["FAM117B", "ICA1L", "BMPR2", "WDR12", "CARF", "NBEAL1", "CYP20A1", "NOP58"]


def write_json(obj, path):
    def clean(x):
        if isinstance(x, dict):
            return {k: clean(v) for k, v in sorted(x.items())}
        if isinstance(x, (list, tuple)):
            return [clean(v) for v in x]
        if isinstance(x, float):
            if math.isnan(x):
                return None
            return float(f"{x:.10g}")
        if hasattr(x, "item"):
            return clean(x.item())
        return x
    Path(path).write_text(json.dumps(clean(obj), indent=1) + "\n")
