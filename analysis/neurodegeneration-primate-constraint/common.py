"""Shared paths, trait classes, and helpers for analysis/neurodegeneration-primate-constraint."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA, REPO  # noqa: E402

SLUG = "neurodegeneration-primate-constraint"
DL = DATA / SLUG / "dl"            # downloads and links made by fetch_data.sh
OT = DL / "opentargets_26.12"      # Open Targets Platform 26.12 parquet outputs
BW = DL / "bw"                     # UCSC 447-way phyloP bigWigs
WORK = DATA / SLUG / "work"        # large intermediates (gitignored)
RES = HERE / "results"             # small result tables
FIG = HERE / "figures"
SITE = REPO / "site" / "assets" / "figures" / SLUG

SEED_BACKGROUND = 2026             # random genome positions for the thresholds
N_BACKGROUND = 1_000_000
SEED_BOOT = 11                     # bootstrap over credible-set loci
N_BOOT = 1000
BIN = 1_000_000                    # 1-Mb bins: regional background and bootstrap clusters

# Trait classes, matched on the lower-cased Open Targets `traitFromSource`; the first match wins, in this order.
# The eleven named classes come first; the 22 further classes are matched only among studies not matched above.
MAIN = [
    ("AD", r"alzheimer"), ("PD", r"parkinson"), ("ALS", r"amyotrophic"), ("MS", r"multiple sclerosis"),
    ("EPI", r"epilep|seizure"),
    ("STROKE", r"stroke|intracerebral|subarachnoid|intracranial aneurysm|cerebral aneurysm"),
    ("MIGRAINE", r"migraine"), ("PSY", r"schizophrenia|bipolar|major depress|autism|adhd|attention deficit"),
    ("CARDIOMET", r"coronary|type 2 diabetes|ldl|hdl|triglycer|myocardial infarction"),
    ("IMMUNE", r"inflammatory bowel|crohn|ulcerative colitis|rheumatoid|asthma|psoriasis|lupus|celiac|coeliac"),
    ("ANTHRO", r"^height|^standing height|body mass index|^bmi"),
]
EXTRA = [
    ("X_BLOODCOUNT", r"platelet|red blood cell|white blood cell|lymphocyte|neutrophil|monocyte|eosinophil|basophil|hemoglobin|haemoglobin|hematocrit|haematocrit|corpuscular|reticulocyte|red cell distribution"),
    ("X_BP", r"blood pressure|hypertension"),
    ("X_KIDNEY", r"glomerular filtration|egfr|creatinine|urate|uric acid|kidney|cystatin"),
    ("X_LIVER", r"alanine aminotransferase|aspartate aminotransferase|gamma.glutamyl|alkaline phosphatase|bilirubin|fatty liver"),
    ("X_BONE", r"bone mineral|heel bone|osteopor|fracture"),
    ("X_EYE", r"glaucoma|intraocular|myopia|refractive|macular|cataract|retina"),
    ("X_CANCER", r"cancer|carcinoma|melanoma|lymphoma|leukemia|leukaemia|glioma|neoplasm"),
    ("X_COGN", r"educational attainment|cognitive|intelligence|schooling|reaction time|fluid intelligence"),
    ("X_SLEEP", r"chronotype|insomnia|sleep"),
    ("X_SMOKEALC", r"smok|cigarette|alcohol|drinks per|drinking"),
    ("X_PIGMENT_HAIR", r"hair colo|skin colo|tanning|sunburn|balding|baldness|freckl"),
    ("X_THYROID", r"thyroid|thyrotropin|\btsh\b|hypothyroid"),
    ("X_GLYC", r"hba1c|glycated|fasting glucose|fasting insulin|glucose"),
    ("X_LUNG", r"fev1|\bfvc\b|forced vital|forced expiratory|copd|chronic obstructive|lung function|peak expiratory"),
    ("X_ALLERGY", r"allerg|eczema|atopic dermatitis|hay fever|rhinitis"),
    ("X_HEART", r"atrial fibrillation|heart failure|qt interval|pr interval|qrs|heart rate|cardiomyopathy"),
    ("X_BRAINMRI", r"brain volume|cortical thickness|cortical surface|white matter|hippocamp|grey matter|gray matter|intracranial volume|brain morphology|subcortical"),
    ("X_PERSONALITY", r"neuroticism|well-being|loneliness|mood swings|risk taking|irritability|anxiety"),
    ("X_LIPOPROT_OTHER", r"cholesterol|apolipoprotein|lipoprotein\(a\)|lipoprotein a"),
    ("X_BODYCOMP", r"waist|hip circumference|body fat|fat mass|lean mass|weight"),
    ("X_REPRO", r"menarche|menopause|endometriosis|polycystic|testosterone|sex hormone"),
    ("X_T1D_AUTOIMM", r"type 1 diabetes|vitiligo|multiple sclerosis|ankylosing|graves|sjogren|alopecia areata"),
]
COMPARATORS = ["ANTHRO", "CARDIOMET", "IMMUNE", "PSY"]
FOCUS = ["AD", "PD"]

LABEL = {
    "AD": "Alzheimer's disease", "PD": "Parkinson's disease", "ALS": "ALS", "MS": "Multiple sclerosis",
    "EPI": "Epilepsy", "STROKE": "Stroke and aneurysm", "MIGRAINE": "Migraine", "PSY": "Psychiatric",
    "CARDIOMET": "Cardiometabolic", "IMMUNE": "Immune", "ANTHRO": "Height and BMI",
    "X_BLOODCOUNT": "Blood counts", "X_BP": "Blood pressure", "X_KIDNEY": "Kidney", "X_LIVER": "Liver enzymes",
    "X_BONE": "Bone", "X_EYE": "Eye", "X_CANCER": "Cancer", "X_COGN": "Cognition and education", "X_SLEEP": "Sleep",
    "X_SMOKEALC": "Smoking and alcohol", "X_PIGMENT_HAIR": "Pigment and hair", "X_THYROID": "Thyroid",
    "X_GLYC": "Glycemic", "X_LUNG": "Lung function", "X_ALLERGY": "Allergy", "X_HEART": "Heart rhythm and failure",
    "X_BRAINMRI": "Brain MRI", "X_PERSONALITY": "Personality and mood", "X_LIPOPROT_OTHER": "Other lipids",
    "X_BODYCOMP": "Body composition", "X_REPRO": "Reproduction", "X_T1D_AUTOIMM": "Other autoimmune",
}


def write_tsv(df, path):
    """Write a table sorted as given, floats at 6 significant digits, no index."""
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False, lineterminator="\n", float_format="%.6g")
    try:
        shown = path.relative_to(REPO)
    except ValueError:
        shown = path
    print(f"wrote {shown} ({len(df)} rows)", flush=True)
