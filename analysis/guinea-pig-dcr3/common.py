"""Shared settings for analysis/guinea-pig-dcr3."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "shared"))
from paths import DATA as _DATA  # noqa: E402

DATA = _DATA / "guinea-pig-dcr3"
WORK = DATA / "work"
RES = HERE / "results"
FIG = HERE / "figures"

# Genome assemblies: short name, species, common name, clade, assembly file stem (NCBI accession_name).
ASSEMBLIES = [
    ("cavpor4", "Cavia porcellus", "guinea pig (mCavPor4.1)", "Hystricomorpha", "GCF_034190915.1_mCavPor4.1"),
    ("cavpor3", "Cavia porcellus", "guinea pig (Cavpor3.0)", "Hystricomorpha", "GCF_000151735.1_Cavpor3.0"),
    ("chilan", "Chinchilla lanigera", "chinchilla", "Hystricomorpha", "GCF_000276665.1_ChiLan1.0"),
    ("octdeg", "Octodon degus", "degu", "Hystricomorpha", "GCF_000260255.1_OctDeg1.0"),
    ("hetgla", "Heterocephalus glaber", "naked mole-rat", "Hystricomorpha", "GCF_000247695.1_HetGla_female_1.0"),
    ("fukdam", "Fukomys damarensis", "Damaraland mole-rat", "Hystricomorpha", "GCF_012274545.1_DMR_v1.0_HiC"),
    ("ictri", "Ictidomys tridecemlineatus", "thirteen-lined ground squirrel", "Sciuridae", "GCF_016881025.1_HiC_Itri_2"),
    ("spedau", "Spermophilus dauricus", "Daurian ground squirrel", "Sciuridae", "GCA_002406435.1_ASM240643v1"),
    ("marmon", "Marmota monax", "woodchuck", "Sciuridae", "GCF_021218885.2_Marmota_monax_Labrador192_F-V1.1"),
    ("marfla", "Marmota flaviventris", "yellow-bellied marmot", "Sciuridae", "GCF_003676075.3_GSC_YBM_2.1"),
    ("scicar", "Sciurus carolinensis", "gray squirrel", "Sciuridae", "GCF_902686445.1_mSciCar1.2"),
    ("cascan", "Castor canadensis", "beaver", "Castoridae", "GCF_001984765.1_C.can_genome_v1.0"),
    ("jacjac", "Jaculus jaculus", "jerboa", "Dipodidae", "GCF_020740685.1_mJacJac1.mat.Y.cur"),
    ("mesaur", "Mesocricetus auratus", "golden hamster", "Muroidea", "GCF_017639785.1_BCM_Maur_2.0"),
    ("perman", "Peromyscus maniculatus", "deer mouse", "Muroidea", "GCF_003704035.1_HU_Pman_2.1.3"),
    ("rn8", "Rattus norvegicus", "rat (GRCr8)", "Muroidea", "GCF_036323735.1_GRCr8"),
    ("mm39", "Mus musculus", "mouse (GRCm39)", "Muroidea", "GCF_000001635.27_GRCm39"),
]
ASM = [a[0] for a in ASSEMBLIES]
ASM_INFO = {a[0]: dict(species=a[1], common=a[2], clade=a[3], stem=a[4]) for a in ASSEMBLIES}

# The five genes of the claim, and controls: TNFRSF11B (osteoprotegerin, the closest paralog of DcR3) and MCHR1 are
# kept by rodents; CETP is known to be absent from mouse and rat; GULO (queried with the rat protein, since the human
# gene is a pseudogene) is known to be broken in guinea pigs.
GENES = ["TNFRSF6B", "IL26", "S100A12", "MCHR2", "IL37"]
CONTROLS = ["TNFRSF11B", "MCHR1", "CETP", "GULO"]
# Neighbors of each gene in the human genome, used as synteny anchors.
ANCHORS = {
    "TNFRSF6B": ["ARFRP1", "RTEL1", "ZGPAT", "LIME1", "SLC2A4RG", "STMN3", "GMEB2"],
    "MCHR2": ["SIM1", "ASCC3", "GRIK2"],
    "IL26": ["IFNG", "IL22"],
    "S100A12": ["S100A8", "S100A9", "S100A7", "S100A11"],
    "IL37": ["IL1B", "IL1A", "IL36A", "IL36B", "IL36G", "IL36RN", "IL1F10", "IL1RN"],
}
SYNTENY_WINDOW = 1_000_000   # anchors counted if their best model lies on the same sequence within 1 Mb
MIN_COV = 0.90               # intact = reverse best hit, >= 90% of the human protein aligned, no frameshift, no stop

# Guinea pig RNA-seq (healthy adult colon, first 4 million read-1 sequences of each run) mapped to mCavPor4.1
RNA_RUNS = ["SRR18919721", "SRR18919723"]
REFSEQ = {"XM_003462829.6": ("guinea pig", "TNFRSF6B"), "XM_005335882.5": ("thirteen-lined ground squirrel", "MCHR2"),
          "XM_021728691.3": ("thirteen-lined ground squirrel", "IL26"),
          "XM_005331250.5": ("thirteen-lined ground squirrel", "S100A12"),
          "XM_005340256.3": ("thirteen-lined ground squirrel", "IL37")}

# TOGA classes, most intact first (when a species has several assemblies, the most intact class is used)
TOGA_ORDER = ["I", "PI", "UL", "L", "M", "PM", "PG", "NA"]
TOGA_GENES = {"ENSG00000243509": "TNFRSF6B", "ENSG00000111536": "IL26", "ENSG00000163221": "S100A12",
              "ENSG00000152034": "MCHR2", "ENSG00000125571": "IL37", "ENSG00000164761": "TNFRSF11B",
              "ENSG00000128285": "MCHR1", "ENSG00000087237": "CETP"}
