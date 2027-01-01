"""Gene-specific settings for ckap2l-platelet-volume (read by gb_common.py and the numbered scripts)."""
SLUG = "ckap2l-platelet-volume"
GENE = "CKAP2L"
ENSG = "ENSG00000169607"
# UK Biobank fields (irnt) whose gene-burden rows are tabulated, in display order
TRAITS = {"30080": "Platelet count", "30090": "Plateletcrit", "30100": "Mean platelet volume",
          "30110": "Platelet distribution width"}
# fields with per-variant downloads (allelic series)
VARIANT_TRAITS = ["30100", "30110"]

