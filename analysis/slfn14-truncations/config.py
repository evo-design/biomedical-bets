"""Gene-specific settings for slfn14-truncations (read by gb_common.py and the numbered scripts)."""
SLUG = "slfn14-truncations"
GENE = "SLFN14"
ENSG = "ENSG00000236320"
# UK Biobank fields (irnt) whose gene-burden rows are tabulated, in display order
TRAITS = {"30080": "Platelet count", "30090": "Plateletcrit", "30100": "Mean platelet volume",
          "30110": "Platelet distribution width", "30240": "Reticulocyte percentage", "30250": "Reticulocyte count",
          "30020": "Haemoglobin", "30040": "Mean corpuscular volume", "30840": "Total bilirubin"}
# fields with per-variant downloads (allelic series)
VARIANT_TRAITS = ["30110", "30100", "30240"]
# Pan-UK Biobank fields for the common-variant (linkage) ceiling, and the GRCh37 gene record from Ensembl
PANUKB_TRAITS = ["30110", "30100", "30240"]
ENSEMBL37 = "https://grch37.rest.ensembl.org/lookup/id/ENSG00000236320?content-type=application/json"
# canonical transcript of the Genebass annotation (protein length for the figure)
ENSEMBL38_CDS = "https://rest.ensembl.org/sequence/id/ENST00000674182?type=cds;content-type=application/json"
ENSEMBL38_TX = "https://rest.ensembl.org/lookup/id/ENST00000674182?expand=1;content-type=application/json"
