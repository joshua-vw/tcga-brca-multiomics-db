from pathlib import Path
import pandas as pd
 
from src.probe_gene_bridge import explode_probegenepair, filter_for_promoters, remove_multiple_genegroupings
from src.io import read_table, map_rnaseq, map_methylation, download_rnaseq, download_methylation, download_illumina450k, read_probe_location
from src.reformat_clinical import drop_fully_missing, drop_irrelevant_columns, filter_clinical_rows

##################################################
#Download RNA-seq expression data and mapping to clincal data using gdc-client and gdc-api
##################################################

#Download RNA-seq expression data based on manifest
download_rnaseq()

#Read in RNA-seq expression manifest 
rnaseq_manifest = pd.read_csv(Path("data/raw/rna_seq/manifest_rnaseq.txt"), sep='\t')

# Map RNA-seq file UUIDs (specific to samples) to case IDs (specific to patient enrollment) using GDC API.
rnaseq_mapping = map_rnaseq(rnaseq_manifest)

#Add and rename all relevant columns onto rnaseq_mapping, which maps rnaseq expression data to clincial data
rnaseq_manifest = rnaseq_manifest.rename(columns={"id": "file_UUID", "filename": "aliquot_UUID"})
rnaseq_mapping = rnaseq_mapping.rename(columns={"id": "file_UUID"})
rnaseq_mapping = rnaseq_mapping.merge(rnaseq_manifest[["file_UUID", "aliquot_UUID"]], on="file_UUID")
rnaseq_mapping = rnaseq_mapping[["file_UUID", "aliquot_UUID", "cases.case_id"]]


##################################################
#Download Methylation probe data, mapping to clincal data and probe mapping to gene data using gdc-client, gdc-api and the Illumina 450K manifest
##################################################

# Map methylation file UUIDs (specific to samples) to case IDs (specific to patient enrollment) using GDC API.
methylation_mapping = map_methylation(rnaseq_mapping)

#Rename all relevant columns onto rnaseq_mapping, which maps methylation probe data to clincial data
methylation_mapping = methylation_mapping.rename(columns={"methylation_file_id": "file_UUID", "file_name": "aliquot_UUID", "case_id": "cases.case_id"})

#Download Methylation probe data based on mapping data
download_methylation(methylation_mapping)

#Download the Illumina 450k annotation file (contains probe locations and other metadata). And use R to extract Locations.rda, Islands.UCSC.rda and other.rda as CSV files
download_illumina450k()

#Get location information associated with each methylation probe
probe_annotation = read_probe_location()


##################################################
#Build the probe-gene bridge table
##################################################

#Explode semicolon seperated values of "UCSC_RefGene_Name" and "UCSC_RefGene_Group" into one row per probe-gene pair.
bridge = explode_probegenepair(probe_annotation)


# Keep only promoter-associated probes
bridge = filter_for_promoters(bridge)

#Probes can sit in multiple genomic contexts (e.g. TSS200 and 5'UTR). To avoid double-counting, we will keep only the most specific context per probe-gene pair, defined by this priority order: TSS200 > TSS1500 > 5'UTR > 1stExon. This is somewhat subjective but based on general principles of gene regulation (e.g. promoter-proximal regions tend to have more direct regulatory impact than distal ones).
bridge = remove_multiple_genegroupings(bridge)



##################################################
#Read in clinical data and remove irrelevant data
##################################################

#Read clinical data
clin = read_table("data/raw/clinical/clinical.tsv")

#Drop columns that are fully missing (NA or sentinel values)
clin = drop_fully_missing(clin)

#Read the list of relevant clinical attributes
relevant_clincial_attributes = read_table("data/processed/relevant_clinical_attributes.tsv")

#Drop irrelevant columns. This is based on manual review of the data.
clin = drop_irrelevant_columns(clin, relevant_clincial_attributes)

# Filter clinical data to only those cases with both expression and methylation data.
clin = filter_clinical_rows(clin, rnaseq_mapping, methylation_mapping)


##################################################
#Write out all processed data
##################################################

processed = Path("data") / "processed"

clin.to_csv(processed / "clinical.tsv", sep="\t", index=False)

rnaseq_mapping.to_csv(processed / "rnaseq_mapping.tsv", sep="\t", index=False)

methylation_mapping.to_csv(processed / "methylation_mapping.tsv", sep="\t", index=False)

methylation_mapping.to_csv(processed / "probe_gene_bridge.tsv", sep="\t", index=False)

