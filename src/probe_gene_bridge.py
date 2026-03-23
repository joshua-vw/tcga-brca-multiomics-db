

#Explode semicolon seperated values of "UCSC_RefGene_Name" and "UCSC_RefGene_Group" into one row per probe-gene pair.
def explode_probegenepair(annotation):
    # Drop probes with no gene annotation
    bridge = annotation.dropna(subset=["UCSC_RefGene_Name"]).copy()

    # Split semicolon-separated genes and groups into lists
    bridge["gene"] = bridge["UCSC_RefGene_Name"].str.split(";")
    bridge["group"] = bridge["UCSC_RefGene_Group"].str.split(";")

    # Explode so each probe-gene pair is its own row
    bridge = bridge.explode(["gene", "group"])

    # Keep only relevant columns
    bridge = bridge[["probe_id", "gene", "group", "chr", "pos", "strand","Islands_Name", "Relation_to_Island"]]

    #Drop duplicate rows
    bridge = bridge.drop_duplicates()

    return bridge

# Keep only promoter-associated probes
def filter_for_promoters(bridge):
    promoter_groups = ["TSS200", "TSS1500", "5'UTR", "1stExon"]
    bridge = bridge[bridge["group"].isin(promoter_groups)]

    return (bridge)

#Probes can sit in multiple genomic contexts (e.g. TSS200 and 5'UTR). To avoid double-counting, we will keep only the most specific context per probe-gene pair, defined by this priority order: TSS200 > TSS1500 > 5'UTR > 1stExon. This is somewhat subjective but based on general principles of gene regulation (e.g. promoter-proximal regions tend to have more direct regulatory impact than distal ones).
def remove_multiple_genegroupings(bridge):
    # Define priority order — lower number = higher priority
    group_priority = {
        "TSS200": 1,
        "TSS1500": 2,
        "5'UTR": 3,
        "1stExon": 4
    }

    # Add priority column
    bridge["priority"] = bridge["group"].map(group_priority)

    # Sort by priority so most specific comes first
    bridge = bridge.sort_values("priority")

    # Keep only the most specific group per probe-gene pair
    bridge = bridge.drop_duplicates(subset=["probe_id", "gene"], keep="first")

    # Drop the helper column
    bridge = bridge.drop(columns="priority")

    bridge = bridge.reset_index(drop=True)

    return bridge


