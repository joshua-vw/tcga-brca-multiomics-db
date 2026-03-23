import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import pandas as pd
from src.probe_gene_bridge import explode_probegenepair, filter_for_promoters, remove_multiple_genegroupings

locations = pd.read_csv(snakemake.input.locations, index_col=0)  # noqa: F821
islands   = pd.read_csv(snakemake.input.islands,   index_col=0)  # noqa: F821
other     = pd.read_csv(                                          # noqa: F821
    snakemake.input.other,                                        # noqa: F821
    usecols=["Unnamed: 0", "UCSC_RefGene_Name", "UCSC_RefGene_Group"],
).rename(columns={"Unnamed: 0": "probe_id"})

annotation = locations.join(islands, how="left")
annotation.index.name = "probe_id"
annotation = annotation.reset_index()
annotation = annotation.merge(other, on="probe_id", how="left")

bridge = explode_probegenepair(annotation)
bridge = filter_for_promoters(bridge)
bridge = remove_multiple_genegroupings(bridge)

bridge.to_csv(snakemake.output[0], sep="\t", index=False)  # noqa: F821
