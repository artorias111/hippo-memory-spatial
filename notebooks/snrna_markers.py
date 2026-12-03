# %% cells, Zed-style
import scanpy as sc
import pandas as pd
from hippo_memory_spatial.config import PROCESSED_DIR


adata = sc.read_h5ad(PROCESSED_DIR / "snrna_clustered.h5ad")
adata

# %%  Dict of markers per cell type
markers = {
    "Neuron": ["Rbfox3"],
    "Excitatory": ["Slc17a7"],
    "Inhibitory": ["Gad1", "Gad2"],
    "DG": ["Prox1"],
    "CA": ["Neurod6"],
    "Astrocyte": ["Slc1a2", "Aqp4", "Gfap"],
    "Oligodendrocyte": ["Mbp", "Plp1", "Mog"],
    "OPC": ["Pdgfra"],
    "Microglia": ["Cx3cr1", "P2ry12"],
    "Endothelial": ["Cldn5"],
}

sc.pl.dotplot(adata, markers, groupby="leiden", gene_symbols="gene_name")

# %% Label clusters
labels = {
    "0": "Doublet",
    "1": "Inhibitory neuron",
    "2": "Inhibitory neuron",
    "3": "Inhibitory neuron",
    "4": "DG neuron",
    "5": "Excitatory neuron",
    "6": "Excitatory neuron",
    "7": "Excitatory neuron",
    "8": "Excitatory neuron",
    "9": "Excitatory neuron",
    "10": "Unknown",
    "11": "Doublet",
    "12": "Doublet",
    "13": "Unknown",
    "14": "Unknown",
    "15": "DG neuron",
    "16": "Neuron",
    "17": "OPC",
    "18": "Astrocyte",
    "19": "Doublet",
    "20": "Oligodendrocyte",
    "21": "Microglia",
}

adata.obs["cell_type"] = adata.obs["leiden"].map(labels)

# make sure this is zero
adata.obs["cell_type"].isna().sum()

pd.crosstab(adata.obs["cell_type"], adata.obs["sample"])
