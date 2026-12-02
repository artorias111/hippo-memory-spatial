import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc

from hippo_memory_spatial.config import FIGURES_DIR, PROCESSED_DIR, RESULTS_DIR

# Canonical mouse brain markers, cross-checked in DropViz hippocampus (Saunders et al. 2018)
MARKERS = {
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

LABELS = {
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

adata = sc.read_h5ad(PROCESSED_DIR / "snrna_clustered.h5ad")

sc.pl.dotplot(adata, MARKERS, groupby="leiden", gene_symbols="gene_name", show=False)
plt.savefig(FIGURES_DIR / "snrna_marker_dotplot.png", dpi=150, bbox_inches="tight")
plt.close()

adata.obs["cell_type"] = adata.obs["leiden"].astype(str).map(LABELS)
assert adata.obs["cell_type"].notna().all(), "some leiden clusters have no label"

counts = pd.crosstab(adata.obs["cell_type"], adata.obs["sample"])
counts.to_csv(RESULTS_DIR / "snrna_celltype_counts.tsv", sep="\t")

adata.write_h5ad(PROCESSED_DIR / "snrna_celltypes.h5ad")

print(counts)
