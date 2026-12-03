import pandas as pd
import scanpy as sc

from hippo_memory_spatial.config import PROCESSED_DIR, RESULTS_DIR

MIN_NUCLEI_PER_MOUSE = 50
NOT_A_CELL_TYPE = ["Doublet", "Unknown", "Neuron"]

adata = sc.read_h5ad(PROCESSED_DIR / "snrna_celltypes.h5ad")
print("before:", adata.n_obs)

adata = adata[~adata.obs["cell_type"].isin(NOT_A_CELL_TYPE)].copy()
print("after dropping doublets, unknown, generic neuron:", adata.n_obs)

counts = pd.crosstab(adata.obs["cell_type"], adata.obs["sample"])
min_per_mouse = counts.min(axis=1)
keep = min_per_mouse[min_per_mouse >= MIN_NUCLEI_PER_MOUSE].index

summary = pd.DataFrame({"min_nuclei_per_mouse": min_per_mouse, "kept": min_per_mouse >= MIN_NUCLEI_PER_MOUSE})
summary.to_csv(RESULTS_DIR / "snrna_celltype_keep.tsv", sep="\t")

adata = adata[adata.obs["cell_type"].isin(keep)].copy()
assert (pd.crosstab(adata.obs["cell_type"], adata.obs["sample"]) >= MIN_NUCLEI_PER_MOUSE).all().all()

adata.write_h5ad(PROCESSED_DIR / "snrna_filtered.h5ad")

print(summary)
print("final:", adata.n_obs)
