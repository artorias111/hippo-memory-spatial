import matplotlib.pyplot as plt
import scanpy as sc

from hippo_memory_spatial.config import FIGURES_DIR, PROCESSED_DIR

adata = sc.read_h5ad(PROCESSED_DIR / "snrna_qc.h5ad")

sc.pp.normalize_total(adata, target_sum = 1e4)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes = 3000, batch_key = "sample")
sc.pp.pca(adata, n_comps = 50, mask_var = "highly_variable", random_state = 0)
sc.pp.neighbors(adata, n_pcs = 30, transformer = "sklearn", random_state = 0)

# Leiden clustering
sc.tl.leiden(adata, resolution = 0.5, flavor = "igraph", n_iterations = 2, directed = False, random_state = 0)
sc.tl.umap(adata, random_state = 0)

adata.var_names = adata.var_names.astype(str)
adata.write_h5ad(PROCESSED_DIR / "snrna_clustered.h5ad")

for color in ["leiden", "sample", "condition", "log1p_total_counts", "doublet_score"]:
    sc.pl.umap(adata, color=color, show=False, frameon=False)
    plt.savefig(FIGURES_DIR / f"snrna_umap_{color}.png", dpi=150, bbox_inches="tight")
    plt.close()

print(adata.obs["leiden"].value_counts().sort_index())
print(adata.obs.groupby("leiden", observed=True)["doublet_score"].mean().round(3))
