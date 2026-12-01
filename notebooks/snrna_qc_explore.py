import matplotlib.pyplot as plt
import scanpy as sc

from hippo_memory_spatial.config import FIGURES_DIR, PROCESSED_DIR

adata = sc.read_h5ad(PROCESSED_DIR / "snrna_raw.h5ad")

adata.var["mt"] = adata.var["gene_name"].str.startswith("mt-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=True, inplace=True)

print(adata.var["mt"].sum(), "mito genes")
print(adata.obs[["total_counts", "n_genes_by_counts", "pct_counts_mt"]].describe())
print(adata.obs.groupby("sample", observed=True)[["total_counts", "n_genes_by_counts", "pct_counts_mt"]].median())

FIGURES_DIR.mkdir(exist_ok=True)
fig, axes = plt.subplots(3, 1, figsize=(10, 10))
for ax, col in zip(axes, ["log1p_total_counts", "log1p_n_genes_by_counts", "pct_counts_mt"]):
    sc.pl.violin(adata, col, groupby="sample", ax=ax, show=False, stripplot=False)
fig.tight_layout()
fig.savefig(FIGURES_DIR / "snrna_qc_violins.png", dpi=150)

sc.pl.scatter(adata, x="total_counts", y="n_genes_by_counts", color="pct_counts_mt", show=False)
plt.savefig(FIGURES_DIR / "snrna_qc_scatter.png", dpi=150)
