import pandas as pd
import scanpy as sc

from hippo_memory_spatial.config import PROCESSED_DIR, RESULTS_DIR

# Filtering parameters
MIN_GENES = 200
MAX_PCT_MT = 5
N_MADS = 5
MIN_CELLS_PER_GENE = 10

adata = sc.read_h5ad(PROCESSED_DIR / "snrna_raw.h5ad")
adata.var["mt"] = adata.var["gene_name"].str.startswith("mt-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=True, inplace=True)

obs = adata.obs
log_counts = obs["log1p_total_counts"]
median = log_counts.groupby(obs["sample"], observed=True).transform("median")
mad = (log_counts - median).abs().groupby(obs["sample"], observed=True).transform("median")

obs["low_genes"] = obs["n_genes_by_counts"] < MIN_GENES
obs["high_mt"] = obs["pct_counts_mt"] > MAX_PCT_MT
obs["high_counts"] = log_counts > median + N_MADS * mad
obs["pass_basic"] = ~(obs["low_genes"] | obs["high_mt"] | obs["high_counts"])

adata = adata[obs["pass_basic"]].copy()
sc.pp.scrublet(adata, batch_key="sample", random_state=0)

removed = pd.DataFrame({
    "n_raw": obs.groupby("sample", observed=True).size(),
    "low_genes": obs.groupby("sample", observed=True)["low_genes"].sum(),
    "high_mt": obs.groupby("sample", observed=True)["high_mt"].sum(),
    "high_counts": obs.groupby("sample", observed=True)["high_counts"].sum(),
})

adata.obs = adata.obs.drop(columns="predicted_doublet")
removed["n_kept"] = adata.obs.groupby("sample", observed=True).size()
removed["pct_kept"] = (100 * removed["n_kept"] / removed["n_raw"]).round(1)

n_genes_before = adata.n_vars
sc.pp.filter_genes(adata, min_cells=MIN_CELLS_PER_GENE)
print(f"genes kept: {adata.n_vars} of {n_genes_before}")

adata.layers["counts"] = adata.X.copy()

RESULTS_DIR.mkdir(exist_ok=True)
removed.to_csv(RESULTS_DIR / "snrna_qc_removed.tsv", sep="\t")
adata.write_h5ad(PROCESSED_DIR / "snrna_qc.h5ad")

print(removed)
print(removed.sum(numeric_only=True))
