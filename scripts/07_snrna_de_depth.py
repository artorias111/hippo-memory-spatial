import numpy as np
import pandas as pd
import scanpy as sc
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

from hippo_memory_spatial.config import PROCESSED_DIR, RESULTS_DIR

pdata = sc.read_h5ad(PROCESSED_DIR / "snrna_pseudobulk.h5ad")
nuclei = sc.read_h5ad(PROCESSED_DIR / "snrna_filtered.h5ad", backed="r").obs
depth = nuclei.groupby(["sample", "cell_type"], observed=True)["total_counts"].median()

main = pd.read_csv(RESULTS_DIR / "snrna_de.tsv", sep="\t", index_col="gene_id")

all_results = []
for cell_type in pdata.obs["cell_type"].unique():
    pb = pdata[pdata.obs["cell_type"] == cell_type].copy()
    keep = main.index[main["cell_type"] == cell_type]
    pb = pb[:, keep].copy()

    counts = pd.DataFrame(np.rint(pb.X).astype(int), index=pb.obs_names, columns=pb.var_names)
    meta = pb.obs[["condition", "sample"]].copy()
    meta["log_median_depth"] = [np.log(depth[(s, cell_type)]) for s in meta["sample"]]
    meta["log_median_depth"] = meta["log_median_depth"] - meta["log_median_depth"].mean()
    print(cell_type)
    print(meta.sort_values("condition").to_string())

    dds = DeseqDataSet(counts=counts, metadata=meta, design="~log_median_depth + condition", quiet=True)
    dds.deseq2()
    stats = DeseqStats(dds, contrast=["condition", "SOR", "HC"], quiet=True)
    stats.summary()

    res = stats.results_df[["log2FoldChange", "lfcSE", "pvalue", "padj"]].copy()
    res["cell_type"] = cell_type
    print(cell_type, "padj < 0.05:", (res["padj"] < 0.05).sum())
    all_results.append(res)

depth_res = pd.concat(all_results)
depth_res.index.name = "gene_id"

both = main.reset_index().merge(depth_res.reset_index(), on=["gene_id", "cell_type"], suffixes=("_main", "_depth"))
both = both[["gene_id", "gene_name", "cell_type", "log2FoldChange_main", "log2FoldChange_depth", "lfcSE_main", "lfcSE_depth", "padj_main", "padj_depth"]]
both.to_csv(RESULTS_DIR / "snrna_de_depth_sensitivity.tsv", sep="\t", index=False, float_format="%.4g")

for cell_type, df in both.groupby("cell_type"):
    sig_main = df["padj_main"] < 0.05
    sig_depth = df["padj_depth"] < 0.05
    r = df["log2FoldChange_main"].corr(df["log2FoldChange_depth"])
    print(cell_type, "sig main:", sig_main.sum(), "sig depth:", sig_depth.sum(), "both:", (sig_main & sig_depth).sum(), "LFC r:", round(r, 3))
