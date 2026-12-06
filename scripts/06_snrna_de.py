import decoupler as dc
import numpy as np
import pandas as pd
import scanpy as sc
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

from hippo_memory_spatial.config import PROCESSED_DIR, REPO_ROOT, RESULTS_DIR

adata = sc.read_h5ad(PROCESSED_DIR / "snrna_filtered.h5ad")

pdata = dc.pp.pseudobulk(adata, sample_col="sample", groups_col="cell_type", layer="counts", mode="sum")
assert (pd.crosstab(pdata.obs["sample"], pdata.obs["cell_type"]) == 1).all().all()
pdata.write_h5ad(PROCESSED_DIR / "snrna_pseudobulk.h5ad")

controls = pd.read_csv(REPO_ROOT / "metadata" / "positive_controls.tsv", sep="\t")

all_results = []
for cell_type in pdata.obs["cell_type"].unique():
    pb = pdata[pdata.obs["cell_type"] == cell_type].copy()
    n_genes_before = pb.n_vars
    dc.pp.filter_by_expr(pb, group="condition")
    print(cell_type, "mice:", pb.n_obs, "genes:", n_genes_before, "->", pb.n_vars)

    counts = pd.DataFrame(np.rint(pb.X).astype(int), index=pb.obs_names, columns=pb.var_names)
    meta = pb.obs[["condition"]]

    dds = DeseqDataSet(counts=counts, metadata=meta, design="~condition", quiet=True)
    dds.deseq2()
    stats = DeseqStats(dds, contrast=["condition", "SOR", "HC"], quiet=True)
    stats.summary()

    res = stats.results_df
    res["gene_name"] = pb.var["gene_name"]
    res["ci_low"] = res["log2FoldChange"] - 1.96 * res["lfcSE"]
    res["ci_high"] = res["log2FoldChange"] + 1.96 * res["lfcSE"]
    res["mde"] = 2.8 * res["lfcSE"]
    res["cell_type"] = cell_type
    print(cell_type, "padj < 0.05:", (res["padj"] < 0.05).sum(), "padj NaN:", res["padj"].isna().sum())
    all_results.append(res)

results = pd.concat(all_results)
results.index.name = "gene_id"
results.to_csv(RESULTS_DIR / "snrna_de.tsv", sep="\t", float_format="%.4g")

pc = results[results["gene_name"].isin(controls["gene"])]
pc = pc[["gene_name", "cell_type", "baseMean", "log2FoldChange", "ci_low", "ci_high", "mde", "pvalue", "padj"]]
pc = pc.sort_values(["gene_name", "cell_type"])
pc.to_csv(RESULTS_DIR / "snrna_de_positive_controls.tsv", sep="\t", float_format="%.4g")

missing = set(controls["gene"]) - set(pc["gene_name"])
print("positive controls removed by filter_by_expr in every type:", sorted(missing))
print(pc.to_string())
