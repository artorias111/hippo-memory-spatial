import anndata as ad
import decoupler as dc
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

from hippo_memory_spatial.config import PROCESSED_DIR, RAW_DIR, REPO_ROOT, RESULTS_DIR

counts = pd.read_csv(RAW_DIR / "geo" / "GSE223066_tximport-counts_learning1.txt.gz", sep="\t", index_col="gene")
counts = counts.T.round().astype(int)
print("samples:", list(counts.index))

genes = pd.read_csv(PROCESSED_DIR / "snrna" / "all_genes.csv").drop_duplicates("gene_id").set_index("gene_id")
controls = pd.read_csv(REPO_ROOT / "metadata" / "positive_controls.tsv", sep="\t")

obs = pd.DataFrame({"condition": ["HC" if "HC" in s else "SOR" for s in counts.index]}, index=counts.index)
assert (obs["condition"].value_counts() == 4).all()

bulk = ad.AnnData(X=counts.values.astype(float), obs=obs, var=pd.DataFrame(index=counts.columns))
n_genes_before = bulk.n_vars
dc.pp.filter_by_expr(bulk, group="condition")
print("genes:", n_genes_before, "->", bulk.n_vars)

kept = pd.DataFrame(np.rint(bulk.X).astype(int), index=bulk.obs_names, columns=bulk.var_names)
dds = DeseqDataSet(counts=kept, metadata=bulk.obs, design="~condition", quiet=True)
dds.deseq2()
stats = DeseqStats(dds, contrast=["condition", "SOR", "HC"], quiet=True)
stats.summary()

res = stats.results_df
res["gene_name"] = genes.reindex(res.index)["gene_name"].values
res["ci_low"] = res["log2FoldChange"] - 1.96 * res["lfcSE"]
res["ci_high"] = res["log2FoldChange"] + 1.96 * res["lfcSE"]
res["mde"] = 2.8 * res["lfcSE"]
res.index.name = "gene_id"
res.to_csv(RESULTS_DIR / "bulk_de.tsv", sep="\t", float_format="%.4g")
print("no symbol:", res["gene_name"].isna().sum())
print("padj < 0.05:", (res["padj"] < 0.05).sum(), "median mde:", round(res["mde"].median(), 3))

pc = res[res["gene_name"].isin(controls["gene"])]
pc = pc[["gene_name", "baseMean", "log2FoldChange", "ci_low", "ci_high", "mde", "pvalue", "padj"]].sort_values("gene_name")
pc.to_csv(RESULTS_DIR / "bulk_de_positive_controls.tsv", sep="\t", float_format="%.4g")
print(pc.to_string())
print("positive controls removed by filter_by_expr:", sorted(set(controls["gene"]) - set(pc["gene_name"])))
