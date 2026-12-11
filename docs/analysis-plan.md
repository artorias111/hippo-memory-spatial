Do genome maintainence programs respond to learning? And where (if Visium)?
By "Genome maintainence program" I mean DNA repair, chromatin folding, transposable elements, etc.

Pseudobulk:
In neurons retained post-filtering, 3 types (Dentate Gyrus, excitatory, inhibitory). 

Comparison: 
HC vs SOR samples (6 each), 3 cell types in each sample.
Unit: the mouse. Raw counts summed per mouse per cell type, n = 6 vs 6.

pseudobulk plan:
- Raw count taken, DESeq2 doesn't take normalized data.
- One DESeq2 run per cell type. Main model: `~ condition` (SOR vs HC, and HC is the reference). Sensitivity: `~ log_median_depth + condition`.
- Genes filtered by expression `filter_by_expr`
- Positive control (IEGs): in `metadata/positive_controls.tsv`
- FDR cutoff: BH FDR < 0.05 
- Gene-set test: decoupler ulm on the Wald statistic, per cell type, BH across 3 sets x 3 cell types.
- Gene-set p-values are also computed by sample-label permutation (all 6 vs 6 splits, DE rerun per split). 
  - Reason: ulm treats genes as independent, and co-regulated genes make its p-values too small.
- Null: Non-significant = no effect larger than the MDE (≈ 2.8 × lfcSE), reported per gene.

Genome maintenance, three pre-specified GO Biological Process sets (mouse, including child terms):
- DNA repair, GO:0006281
- Chromatin remodeling, GO:0006338
- Transposable element silencing, GO:0010526
Gene lists are frozen by a script from a dated GO release and committed to `metadata/gene_sets/`. No other sets are tested.
