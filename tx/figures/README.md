# Knockout vs. WT transcriptome summary figures

`ko_vs_wt_figures.R` creates one three-panel figure for each mTOR complex knockout (ΔRPTOR,
ΔRICTOR, ΔMEAK7) in each nutrient condition (nutrient-fed, starved), comparing the knockout with
WT (vector control) cells grown in the same condition:

- **A**: heatmap of the differentially expressed (DE) genes: row z-scores of variance-stabilised
  expression (DESeq2 `vst`), adjusted for the technical replicate index for display
  (`limma::removeBatchEffect`). WT samples come first. Up- and down-regulated genes are shown as
  separate blocks, each ordered by hierarchical clustering (Ward's method).
- **B**: volcano plot of the DESeq2 results (shrunken log2 fold change vs. -log10 adjusted P). The
  most significant up- and down-regulated genes are labelled, as are, in a larger bold font and
  with outlined points, a fixed list of genes of interest (`highlight_genes`), whether or not they
  are DE. Fold changes beyond the x-axis limit are drawn at the limit as triangles.
- **C**: Reactome pathway over-representation (`clusterProfiler::enricher`, hypergeometric test,
  Benjamini-Hochberg adjusted) among the up- and down-regulated genes separately, using all tested
  genes as the background and the Reactome-distributed gene sets (`ReactomePathways.gmt`). Up to
  `enrichment_num_terms` pathways with adjusted P < `enrichment_max_padj` are shown per direction.
  Bars show -log10 adjusted P (down-regulated to the left); numbers give the count of DE genes in
  each pathway; dashed lines mark the adjusted P cut-off.

DE genes are those with DESeq2 adjusted P < `max_padj` and |log2 fold change| >= `min_abs_log2fc`
(defaults: 0.01 and 1).

Gene symbols are re-annotated from the Ensembl gene ids with `org.Hs.eg.db`, since the symbols in
the DESeq2 tables predate current HGNC names (e.g. TMEM173 is now STING1) and would otherwise not
match current gene sets. Genes without a current NCBI gene record (mostly lncRNAs and pseudogenes)
keep their DESeq2-table symbol.

The inputs are the outputs of the `tx/downstream` pipeline: the raw count matrix
(`expr/raw/`) and the `condition_<KO>_<nutrient>_vs_v_<nutrient>` DESeq2 results (`deseq2/`).

## Usage

Run `just setup` from the repository root to install the locked environment, including the
pinned clusterProfiler and org.Hs.eg.db versions. Configure the input and output paths in this
directory.

```
cp config/config.example.yml config/config.yml
$EDITOR config/config.yml
```

Run `just figures` from the repository root.
For each comparison, the output directory receives a figure (`<ko>_<nutrient>.pdf` and `.png`)
and a workbook (`<ko>_<nutrient>.xlsx`) listing the DE genes and the full Reactome results.
