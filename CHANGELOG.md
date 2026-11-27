# Changelog

Notable changes to the analysis code and, where they change them, to the results. Entries are
relative to the version shared with co-authors in April 2023.

## Unreleased

### Fixed

- **DESeq2:** `knockout_*` contrast tables were written with the log2 fold-change sign inverted
  relative to their file names.
- **featureCounts:** reads on `chrM` and unplaced contigs were not counted, because the HISAT2 index
  uses UCSC chromosome names and the Ensembl GTF does not; `config/chrom-aliases.csv` now maps them.
  All 37 mitochondrial genes previously had zero counts.
- **featureCounts:** with subread >= 2.0.2 (the pinned environment has 2.0.3), `-p` alone counts
  reads rather than fragments; added `--countReadPairs`.
- **Sample QC:** batch-adjusted PCA/UMAP filtered genes on residual sums (keeping an arbitrary ~20%);
  they now use `edgeR::filterByExpr` and drop zero-variance genes. The library-size plot is drawn for
  raw counts only.
- **GSEA:** duplicate gene symbols were averaged, mixing well-measured fold changes with near-zero
  estimates; each symbol now keeps its most highly expressed entry. An empty result no longer fails
  the plotting step.
- **Summary report:**
  - "Shared" volcano colouring counted genes outside the significance cut-off and matched missing
    symbols to each other. It now requires adjusted P < 0.01 in the plotted comparison and matches
    rows by Ensembl ID (RNA) or symbol (phospho).
  - The starved RPTOR phospho volcano used the nutrient-fed lists.
  - Points beyond the axis limits were silently dropped (e.g. CDCP1); they are now drawn as
    triangles at the limit.
  - Phospho Venn diagrams counted phosphosites rather than genes.
- **Phospho and summary reports:** isoform accessions (e.g. `P09496-2`) were dropped because the
  UniProt mapping lists canonical accessions only; they now map through their canonical entry.
- **PubMed summary report:** literature counts for the mTOR target were labelled "Hippo"; fixed a
  duplicate chunk label, the isoform lookup and dropped out-of-range points.

### Added

- `tx/figures`: knockout vs. WT summary figures (volcano plots, heatmaps, Reactome enrichment) for
  nutrient-fed and starved cells.
- `tx/downstream/config/config.example.yml`.

### Changed

- `summary/README-pubmed.Rmd`: the literature target (mTOR or Hippo) is a render parameter
  (`pubmed_target`) instead of a constant edited in the source.

### Effect on results

Rerunning RNA-seq with these fixes (2026-11): condition log2 fold changes correlate at r >= 0.999
with the 2023 run and DE gene counts change by < 1%; mitochondrial genes are now tested (1-17 DE per
contrast). Hallmark `MTORC1_SIGNALING` in RPTOR KO vs. vector (starved) moves from adjusted P 0.047
to 0.057.
