#
# mTORC3 RNA-Seq sample visualization
#
library(tidyverse)
library(uwot)
library(NMF)
library(viridis)

set.seed(1)

gene_expr <- read_tsv(snakemake@input[[1]], col_types = cols()) %>%
  column_to_rownames("Geneid") %>%
  as.matrix()

# color legend
color_pal <- c("orange1", "green1", "red1", "deepskyblue1")

# exclude any genes with missing values (in rare cases, the batch adjustment approach
# may result in some NA values)
num_nas <- apply(gene_expr, 1, function(x) { sum(is.na(x)) })
mask <- num_nas == 0

gene_expr <- gene_expr[mask, ]

# load count table & sample metadata
sample_mdata <- read_tsv(snakemake@input[[2]], col_types = 'fff')

# library sizes are only meaningful for raw counts; the batch-adjusted data are per-gene model
# residuals (see create_batch_adjusted_counts.R)
if ("library_sizes" %in% names(snakemake@output)) {
  lib_sizes <- apply(gene_expr, 2, sum)

  dat <- cbind(sample_mdata, total_reads = lib_sizes)

  ggplot(dat, aes(x = knockout, y = total_reads, fill = knockout, label = batch, group = batch)) +
    geom_col(position = position_dodge(0.9)) +
    facet_wrap(~nutrient) +
    geom_text(position = position_dodge(width = 0.8), vjust = -0.5, show.legend = FALSE) +
    scale_fill_manual(values = color_pal) +
    theme_bw() +
    ggtitle("Library sizes")

  ggsave(snakemake@output[["library_sizes"]], width=1080, height=1080, units='px', dpi=192)
}

# values used for the PCA, UMAP and heatmaps: raw counts are converted to log2-CPM so the plots
# follow sample structure rather than library size and the most highly expressed genes; the
# batch-adjusted residuals are used as they are
transform <- snakemake@params[["transform"]]
data_label <- snakemake@params[["data_label"]]

if (transform == "log2cpm") {
  # keep expressed genes only: with a prior count, unexpressed genes get log2-CPM values that vary
  # with library size alone, and scaling would give that variation full weight
  lib_sizes <- colSums(gene_expr)
  groups <- interaction(sample_mdata$knockout, sample_mdata$nutrient)
  keep <- edgeR::filterByExpr(gene_expr, group = groups, lib.size = lib_sizes)
  gene_expr <- edgeR::cpm(gene_expr[keep, ], lib.size = lib_sizes, log = TRUE, prior.count = 1)
} else if (transform != "none") {
  stop(sprintf("unknown transform '%s' (expected 'log2cpm' or 'none')", transform))
}

# remove genes with zero variance (required for scaled PCA); a sum-based filter would be wrong for
# the batch-adjusted data, whose values are residuals that can be negative
gene_vars <- apply(gene_expr, 1, var)
gene_expr <- gene_expr[gene_vars > 0, ]

pca <- prcomp(t(gene_expr), scale = TRUE)

pca_dat <- pca$x[, 1:2]
colnames(pca_dat) <- c("PC1", "PC2")

# compute variance explained
var_explained <- round(summary(pca)$importance[2, 1:2] * 100, 2)

# add metadata
pca_dat <- pca_dat %>%
  as.data.frame() %>%
  rownames_to_column('row_label')

pca_dat <- cbind(pca_dat, sample_mdata)

ggplot(pca_dat, aes(x = PC1, y = PC2, color = knockout, shape = nutrient, label = batch)) +
  geom_point() +
  geom_text(hjust = 0, vjust = 0, nudge_y = 0.05, nudge_x = 0.05, size = 6, show.legend = FALSE) + 
  scale_colour_manual(values = color_pal) +
  theme_bw() +
  ggtitle(sprintf("Sample PCA (%s)", data_label)) +
  xlab(sprintf("PC1 (%.2f%% variance)", var_explained[1])) +
  ylab(sprintf("PC2 (%.2f%% variance)", var_explained[2]))

ggsave(snakemake@output[["pca"]], width=1080, height=1080, units='px', dpi=192)

# UMAP
umap_dat <- umap(t(gene_expr), n_neighbors = 15, n_components = 2,
                 init = 'spectral', scale = TRUE, min_dist = 0.01)
colnames(umap_dat) <- c("UMAP1", "UMAP2")

# add metadata
umap_dat <- umap_dat %>%
  as.data.frame() %>%
  rownames_to_column('row_label')

umap_dat <- cbind(umap_dat, sample_mdata)

ggplot(umap_dat, aes(x = UMAP1, y = UMAP2, color = knockout, shape = nutrient, label = batch)) +
  geom_point() +
  geom_text(hjust = 0, vjust = 0, nudge_y = 0.05, nudge_x = 0.05, size = 6, show.legend = FALSE) + 
  scale_colour_manual(values = color_pal) +
  theme_bw() +
  ggtitle(sprintf("Sample UMAP (%s)", data_label)) +
  xlab("UMAP1") +
  ylab("UMAP2")

ggsave(snakemake@output[["umap"]], width=1080, height=1080, units='px', dpi=192)

# Heatmap (pearson)
pearson_mat <- cor(gene_expr)

aheatmap(pearson_mat,
         annRow = sample_mdata[, 1:2], annCol = sample_mdata[, 3],
         color = viridis(100), main = sprintf("Sample Correlation Heatmap (Pearson, %s)", data_label),
         filename=snakemake@output[["pearson"]])

# Heatmap (spearman)
spearman_mat <- cor(gene_expr, method='spearman')

aheatmap(spearman_mat,
         annRow = sample_mdata[, 1:2], annCol = sample_mdata[, 3],
         color = viridis(100), main = sprintf("Sample Correlation Heatmap (Spearman, %s)", data_label),
         filename=snakemake@output[["spearman"]])
