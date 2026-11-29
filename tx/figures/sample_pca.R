#!/usr/bin/env Rscript
#
# RNA-Seq sample PCA for each nutrient condition (fig. S8A/B)
#
# For the starved and nutrient-fed libraries separately (16 each: WT, ΔRPTOR, ΔRICTOR, ΔMEAK7 x four
# technical replicates), plots the first two principal components of variance-stabilised expression:
#
#   - genes: the differential expression count filter (>= 10 counted fragments in >= 4 of the 32
#     libraries), so the PCA and the DESeq2 condition contrasts use the same genes
#   - transform: DESeq2 vst(blind = TRUE) of the 16 libraries in the nutrient condition
#   - PCA: prcomp on all filtered genes, centred, not scaled
#
# The replicate index is not adjusted for: the libraries are same-day technical replicates of one
# clone per genotype, so the index is not a batch.
#
# usage: Rscript sample_pca.R [config/config.yml]
#
suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
})

args <- commandArgs(trailingOnly = TRUE)
cfg <- yaml::read_yaml(if (length(args) > 0) args[1] else "config/config.yml")

out_dir <- file.path(cfg$output_dir, "sample-pca")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

GENOTYPES <- c(v = "WT", Rap = "ΔRPTOR", Ric = "ΔRICTOR", m7 = "ΔMEAK7")
GENOTYPE_COLORS <- c("WT" = "#2a78d6", "ΔRPTOR" = "#2e9e4f", "ΔRICTOR" = "#d03b3b", "ΔMEAK7" = "#e08a1e")
NUTRIENTS <- c(starved = "starved", nutri = "nutrient-fed")
INK <- "#1f1f1e"
INK_MUTED <- "#5c5b57"

counts <- read_tsv(file.path(cfg$rnaseq_dir, "expr/raw/data.tsv"), show_col_types = FALSE) %>%
  column_to_rownames("Geneid") %>%
  as.matrix()

mdata <- read_tsv(file.path(cfg$rnaseq_dir, "expr/raw/column-metadata.tsv"), col_types = "fff") %>%
  mutate(sample = colnames(counts))

# the metadata file has no sample id column; check that its rows line up with the count columns
stopifnot(all(str_detect(mdata$sample, sprintf("^%s_.*_%s_%s$", mdata$knockout, mdata$nutrient, mdata$batch))))
stopifnot(ncol(counts) == 32, setequal(levels(mdata$knockout), names(GENOTYPES)))

# same gene filter as the DESeq2 condition model (tx/downstream/scripts/run_deseq2.R)
keep <- rowSums(counts >= 10) >= 4L
counts <- counts[keep, ]
message(sprintf("%d genes pass the count filter", nrow(counts)))

scores <- map_dfr(names(NUTRIENTS), function(nutrient) {
  samples <- mdata %>% filter(nutrient == !!nutrient)
  stopifnot(nrow(samples) == 16, all(table(droplevels(samples$knockout)) == 4))

  dds <- DESeqDataSetFromMatrix(counts[, samples$sample], samples, design = ~ knockout)
  expr <- assay(vst(dds, blind = TRUE))

  pca <- prcomp(t(expr), center = TRUE, scale. = FALSE)
  var_explained <- pca$sdev^2 / sum(pca$sdev^2)

  tibble(nutrient = NUTRIENTS[[nutrient]], sample = samples$sample,
         genotype = factor(GENOTYPES[as.character(samples$knockout)], levels = GENOTYPES),
         replicate = samples$batch,
         PC1 = pca$x[, 1], PC2 = pca$x[, 2],
         PC1_var = var_explained[1], PC2_var = var_explained[2])
})

write_tsv(scores, file.path(out_dir, "sample-pca-scores.tsv"))

plot_pca <- function(df) {
  axis_label <- function(pc) sprintf("%s (%.1f%% of variance)", pc, 100 * df[[paste0(pc, "_var")]][1])

  ggplot(df, aes(PC1, PC2, colour = genotype)) +
    geom_point(size = 2) +
    ggrepel::geom_text_repel(aes(label = replicate), size = 2.2, min.segment.length = Inf,
                             seed = 1, show.legend = FALSE) +
    scale_colour_manual(values = GENOTYPE_COLORS, name = NULL) +
    labs(title = df$nutrient[1], x = axis_label("PC1"), y = axis_label("PC2")) +
    theme_classic(base_size = 8) +
    theme(axis.line = element_line(linewidth = 0.3, colour = INK_MUTED),
          axis.ticks = element_line(linewidth = 0.3, colour = INK_MUTED),
          axis.text = element_text(colour = INK),
          plot.title = element_text(colour = INK, face = "bold", size = 9, hjust = 0.5),
          legend.text = element_text(colour = INK))
}

panels <- map(unname(NUTRIENTS), function(n) plot_pca(filter(scores, nutrient == n)))

fig <- patchwork::wrap_plots(panels, nrow = 1, guides = "collect") +
  patchwork::plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 11))

ggsave(file.path(out_dir, "sample-pca.pdf"), fig, width = 7.2, height = 3.2, device = cairo_pdf)
ggsave(file.path(out_dir, "sample-pca.png"), fig, width = 7.2, height = 3.2, dpi = 300, bg = "white")

writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info.txt"))
