#!/usr/bin/env Rscript
#
# Knockout vs. WT transcriptome summary figures
#
# For each mTOR complex knockout (RPTOR, RICTOR, MEAK7) and nutrient condition (nutrient-fed,
# starved), creates a three-panel figure:
#
#   A. heatmap of the differentially expressed genes (WT samples first, then the knockout)
#   B. volcano plot, labelling the most significant genes and, in a larger font, a fixed list of
#      genes of interest
#   C. Reactome pathway over-representation among the up- and down-regulated genes
#
# Inputs are the outputs of the tx/downstream pipeline (raw counts + DESeq2 results).
#
# usage: Rscript ko_vs_wt_figures.R [config/config.yml]
#
suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
  library(limma)
  library(ggrepel)
  library(patchwork)
  library(clusterProfiler)
  library(openxlsx)
})

args <- commandArgs(trailingOnly = TRUE)
cfg <- yaml::read_yaml(if (length(args) > 0) args[1] else "config/config.yml")

dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)

KNOCKOUTS <- c(Rap = "ΔRPTOR", Ric = "ΔRICTOR", m7 = "ΔMEAK7")
NUTRIENTS <- c(nutri = "nutrient-fed", starved = "starved")
WT <- "v"

COLORS <- c(Up = "#d03b3b", Down = "#2a78d6", NS = "#c9c8c3")
INK <- "#1f1f1e"
INK_MUTED <- "#5c5b57"

theme_fig <- function() {
  theme_classic(base_size = 8) +
    theme(axis.line = element_line(linewidth = 0.3, colour = INK_MUTED),
          axis.ticks = element_line(linewidth = 0.3, colour = INK_MUTED),
          axis.text = element_text(colour = INK),
          strip.background = element_blank(),
          strip.text = element_text(colour = INK, face = "bold"),
          plot.title = element_text(colour = INK, face = "bold", size = 9))
}

#
# expression data used for the heatmaps: variance-stabilised counts with the batch effect removed,
# mirroring the "~ batch + condition" design used for the DESeq2 contrasts
#
load_expression <- function(rnaseq_dir) {
  counts <- read_tsv(file.path(rnaseq_dir, "expr/raw/data.tsv"), show_col_types = FALSE) %>%
    column_to_rownames("Geneid") %>%
    as.matrix()

  mdata <- read_tsv(file.path(rnaseq_dir, "expr/raw/column-metadata.tsv"), col_types = "fff") %>%
    mutate(sample = colnames(counts),
           condition = factor(paste(knockout, nutrient, sep = "_")))

  # the metadata file has no sample id column; check that its rows line up with the count columns
  stopifnot(all(str_detect(mdata$sample, sprintf("^%s_.*_%s_%s$", mdata$knockout, mdata$nutrient, mdata$batch))))

  counts <- counts[rowSums(counts) > 0, ]

  dds <- DESeqDataSetFromMatrix(counts, mdata, design = ~ batch + condition)
  vsd <- assay(vst(dds, blind = FALSE))

  expr <- removeBatchEffect(vsd, batch = mdata$batch, design = model.matrix(~ condition, mdata))

  list(expr = expr, mdata = mdata)
}

#
# DESeq2 results for one knockout vs. WT contrast, with each gene's DE status
#
load_contrast <- function(rnaseq_dir, ko, nutrient) {
  infile <- file.path(rnaseq_dir, "deseq2", sprintf("condition_%s_%s_vs_%s_%s.tsv", ko, nutrient, WT, nutrient))

  res <- read_tsv(infile, show_col_types = FALSE) %>%
    filter(!is.na(padj))

  if (any(res$padj == 0)) {
    stop(sprintf("%s: adjusted p-values of exactly 0 cannot be shown on a -log10 scale", infile))
  }

  res %>%
    mutate(label = coalesce(symbol, ensgene),
           log10padj = -log10(padj),
           status = case_when(
             padj < cfg$max_padj & log2FoldChange >= cfg$min_abs_log2fc ~ "Up",
             padj < cfg$max_padj & log2FoldChange <= -cfg$min_abs_log2fc ~ "Down",
             TRUE ~ "NS"))
}

#
# Panel A: heatmap of DE genes (row z-scores), WT samples first
#
plot_heatmap <- function(res, expr, mdata, ko, nutrient) {
  samples <- mdata %>%
    filter(nutrient == !!nutrient, knockout %in% c(WT, ko)) %>%
    mutate(group = factor(ifelse(knockout == WT, "WT", KNOCKOUTS[[ko]]), levels = c("WT", KNOCKOUTS[[ko]]))) %>%
    arrange(group, batch)

  degs <- res %>%
    filter(status != "NS") %>%
    mutate(direction = factor(status, levels = c("Up", "Down")))

  mat <- expr[degs$ensgene, samples$sample]
  zscores <- t(scale(t(mat)))

  # order genes by hierarchical clustering within each direction
  row_order <- unlist(lapply(levels(degs$direction), function(dir) {
    ind <- which(degs$direction == dir)
    ind[hclust(dist(zscores[ind, ]), method = "ward.D2")$order]
  }))

  n_dir <- table(degs$direction)
  dir_labels <- setNames(sprintf("%s (n = %s)", names(n_dir), format(as.vector(n_dir), big.mark = ",")),
                         names(n_dir))

  df <- as.data.frame(zscores) %>%
    mutate(gene = factor(rownames(zscores), levels = rev(rownames(zscores)[row_order])),
           direction = degs$direction) %>%
    pivot_longer(-c(gene, direction), names_to = "sample", values_to = "z") %>%
    left_join(samples %>% select(sample, group, batch), by = "sample")

  ggplot(df, aes(x = batch, y = gene, fill = z)) +
    geom_raster() +
    facet_grid(direction ~ group, scales = "free", space = "free", switch = "y",
               labeller = labeller(direction = dir_labels)) +
    scale_fill_gradient2(low = COLORS[["Down"]], mid = "#f0efec", high = COLORS[["Up"]], midpoint = 0,
                         limits = c(-2, 2), oob = scales::squish, name = "Row\nz-score") +
    scale_x_discrete(position = "top", expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    labs(x = NULL, y = NULL) +
    theme_fig() +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line = element_blank(),
          axis.ticks.x = element_blank(), strip.placement = "outside",
          strip.text.y.left = element_text(angle = 90), panel.spacing = unit(1.5, "pt"),
          legend.key.width = unit(6, "pt"), legend.key.height = unit(14, "pt"))
}

#
# Panel B: volcano plot
#
plot_volcano <- function(res, ko) {
  highlight <- res %>% filter(symbol %in% cfg$highlight_genes)

  missing <- setdiff(cfg$highlight_genes, highlight$symbol)
  if (length(missing) > 0) stop(sprintf("highlight genes not found in DESeq2 results: %s", paste(missing, collapse = ", ")))
  if (anyDuplicated(highlight$symbol)) stop("highlight gene symbols map to multiple Ensembl genes")

  top <- res %>%
    filter(status != "NS", !symbol %in% cfg$highlight_genes) %>%
    group_by(status) %>%
    arrange(padj, desc(abs(log2FoldChange)), .by_group = TRUE) %>%
    slice_head(n = cfg$volcano_num_labels) %>%
    ungroup()

  # labels for the most significant genes and, in a larger bold font, the genes of interest; drawn in
  # a single layer so that the two sets of labels repel each other
  labels <- bind_rows(top %>% mutate(size = 2.1, fontface = "plain"),
                      highlight %>% mutate(size = 3, fontface = "bold"))

  n <- table(factor(res$status, levels = c("Up", "Down", "NS")))
  legend_labels <- c(Up = sprintf("Up-regulated (%s)", format(n[["Up"]], big.mark = ",")),
                     Down = sprintf("Down-regulated (%s)", format(n[["Down"]], big.mark = ",")),
                     NS = "Not significant")

  # fold changes beyond the x-axis limit are drawn at the limit as triangles
  xcap <- cfg$volcano_max_abs_log2fc
  cap_x <- function(df) mutate(df, x = pmax(pmin(log2FoldChange, xcap), -xcap), capped = abs(log2FoldChange) > xcap)
  res <- cap_x(res)
  highlight <- cap_x(highlight)
  labels <- cap_x(labels)

  ggplot(res, aes(x = x, y = log10padj, colour = status)) +
    geom_vline(xintercept = c(-1, 1) * cfg$min_abs_log2fc, linewidth = 0.25, linetype = "dashed", colour = "#9a9993") +
    geom_hline(yintercept = -log10(cfg$max_padj), linewidth = 0.25, linetype = "dashed", colour = "#9a9993") +
    geom_point(data = filter(res, status == "NS", !capped), size = 0.4, alpha = 0.5, stroke = 0) +
    geom_point(data = filter(res, status != "NS", !capped), size = 0.6, alpha = 0.6, stroke = 0) +
    geom_point(data = filter(res, capped), shape = 17, size = 1.2, alpha = 0.8, stroke = 0, show.legend = FALSE) +
    geom_point(data = highlight, aes(fill = status, shape = capped), size = 1.8, stroke = 0.5, colour = INK,
               show.legend = FALSE) +
    geom_text_repel(data = labels, aes(label = label, size = size, fontface = fontface), colour = INK,
                    bg.colour = "white", bg.r = 0.12, seed = 1, min.segment.length = 0, segment.size = 0.25,
                    segment.colour = INK_MUTED, max.overlaps = Inf, box.padding = 0.45, force = 2,
                    max.time = 2, max.iter = 50000) +
    scale_size_identity() +
    scale_shape_manual(values = c("FALSE" = 21, "TRUE" = 24)) +
    scale_colour_manual(values = COLORS, labels = legend_labels, breaks = c("Up", "Down", "NS"), name = NULL) +
    scale_fill_manual(values = COLORS) +
    scale_x_continuous(limits = c(-xcap, xcap)) +
    guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
    labs(x = bquote(log[2] ~ "fold change (" * .(KNOCKOUTS[[ko]]) * " / WT)"),
         y = expression(-log[10] ~ "adjusted" ~ italic(P))) +
    theme_fig() +
    theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
}

#
# Panel C: Reactome over-representation analysis of up- and down-regulated genes
#
load_reactome <- function() {
  term2gene <- read.gmt(cfg$reactome_gmt)

  # MSigDB set name -> Reactome stable id -> Reactome display name
  meta <- jsonlite::read_json(cfg$reactome_json)
  ids <- tibble(term = names(meta), id = map_chr(meta, "exactSource"))

  names <- read_tsv(cfg$reactome_names, col_names = c("id", "name", "species"), show_col_types = FALSE)

  term_names <- ids %>%
    left_join(names, by = "id")

  missing <- term_names %>% filter(is.na(name))
  if (nrow(missing) > 0) {
    message(sprintf("%d Reactome ids missing from %s; using MSigDB names for them", nrow(missing), cfg$reactome_names))
  }

  term_names <- term_names %>%
    mutate(name = coalesce(name, str_to_sentence(str_replace_all(str_remove(term, "^REACTOME_"), "_", " "))))

  list(term2gene = term2gene, term2name = select(term_names, term, name))
}

run_enrichment <- function(res, reactome) {
  universe <- unique(na.omit(res$symbol))

  map_dfr(c("Up", "Down"), function(dir) {
    genes <- unique(na.omit(res$symbol[res$status == dir]))

    enricher(genes, universe = universe, TERM2GENE = reactome$term2gene, TERM2NAME = reactome$term2name,
             pvalueCutoff = 1, qvalueCutoff = 1,
             minGSSize = cfg$enrichment_min_size, maxGSSize = cfg$enrichment_max_size) %>%
      as.data.frame() %>%
      mutate(direction = dir)
  }) %>%
    as_tibble()
}

plot_enrichment <- function(enr, ko) {
  top <- enr %>%
    group_by(direction) %>%
    arrange(p.adjust, .by_group = TRUE) %>%
    slice_head(n = cfg$enrichment_num_terms) %>%
    ungroup() %>%
    mutate(score = ifelse(direction == "Up", 1, -1) * -log10(p.adjust),
           direction = factor(direction, levels = c("Up", "Down"),
                              labels = c(sprintf("Up-regulated in %s", KNOCKOUTS[[ko]]),
                                         sprintf("Down-regulated in %s", KNOCKOUTS[[ko]]))),
           # a pathway can be enriched among both the up- and down-regulated genes
           key = paste(direction, ID),
           term = factor(key, levels = rev(key)),
           fill = ifelse(score > 0, "Up", "Down"))

  term_labels <- setNames(str_wrap(top$Description, 85), top$key)
  xmax <- max(abs(top$score)) * 1.15

  ggplot(top, aes(x = score, y = term, fill = fill)) +
    geom_col(width = 0.7) +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = INK_MUTED) +
    geom_vline(xintercept = c(-1, 1) * -log10(0.05), linewidth = 0.25, linetype = "dashed", colour = "#9a9993") +
    geom_text(aes(label = Count, hjust = ifelse(fill == "Up", -0.25, 1.25)), size = 2.2, colour = INK) +
    facet_wrap(~ direction, ncol = 1, scales = "free_y") +
    scale_fill_manual(values = COLORS, guide = "none") +
    scale_y_discrete(labels = term_labels) +
    scale_x_continuous(limits = c(-xmax, xmax), labels = abs) +
    labs(x = expression(-log[10] ~ "adjusted" ~ italic(P)), y = NULL) +
    theme_fig() +
    theme(strip.text = element_text(hjust = 0), axis.line.y = element_blank(),
          axis.ticks.y = element_blank(), axis.text.y = element_text(size = 6.5, lineheight = 0.85))
}

#
# main
#
expr <- load_expression(cfg$rnaseq_dir)
reactome <- load_reactome()

for (ko in names(KNOCKOUTS)) {
  for (nutrient in names(NUTRIENTS)) {
    message(sprintf("%s (%s)...", KNOCKOUTS[[ko]], NUTRIENTS[[nutrient]]))

    res <- load_contrast(cfg$rnaseq_dir, ko, nutrient)
    enr <- run_enrichment(res, reactome)

    top_row <- (plot_heatmap(res, expr$expr, expr$mdata, ko, nutrient) | plot_volcano(res, ko)) +
      plot_layout(widths = c(1, 1.5))

    # the enrichment panel is not aligned with the top row, whose plot areas would otherwise be pushed
    # right by the long pathway names
    fig <- top_row / free(plot_enrichment(enr, ko)) +
      plot_layout(heights = c(1, 1.3)) +
      plot_annotation(tag_levels = "A",
                      title = sprintf("%s vs. WT (%s)", KNOCKOUTS[[ko]], NUTRIENTS[[nutrient]]),
                      theme = theme(plot.title = element_text(face = "bold", size = 10))) &
      theme(plot.tag = element_text(face = "bold", size = 11))

    prefix <- file.path(cfg$output_dir, sprintf("%s_%s", tolower(str_remove(KNOCKOUTS[[ko]], "Δ")),
                                                 str_replace(NUTRIENTS[[nutrient]], " ", "-")))

    ggsave(paste0(prefix, ".pdf"), fig, width = 7.2, height = 9.5, device = cairo_pdf)
    ggsave(paste0(prefix, ".png"), fig, width = 7.2, height = 9.5, dpi = 300, bg = "white")

    write.xlsx(list("DE genes" = res %>% filter(status != "NS") %>% arrange(status, padj) %>%
                      select(ensgene, symbol, status, baseMean, log2FoldChange, lfcSE, pvalue, padj),
                    "Reactome (up)" = enr %>% filter(direction == "Up") %>% arrange(p.adjust),
                    "Reactome (down)" = enr %>% filter(direction == "Down") %>% arrange(p.adjust)),
               paste0(prefix, ".xlsx"))
  }
}

writeLines(capture.output(sessionInfo()), file.path(cfg$output_dir, "session_info.txt"))
