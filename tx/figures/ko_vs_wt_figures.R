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
# Inputs are the outputs of the tx/downstream pipeline (raw counts + DESeq2 results). Gene symbols
# are re-annotated from the Ensembl gene ids (org.Hs.eg.db), since the symbols in the DESeq2 tables
# predate current HGNC names (e.g. TMEM173 -> STING1) and would not match current gene sets.
#
# usage: Rscript ko_vs_wt_figures.R [config/config.yml]
#
suppressPackageStartupMessages({
  library(tidyverse)
  library(DESeq2)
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
# Heatmap display uses variance-stabilised counts. The replicate index is not adjusted for: the
# libraries are same-day technical replicates of one clone per genotype, so it is not a batch.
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

  dds <- DESeqDataSetFromMatrix(counts, mdata, design = ~ condition)
  expr <- assay(vst(dds, blind = FALSE))

  list(expr = expr, mdata = mdata)
}

#
# current gene symbols for each Ensembl gene id; ids mapping to several symbols keep the first
#
load_current_symbols <- function() {
  db <- org.Hs.eg.db::org.Hs.eg.db

  AnnotationDbi::select(db, keys = AnnotationDbi::keys(db, keytype = "ENSEMBL"), keytype = "ENSEMBL",
                        columns = "SYMBOL") %>%
    filter(!is.na(SYMBOL)) %>%
    distinct(ENSEMBL, .keep_all = TRUE) %>%
    select(ensgene = ENSEMBL, symbol_current = SYMBOL)
}

#
# DESeq2 results for one knockout vs. WT contrast, with each gene's DE status
#
load_contrast <- function(rnaseq_dir, ko, nutrient, current_symbols) {
  infile <- file.path(rnaseq_dir, "deseq2", sprintf("condition_%s_%s_vs_%s_%s.tsv", ko, nutrient, WT, nutrient))

  # "symbol_deseq2" is the symbol in the DESeq2 table; "symbol" is the current symbol where the
  # Ensembl id has a current NCBI gene record (mostly protein-coding genes), and the DESeq2-table
  # symbol otherwise (mostly lncRNAs and pseudogenes, which are rarely in pathway gene sets)
  res <- read_tsv(infile, show_col_types = FALSE) %>%
    rename(symbol_deseq2 = symbol) %>%
    left_join(current_symbols, by = "ensgene") %>%
    mutate(symbol = coalesce(symbol_current, symbol_deseq2)) %>%
    relocate(symbol, .after = ensgene)

  # check the genes of interest before dropping untested genes, so that a gene of interest that was
  # not tested is reported as such
  highlight <- res %>% filter(symbol %in% cfg$highlight_genes)

  missing <- setdiff(cfg$highlight_genes, highlight$symbol)
  if (length(missing) > 0) stop(sprintf("%s: highlight genes not found: %s", infile, paste(missing, collapse = ", ")))
  if (anyDuplicated(highlight$symbol)) stop(sprintf("%s: highlight genes map to several Ensembl genes", infile))
  if (any(is.na(highlight$padj))) {
    stop(sprintf("%s: highlight genes not tested (NA padj): %s", infile,
                 paste(highlight$symbol[is.na(highlight$padj)], collapse = ", ")))
  }

  res <- res %>%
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

  # one sample per group and replicate
  stopifnot(!anyDuplicated(select(samples, group, batch)))

  degs <- res %>%
    filter(status != "NS") %>%
    mutate(direction = factor(status, levels = c("Up", "Down")))

  if (nrow(degs) == 0) stop(sprintf("no DE genes for %s (%s)", KNOCKOUTS[[ko]], NUTRIENTS[[nutrient]]))

  mat <- expr[degs$ensgene, samples$sample]
  zscores <- t(scale(t(mat)))

  # order genes by hierarchical clustering within each direction
  row_order <- unlist(lapply(levels(degs$direction), function(dir) {
    ind <- which(degs$direction == dir)
    if (length(ind) < 2) return(ind)
    ind[hclust(dist(zscores[ind, ]), method = "ward.D2")$order]
  }))

  n_dir <- table(degs$direction)
  dir_labels <- setNames(sprintf("%s (n = %s)", names(n_dir), scales::comma(as.vector(n_dir))),
                         names(n_dir))

  df <- as.data.frame(zscores) %>%
    mutate(gene = factor(rownames(zscores), levels = rev(rownames(zscores)[row_order])),
           direction = degs$direction) %>%
    pivot_longer(-c(gene, direction), names_to = "sample", values_to = "z") %>%
    left_join(samples %>% select(sample, group, batch), by = "sample")

  # only the DE genes of interest are labelled, to the right of the knockout columns; the hundreds
  # to thousands of other rows cannot be. max.overlaps = Inf: at the default (10), ggrepel silently
  # dropped the CDCP1 label from a crowded cluster (ΔRPTOR, nutrient-fed)
  row_labels <- degs %>%
    filter(symbol %in% cfg$highlight_genes) %>%
    transmute(gene = factor(ensgene, levels = levels(df$gene)), direction, label,
              group = factor(KNOCKOUTS[[ko]], levels = levels(samples$group)))
  ncols <- n_distinct(samples$batch)

  ggplot(df, aes(x = batch, y = gene, fill = z)) +
    geom_raster() +
    facet_grid(direction ~ group, scales = "free", space = "free", switch = "y",
               labeller = labeller(direction = dir_labels)) +
    scale_fill_gradient2(low = COLORS[["Down"]], mid = "#f0efec", high = COLORS[["Up"]], midpoint = 0,
                         limits = c(-2, 2), oob = scales::squish, name = "Row\nz-score") +
    scale_x_discrete(position = "top", expand = c(0, 0)) +
    geom_text_repel(data = row_labels, aes(x = ncols + 0.5, y = gene, label = label), inherit.aes = FALSE,
                    size = 2.1, fontface = "bold", colour = INK, hjust = 0, direction = "y",
                    xlim = c(ncols + 1.1, ncols + 3), min.segment.length = 0, segment.size = 0.25,
                    segment.colour = INK_MUTED, box.padding = 0.1, max.overlaps = Inf, seed = 1) +
    scale_y_discrete(expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    labs(x = NULL, y = NULL) +
    theme_fig() +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line = element_blank(),
          axis.ticks.x = element_blank(), strip.placement = "outside",
          strip.text.y.left = element_text(angle = 90), panel.spacing = unit(1.5, "pt"),
          legend.key.width = unit(6, "pt"), legend.key.height = unit(14, "pt"),
          # room for the gene labels to the right of the knockout columns
          legend.box.spacing = unit(46, "pt"))
}

#
# Panel B: volcano plot
#
plot_volcano <- function(res, ko) {
  highlight <- res %>% filter(symbol %in% cfg$highlight_genes)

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
  legend_labels <- c(Up = sprintf("Up-regulated (%s)", scales::comma(n[["Up"]])),
                     Down = sprintf("Down-regulated (%s)", scales::comma(n[["Down"]])),
                     NS = "Not significant")

  # fold changes and -log10 adjusted P values beyond the axis limits are drawn at the limits as
  # triangles, so that a few extreme genes do not compress the rest of the plot
  xcap <- cfg$volcano_max_abs_log2fc
  ycap <- cfg$volcano_max_log10padj
  if (!is.numeric(ycap)) stop("config: volcano_max_log10padj must be a number")
  cap <- function(df) {
    mutate(df, x = pmax(pmin(log2FoldChange, xcap), -xcap), y = pmin(log10padj, ycap),
           capped = abs(log2FoldChange) > xcap | log10padj > ycap)
  }
  res <- cap(res)
  highlight <- cap(highlight)
  labels <- cap(labels)

  ggplot(res, aes(x = x, y = y, colour = status)) +
    geom_vline(xintercept = c(-1, 1) * cfg$min_abs_log2fc, linewidth = 0.25, linetype = "dashed", colour = "#9a9993") +
    geom_hline(yintercept = -log10(cfg$max_padj), linewidth = 0.25, linetype = "dashed", colour = "#9a9993") +
    geom_point(data = filter(res, status == "NS", !capped), size = 0.4, alpha = 0.5, stroke = 0) +
    geom_point(data = filter(res, status != "NS", !capped), size = 0.6, alpha = 0.6, stroke = 0) +
    geom_point(data = filter(res, capped), shape = 17, size = 1.2, alpha = 0.8, stroke = 0, show.legend = FALSE) +
    geom_point(data = highlight, aes(fill = status, shape = capped), size = 1.8, stroke = 0.5, colour = INK,
               show.legend = FALSE) +
    geom_text_repel(data = labels, aes(label = label, size = size, fontface = fontface), colour = INK,
                    bg.colour = "white", bg.r = 0.12, seed = 1, min.segment.length = 0, segment.size = 0.25,
                    segment.colour = INK_MUTED, max.overlaps = Inf, box.padding = 0.5, force = 1, force_pull = 0.3,
                    max.time = 60, max.iter = 1e5) +
    scale_size_identity() +
    scale_shape_manual(values = c("FALSE" = 21, "TRUE" = 24)) +
    scale_colour_manual(values = COLORS, labels = legend_labels, breaks = c("Up", "Down", "NS"), name = NULL) +
    scale_fill_manual(values = COLORS) +
    scale_x_continuous(limits = c(-xcap, xcap)) +
    # extra room below y = 0 so labels of genes near the origin can spread out
    scale_y_continuous(expand = expansion(mult = c(0.1, 0.04))) +
    guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
    labs(x = bquote(log[2] ~ "fold change (" * .(KNOCKOUTS[[ko]]) * " / WT)"),
         y = expression(-log[10] ~ "adjusted" ~ italic(P))) +
    theme_fig() +
    theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.text = element_text(size = 6.5),
          legend.key.width = unit(6, "pt"),
          legend.key.spacing.x = unit(6, "pt"))
}

#
# Panel C: Reactome over-representation analysis of up- and down-regulated genes
#
load_reactome <- function() {
  # Reactome GMT: one pathway per line ("<name>\t<stable id>\t<gene>\t<gene>...")
  fields <- str_split(read_lines(cfg$reactome_gmt), "\t")

  term2name <- tibble(term = map_chr(fields, 2), name = map_chr(fields, 1))
  term2gene <- tibble(term = map_chr(fields, 2), gene = map(fields, ~ .x[-(1:2)])) %>%
    unnest(gene)

  stopifnot(!anyDuplicated(term2name$term))

  list(term2gene = term2gene, term2name = term2name)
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
  # only significant pathways are shown; a direction without any gets a placeholder row
  top <- enr %>%
    filter(p.adjust < cfg$enrichment_max_padj) %>%
    group_by(direction) %>%
    arrange(p.adjust, .by_group = TRUE) %>%
    slice_head(n = cfg$enrichment_num_terms) %>%
    ungroup() %>%
    select(direction, ID, Description, p.adjust, Count)

  none <- tibble(direction = setdiff(c("Up", "Down"), top$direction)) %>%
    mutate(ID = "none", Description = sprintf("(no pathways with adjusted P < %s)", cfg$enrichment_max_padj),
           p.adjust = NA_real_, Count = NA_integer_)

  top <- bind_rows(top, none) %>%
    mutate(score = ifelse(direction == "Up", 1, -1) * -log10(p.adjust),
           fill = direction,
           direction = factor(direction, levels = c("Up", "Down"),
                              labels = c("Up-regulated", "Down-regulated"))) %>%
    arrange(direction) %>%
    # a pathway can be enriched among both the up- and down-regulated genes
    mutate(key = paste(direction, ID),
           term = factor(key, levels = rev(key)))

  term_labels <- setNames(str_wrap(top$Description, 85), top$key)
  xmax <- max(c(abs(top$score), -log10(cfg$enrichment_max_padj)), na.rm = TRUE) * 1.15

  ggplot(top, aes(x = score, y = term, fill = fill)) +
    geom_col(width = 0.7, na.rm = TRUE) +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = INK_MUTED) +
    geom_vline(xintercept = c(-1, 1) * -log10(cfg$enrichment_max_padj), linewidth = 0.25, linetype = "dashed",
               colour = "#9a9993") +
    geom_text(aes(label = Count, hjust = ifelse(fill == "Up", -0.25, 1.25)), size = 2.2, colour = INK, na.rm = TRUE) +
    facet_grid(direction ~ ., scales = "free_y", space = "free_y") +
    scale_fill_manual(values = COLORS, guide = "none") +
    scale_y_discrete(labels = term_labels) +
    scale_x_continuous(limits = c(-xmax, xmax), labels = abs) +
    labs(x = expression(-log[10] ~ "adjusted" ~ italic(P)), y = NULL) +
    theme_fig() +
    theme(strip.text.y = element_text(angle = 0, hjust = 0), axis.line.y = element_blank(),
          axis.ticks.y = element_blank(), axis.text.y = element_text(size = 6.5, lineheight = 0.85))
}

#
# main
#
expr <- load_expression(cfg$rnaseq_dir)
reactome <- load_reactome()
current_symbols <- load_current_symbols()

for (ko in names(KNOCKOUTS)) {
  for (nutrient in names(NUTRIENTS)) {
    message(sprintf("%s (%s)...", KNOCKOUTS[[ko]], NUTRIENTS[[nutrient]]))

    res <- load_contrast(cfg$rnaseq_dir, ko, nutrient, current_symbols)

    message(sprintf("  %d of %d tested genes have no current symbol; %d of those have no symbol at all",
                    sum(is.na(res$symbol_current)), nrow(res), sum(is.na(res$symbol))))
    enr <- run_enrichment(res, reactome)

    top_row <- (plot_heatmap(res, expr$expr, expr$mdata, ko, nutrient) | plot_volcano(res, ko)) +
      plot_layout(widths = c(1, 1.5))

    # the enrichment panel is not aligned with the top row, whose plot areas would otherwise be pushed
    # right by the long pathway names
    fig <- top_row / free(plot_enrichment(enr, ko)) +
      plot_layout(heights = c(1, 1.3)) +
      plot_annotation(tag_levels = "A",
                      title = sprintf("%s vs. WT (vector control), %s", KNOCKOUTS[[ko]], NUTRIENTS[[nutrient]]),
                      theme = theme(plot.title = element_text(face = "bold", size = 10))) &
      theme(plot.tag = element_text(face = "bold", size = 11))

    prefix <- file.path(cfg$output_dir, sprintf("%s_%s", tolower(str_remove(KNOCKOUTS[[ko]], "Δ")),
                                                 str_replace(NUTRIENTS[[nutrient]], " ", "-")))

    ggsave(paste0(prefix, ".pdf"), fig, width = 7.2, height = 9.5, device = cairo_pdf)
    ggsave(paste0(prefix, ".png"), fig, width = 7.2, height = 9.5, dpi = 300, bg = "white")

    write.xlsx(list("DE genes" = res %>% filter(status != "NS") %>% arrange(status, padj) %>%
                      select(ensgene, symbol, symbol_deseq2, symbol_current, status, baseMean, log2FoldChange, lfcSE, pvalue, padj),
                    "Reactome (up)" = enr %>% filter(direction == "Up") %>% arrange(p.adjust),
                    "Reactome (down)" = enr %>% filter(direction == "Down") %>% arrange(p.adjust)),
               paste0(prefix, ".xlsx"))
  }
}

writeLines(capture.output(sessionInfo()), file.path(cfg$output_dir, "session_info.txt"))
