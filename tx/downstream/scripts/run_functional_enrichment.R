#
# functional enrichment analysis
#
library(tidyverse)
library(GSEABase)
library(clusterProfiler)
library(openxlsx)

cfg <- snakemake@config$functional_enrichment

# load MSigDB gene sets
gene_sets <- geneIds(getGmt(cfg$gmt))

gene_sets <- stack(gene_sets) %>%
  select(term = ind, gene = values)

# load deseq2 results
deseq2_res <- read_tsv(snakemake@input[[1]], col_types = cols())

# genes which could not be mapped to symbols, or which have no fold change estimate (all-zero
# counts), cannot be ranked
deseq2_res <- deseq2_res %>%
  filter(!is.na(symbol) & !is.na(log2FoldChange))

# collapse multiple entries mapping to the same gene symbol (mostly non-coding RNA genes such as
# SNORDs and Y_RNA) by keeping the most highly expressed one; averaging would mix well-measured
# fold changes with near-zero shrunken estimates from barely expressed duplicates
deseq2_res <- deseq2_res %>%
  group_by(symbol) %>%
  slice_max(baseMean, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(-log2FoldChange)

# GSEA
gene_scores <- setNames(deseq2_res$log2FoldChange, deseq2_res$symbol)

set.seed(cfg$random_seed)

gsea_res <- GSEA(gene_scores,
                 TERM2GENE = gene_sets,
                 seed = TRUE,
                 pvalueCutoff = cfg$min_padj,
                 nPermSimple = cfg$nperm)

gsea_res_df <- gsea_res@result %>%
  arrange(p.adjust)

# save result as .tsv
write_tsv(gsea_res_df, snakemake@output[[1]])

# create a combined xlsx file with results
tbls = list("GSEA" = gsea_res_df)
write.xlsx(tbls, file = snakemake@output[[2]])

# generate plot of significant results (dotplot() fails on an empty result, so state that there
# were none instead)
if (nrow(gsea_res@result) > 0) {
  dotplot(gsea_res) +
    ggplot2::xlim(0, 0.8)
} else {
  ggplot() +
    annotate("text", x = 0, y = 0,
             label = sprintf("No gene sets with adjusted P < %s", cfg$min_padj)) +
    theme_void()
}

ggsave(snakemake@output[[3]], width = 1080, height = 800, units = "px", dpi = 192)
