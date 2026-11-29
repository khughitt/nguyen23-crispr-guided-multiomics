report_table <- function(data, p_columns, caption = NULL) {
  align <- setNames(ifelse(vapply(data, is.numeric, logical(1)), "r", "l"), names(data))
  data[p_columns] <- lapply(data[p_columns], function(column) {
    vapply(column, format.pval, "", digits = 3, eps = 0)
  })

  if (knitr::is_latex_output()) {
    # Let long identifiers and annotations wrap without squeezing numeric columns.
    widths <- c(UniProt = "0.9in", `Site annotation` = "1.8in", Experiment = "1.7in")
    wrapped <- intersect(names(widths), names(data))
    align[wrapped] <- paste0(">{\\raggedright\\arraybackslash}p{", widths[wrapped], "}")
    return(knitr::kable(data, format = "latex", align = align, caption = caption,
                        longtable = TRUE, booktabs = TRUE, linesep = "",
                        midrule = "\\midrule\n\\endhead"))
  }

  knitr::kable(data, align = align, caption = caption)
}

preview_transcriptome <- function(data) {
  data %>%
    transmute(`Ensembl ID` = ensgene, Gene = symbol, `log2 FC` = signif(log2FoldChange, 3),
              `Adj. P` = padj) %>%
    report_table("Adj. P")
}

preview_phosphosites <- function(data) {
  data %>%
    transmute(Gene = symbol, UniProt = uniprot, `Site annotation` = mod_proteins,
              `log2 ratio` = signif(log2ratio, 3), `Adj. P` = padj) %>%
    report_table("Adj. P")
}

preview_overlap <- function(data) {
  data %>%
    transmute(Gene = symbol, UniProt = uniprot, `Phospho log2 ratio` = signif(log2ratio, 3),
              `Phospho adj. P` = padj, `RNA adj. P` = tx_padj) %>%
    report_table(c("Phospho adj. P", "RNA adj. P"))
}

preview_common_genes <- function(data) {
  data %>%
    select(`Ensembl ID` = ensgene, Gene = symbol, RPTOR = padj_rap, RICTOR = padj_ric,
           MEAK7 = padj_meak7, `Max adj. P` = padj_max_all) %>%
    report_table(c("RPTOR", "RICTOR", "MEAK7", "Max adj. P"))
}

preview_common_sites <- function(data) {
  data %>%
    select(Gene = symbol, UniProt = uniprot, `Site annotation` = mod_proteins,
           RPTOR = rap_padj, RICTOR = ric_padj, MEAK7 = meak7_padj, `Max adj. P` = padj_max_all) %>%
    report_table(c("RPTOR", "RICTOR", "MEAK7", "Max adj. P"))
}
