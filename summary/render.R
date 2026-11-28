#!/usr/bin/env Rscript
#
# Renders the summary reports to PDF in the output directory named in config/config.yml:
#
# - summary.pdf (README.Rmd)
# - summary-pubmed-mtor.pdf and summary-pubmed-hippo.pdf (README-pubmed.Rmd, one per literature
#   target)
#
# usage from the repository root: just summary, or just summary-pubmed mtor
#
targets <- commandArgs(trailingOnly = TRUE)
if (length(targets) > 1L || any(!targets %in% c("mtor", "hippo"))) {
  stop("Choose 'mtor' or 'hippo' for the literature summary.")
}

tex_bundle <- Sys.getenv("MTORC3_TEX_BUNDLE")
if (!nzchar(tex_bundle)) {
  stop("Missing TeX bundle. Run 'just summary' from the repository root.")
}
options(tinytex.engine_args = c("--bundle", tex_bundle))

cfg <- yaml::read_yaml("config/config.yml")

dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)

render_pdf <- function(input, output_file, params = list()) {
  # each report gets its own intermediates directory and environment, so the three renders cannot
  # read each other's intermediate files or objects
  intermediates_dir <- tempfile("render-")
  dir.create(intermediates_dir)

  rmarkdown::render(input, "pdf_document", output_file = output_file,
                    output_options = list(latex_engine = "tectonic"),
                    output_dir = cfg$output_dir, intermediates_dir = intermediates_dir,
                    params = params, envir = new.env())
}

if (length(targets) == 0L) {
  render_pdf("README.Rmd", "summary.pdf")
  targets <- c("mtor", "hippo")
}

for (target in targets) {
  render_pdf("README-pubmed.Rmd", sprintf("summary-pubmed-%s.pdf", target),
             params = list(pubmed_target = target))
}
