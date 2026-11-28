#!/usr/bin/env Rscript
#
# Renders the summary reports to PDF in the output directory named in config/config.yml:
#
# - summary.pdf (README.Rmd)
# - summary-pubmed-mtor.pdf and summary-pubmed-hippo.pdf (README-pubmed.Rmd, one per literature
#   target)
#
# usage (from this directory): Rscript render.R
#
cfg <- yaml::read_yaml("config/config.yml")

dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)

render_pdf <- function(input, output_file, params = list()) {
  # each report gets its own intermediates directory and environment, so the three renders cannot
  # read each other's intermediate files or objects
  intermediates_dir <- tempfile("render-")
  dir.create(intermediates_dir)

  rmarkdown::render(input, "pdf_document", output_file = output_file,
                    output_dir = cfg$output_dir, intermediates_dir = intermediates_dir,
                    params = params, envir = new.env())
}

render_pdf("README.Rmd", "summary.pdf")

for (target in c("mtor", "hippo")) {
  render_pdf("README-pubmed.Rmd", sprintf("summary-pubmed-%s.pdf", target),
             params = list(pubmed_target = target))
}
