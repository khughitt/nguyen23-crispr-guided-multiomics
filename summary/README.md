# CRISPR-guided multiomics unveils direct mTOR inhibition of Hippo signaling through CDCP1: RNA-Seq / Phosphoproteomics Analysis Summary

This directory contains two versions of an RMarkdown document used to summarize the transcriptomics
and phosphoproteomics analysis results:

- `README.Rmd` - main file
- `README-pubmed.Rmd` - modified version of main .Rmd including PubMed literature analysis & volcano
  plots.

Run `just setup` and then `just summary` from the repository root to render all three PDFs
with the locked R, Pandoc, and Tectonic environment.

`README-pubmed.Rmd` takes the literature target as a render parameter (`mtor`, the default, or
`hippo`):

```r
rmarkdown::render("README-pubmed.Rmd", "pdf_document", params = list(pubmed_target = "hippo"),
                  output_file = "summary-pubmed-hippo.pdf")
```

Both reports read `config/config.yml` (see `config/config.example.yml`) relative to this directory.
