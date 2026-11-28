# Runs the nguyen23 analyses in pipeline order. Each stage reads its own config/config.yml (copy
# the stage's config/config.example.yml); `phospho` and `pubmed` set their inputs in the report or
# notebook itself. See README.md ("Running the analyses").

set shell := ["bash", "-euo", "pipefail", "-c"]

# pass recipe arguments to the shell as "$@", so arguments containing spaces stay whole
set positional-arguments

# conda environments for the Snakemake pipelines, created by `just setup`
envs := justfile_directory() / ".envs"

# number of parallel Snakemake jobs
jobs := env_var_or_default("JOBS", "4")

# snakemake in a pipeline's environment; SNAKEMAKE_CONDA_PREFIX is unset because Snakemake 7
# otherwise demands --use-conda
snakemake := "env -u SNAKEMAKE_CONDA_PREFIX snakemake"

# list the recipes
default:
    @just --list --unsorted

# create the pinned conda environments for tx/data-prep and tx/downstream (needs micromamba)
setup:
    micromamba create -y -p "{{envs}}/data-prep" -f tx/data-prep/env/env.yml
    micromamba create -y -p "{{envs}}/downstream" -f tx/downstream/env/env.yml

# run every stage in pipeline order
all: data-prep downstream phospho pubmed summary figures

# 1. trim and align the RNA-seq reads, with QA (tx/data-prep)
data-prep *args:
    cd tx/data-prep && PATH="{{envs}}/data-prep/bin:$PATH" {{snakemake}} -j {{jobs}} "$@"

# 2. count reads, differential expression and GSEA (tx/downstream)
downstream *args:
    cd tx/downstream && PATH="{{envs}}/downstream/bin:$PATH" {{snakemake}} -j {{jobs}} "$@"

# 3. phosphoproteomics GSEA report (phospho/output/)
phospho:
    cd phospho && Rscript -e 'rmarkdown::render("phosphoproteomics.Rmd", "pdf_document", output_dir = "output")'

# 4. PubMed mTOR/Hippo co-occurrence notebook (pubmed/output/)
pubmed:
    cd pubmed && jupyter nbconvert --to notebook --execute --output-dir output pubmed-hippo-mtor-co-occurrence.ipynb

# 5. summary reports (summary.pdf, summary-pubmed-{mtor,hippo}.pdf)
summary:
    cd summary && Rscript render.R

# 6. knockout vs. WT figures (tx/figures)
figures:
    cd tx/figures && Rscript ko_vs_wt_figures.R config/config.yml
