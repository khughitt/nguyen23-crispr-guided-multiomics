# Runs the nguyen23 analyses in pipeline order. Each stage reads its own config/config.yml (copy
# the stage's config/config.example.yml); `phospho` and `pubmed` set their inputs in the report or
# notebook itself. See README.md ("Running the analyses").

set shell := ["bash", "-euo", "pipefail", "-c"]

# pass recipe arguments to the shell as "$@", so arguments containing spaces stay whole
set positional-arguments

# one locked environment per stage, created by `just setup`
envs := justfile_directory() / ".envs" / "linux-64"
figure_library := envs / "figures" / "lib" / "R" / "locked-sources"

# number of parallel Snakemake jobs
jobs := env_var_or_default("JOBS", "4")

# Keep host R and Python libraries out of the analysis environments.
run := "env -u R_HOME -u R_LIBS -u RSTUDIO_PANDOC -u PYTHONHOME -u PYTHONPATH R_LIBS_SITE=NULL R_LIBS_USER=NULL R_ENVIRON_USER=/dev/null R_PROFILE_USER=/dev/null PYTHONNOUSERSITE=1 micromamba run -p"

pdf_env := 'TECTONIC_CACHE_DIR="' + envs + '/tectonic-cache" MTORC3_TEX_BUNDLE=https://data1b.fullyjustified.net/tlextras-2022.0r0.tar'

# list the recipes
default:
    @just --list --unsorted

# create the six environments from their explicit Linux x86-64 locks
setup:
    micromamba create -y -p "{{envs}}/data-prep" -f tx/data-prep/env/conda-linux-64.lock
    micromamba create -y -p "{{envs}}/downstream" -f tx/downstream/env/conda-linux-64.lock
    micromamba create -y -p "{{envs}}/phospho" -f phospho/env/conda-linux-64.lock
    micromamba create -y -p "{{envs}}/pubmed" -f pubmed/env/conda-linux-64.lock
    micromamba create -y -p "{{envs}}/summary" -f summary/env/conda-linux-64.lock
    micromamba create -y -p "{{envs}}/figures" -f tx/figures/env/conda-linux-64.lock
    just _install-figure-sources

# The exact enrichment and annotation releases used for the figures are missing from Bioconda.
_install-figure-sources:
    #!/usr/bin/env bash
    set -euo pipefail
    prefix="{{envs}}/figures"
    library="{{figure_library}}"
    mkdir -p "$library"
    tmp=$(mktemp -d "$prefix/.r-sources.XXXXXX")
    trap 'rm -rf "$tmp"' EXIT
    while read -r sha url; do
        archive="$tmp/${url##*/}"
        curl --fail --location --silent --show-error --max-time 300 -o "$archive" "$url"
        printf '%s  %s\n' "$sha" "$archive" | sha256sum --check
        {{run}} "$prefix" env R_LIBS="$library" R_MAKEVARS_USER=/dev/null MAKEFLAGS=-j1 \
            "$prefix/bin/R" CMD INSTALL --library="$library" "$archive"
    done < tx/figures/env/r-sources.lock

# run every stage in pipeline order
all: data-prep downstream phospho pubmed summary figures

# 1. trim and align the RNA-seq reads, with QA (tx/data-prep)
data-prep *args:
    cd tx/data-prep && env -u SNAKEMAKE_CONDA_PREFIX {{run}} "{{envs}}/data-prep" "{{envs}}/data-prep/bin/snakemake" -j {{jobs}} "$@"

# 2. count reads, differential expression and GSEA (tx/downstream)
downstream *args:
    cd tx/downstream && env -u SNAKEMAKE_CONDA_PREFIX {{run}} "{{envs}}/downstream" "{{envs}}/downstream/bin/snakemake" -j {{jobs}} "$@"

# 3. phosphoproteomics GSEA report (phospho/output/)
phospho:
    cd phospho && {{pdf_env}} {{run}} "{{envs}}/phospho" "{{envs}}/phospho/bin/Rscript" -e 'options(tinytex.engine_args = c("--bundle", Sys.getenv("MTORC3_TEX_BUNDLE")))' -e 'rmarkdown::render("phosphoproteomics.Rmd", "pdf_document", output_options = list(latex_engine = "tectonic"), output_dir = "output")'

# 4. PubMed mTOR/Hippo co-occurrence notebook (pubmed/output/<corpus>/; 2022 or 2026-03-17)
pubmed corpus="2022":
    cd pubmed && PUBMED_CORPUS="{{corpus}}" JUPYTER_PATH="{{envs}}/pubmed/share/jupyter" {{run}} "{{envs}}/pubmed" "{{envs}}/pubmed/bin/python" -m nbconvert --to notebook --execute --ExecutePreprocessor.kernel_name=python3 --output-dir "output/{{corpus}}" pubmed-hippo-mtor-co-occurrence.ipynb

# human gene x article table from the PubTator3 2026-03-17 snapshot (pubmed/pubtator3/)
pubtator3:
    cd pubmed/pubtator3 && {{run}} "{{envs}}/pubmed" "{{envs}}/pubmed/bin/python" filter_genes.py 2026-03-17.toml

# 5. summary reports (summary.pdf, summary-pubmed-{mtor,hippo}.pdf)
summary: _summary

# render a single literature summary (mtor or hippo)
summary-pubmed target: (_summary target)

_summary *args:
    cd summary && {{pdf_env}} {{run}} "{{envs}}/summary" "{{envs}}/summary/bin/Rscript" render.R "$@"

# 6. knockout vs. WT figures and per-nutrient sample PCA (tx/figures)
figures:
    cd tx/figures && {{run}} "{{envs}}/figures" env R_LIBS="{{figure_library}}" "{{envs}}/figures/bin/Rscript" ko_vs_wt_figures.R config/config.yml
    cd tx/figures && {{run}} "{{envs}}/figures" "{{envs}}/figures/bin/Rscript" sample_pca.R config/config.yml
