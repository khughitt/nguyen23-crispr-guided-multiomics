# CRISPR-guided multiomics unveils direct mTOR inhibition of Hippo signaling through CDCP1: RNA-Seq / Phosphoproteomics Data Analysis

## Overview

This repo contains code for the RNA-Seq and phosphoproteomics analysis portions of the paper
"CRISPR-guided multiomics unveils direct mTOR inhibition of Hippo signaling through CDCP1" (Nguyen
_et al._, 2023)

The code has been organized into several task-specific directories:

1. RNA-Seq data preparation and transcript abundance estimation (`tx/data-prep`)
2. RNA-Seq differential expression & functional enrichment analysis (`tx/downstream`)
3. Phosphoproteomics functional enrichment analysis (`phospho/`)
4. PubMed mTOR/Hippo gene co-occurrence analysis (`pubmed/`)
5. Summary report (`summary/`)
6. Knockout vs. WT transcriptome summary figures (`tx/figures`)

The RNA-Seq analyses were performed using [Snakemake](https://snakemake.readthedocs.io/en/stable/)
pipelines.

The phosphoproteomics analysis and summary report are provided as RMarkdown files, while the PubMed
literature analysis is provided as a jupyter notebook.

In general, efforts have been made to use open-source libraries and to share all relevant analysis
code in this repo, in order to clearly document what has been done and to make it possible to
reproduce as much of the analyses as possible.

One part of the analysis that was performed separately and is not documented here, however, is the
phosphoproteomics data preparation and abundance estimation. This was performed using [Proteome
Discover](https://www.thermofisher.com/us/en/home/industrial/mass-spectrometry/liquid-chromatography-mass-spectrometry-lc-ms/lc-ms-software/multi-omics-data-analysis/proteome-discoverer-software.html),
and the outputs from that analysis are what is included in the `data/phospho-xx.tsv` input datasets.

## Running the analyses

A [just](https://just.systems/) recipe runs each analysis from the repository root, in pipeline
order (`just` lists them):

| Step | Recipe | Directory | Reads | Environment |
| --- | --- | --- | --- | --- |
| 1 | `just data-prep` | `tx/data-prep` | raw FASTQ files | `.envs/linux-64/data-prep` |
| 2 | `just downstream` | `tx/downstream` | step 1 alignments | `.envs/linux-64/downstream` |
| 3 | `just phospho` | `phospho` | `data/phospho-peptides-*.tsv` | `.envs/linux-64/phospho` |
| 4 | `just pubmed` | `pubmed` | PubMed and PubTator files linked under `pubmed/data/` | `.envs/linux-64/pubmed` |
| 5 | `just summary` | `summary` | step 2 results, `data/phospho-peptides-*.tsv`, `data_dirs.pubmed` (default `data/pubmed/`) | `.envs/linux-64/summary` |
| 6 | `just figures` | `tx/figures` | step 2 results | `.envs/linux-64/figures` |

`just all` runs every step. First:

1. On Linux x86-64, run `just setup` with [Micromamba](https://mamba.readthedocs.io/en/stable/user_guide/micromamba.html),
   `curl` and `sha256sum` available. Setup installs the exact builds in each stage's
   `env/conda-linux-64.lock` and verifies and installs the additional R sources in
   `tx/figures/env/r-sources.lock` into the figure environment. Run it again
   after updating the locks. The two PDF report environments include Pandoc and Tectonic.
   Both use the [TeX Live 2022.0r0 bundle](https://data1b.fullyjustified.net/tlextras-2022.0r0.tar)
   and share a cache inside `.envs/linux-64`. The first PDF render fetches LaTeX support files and
   can take several minutes on a slow connection.
2. Copy each step's `config/config.example.yml` to `config/config.yml` and set its paths. The
   phospho report sets its inputs at the top of `phosphoproteomics.Rmd`; the PubMed notebook reads
   the files linked under `pubmed/data/`.

The Snakemake recipes pass extra arguments to Snakemake (`just data-prep -n` for a dry run) and run
`JOBS` jobs in parallel (default 4). The summary reports read the PubMed results named by
`data_dirs.pubmed` in `summary/config/config.yml`: the results released with the paper
(`data/pubmed/`), or a run of step 4 (`pubmed/output/<corpus>/`).

`just pubtator3` builds the human gene × article table for the refreshed literature analysis from
the PubTator3 2026-03-17 snapshot. It checks the raw files against their sha256 manifests and
records its filter rules and the rows each removed in `filter_summary.json`; see
`pubmed/pubtator3/filter_genes.py` and its pinned config `pubmed/pubtator3/2026-03-17.toml`.
`just pubmed 2026-03-17` runs the notebook on it and on the matching PubMed text, which the
[lit-explore pubmed pipeline](https://github.com/lit-explore/pubmed) builds (commit 892bedb); the notebook's first
cell lists the files to link under `pubmed/data/`. `just pubmed` alone runs the 2022 corpus.

Use `just summary-pubmed mtor` or `just summary-pubmed hippo` to render one literature PDF.

### RNA-seq enrichment ranking

The downstream DESeq2 tables retain the signed Wald statistic for the zero-effect null in
`stat`; `log2FoldChange` and `lfcSE` remain ashr-shrunken effect estimates. GSEA ranks finite
statistics for mapped symbols, keeping the highest-`baseMean` entry for duplicated symbols.
The condition model uses `~ condition` after requiring at least 10 fragments in four libraries.
The four libraries per condition are technical replicates, not independent biological replicates.

Hallmark GSEA uses `functional_enrichment.random_seed` and a serial fgsea backend. The pinned
DOSE 3.24.0 resets the caller's seed with `seed=TRUE` ([upstream issue 76](https://github.com/YuLab-SMU/DOSE/issues/76));
the script therefore supplies the seed explicitly and uses `seed=FALSE`. Borderline adjusted
P-values can still cross a threshold with another seed.
The phospho report does the same for its six Hallmark GSEA runs, with `GSEA_SEED` set at the
top of `phospho/phosphoproteomics.Rmd`.

Older DE tables lack `stat`. Regenerate them with `just downstream --forcerun deseq2` before
using the new enrichment script; this also reruns dependent enrichment outputs. To preserve
an earlier analysis, set a fresh `output_dir` in the configuration or pass it with `--config`.

### Updating an environment

Change `env/env.yml` in the relevant analysis directory. From that directory, regenerate and
review its explicit lock with [conda-lock](https://conda.github.io/conda-lock/output/) 4.0.4
and Micromamba, then commit the spec and lock together.

```sh
CONDA_FLAGS=--strict-channel-priority conda-lock lock --micromamba -p linux-64 -k explicit \
  --filename-template 'env/conda-{platform}.lock' -f env/env.yml
```

## External references

The analyses use the following pinned external references. Set input paths in each analysis's
config or at the top of the phospho report. Setup supplies the figure annotation package.
The checksums identify the expected files.

| Resource | Release | Used by | File (MD5) |
| --- | --- | --- | --- |
| GRCh38 HISAT2 index (refgenie) | 2020 | `tx/data-prep` | refgenie digest `2230c535660fb4774114bfa966a62f823fdb6d21acf138d4` |
| Ensembl GTF | 105 | `tx/data-prep` (counting), `tx/downstream` | `Homo_sapiens.GRCh38.105.gtf` (`1a4fd193e6f0de21381247bc0196d74d`) |
| Gene symbols for Ensembl ids | annotables 0.2.0 | `tx/downstream` (DESeq2 tables) | pinned in `tx/downstream/env/env.yml` |
| UniProt ID mapping | 2022_10 | `phospho/`, `summary/` | `HUMAN_9606_idmapping.dat.gz` (`759556278cc3067ecaf006801eb066c9`) |
| MSigDB Hallmark gene sets | 2023.1 | `tx/downstream`, `phospho/` | `h.all.v2023.1.Hs.symbols.gmt` (`66826fff32bd438f655034e49648a6c5`) |
| Reactome pathways | release 98 (2026-11-22) | `tx/figures` | `ReactomePathways.gmt` (`5c80cf46ea1b3481c030e1c16010b848`) |
| Current gene symbols | org.Hs.eg.db 3.23.1 (Bioconductor 3.23) | `tx/figures` | Source archive SHA-256 in `tx/figures/env/r-sources.lock` |

UniProt 2022_10 matches the time of the Proteome Discoverer search. Later releases retire many of
the unreviewed (TrEMBL) accessions in the search results (release 2026_04 maps 232 fewer of them,
including CDCP1's `A0A024R2T5`), so the mapping is not updated to a current release. Its gene symbols
are also contemporary with the annotables symbols in the DESeq2 tables, which the summary report
matches them against.
