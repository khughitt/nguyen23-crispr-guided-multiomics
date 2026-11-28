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
| 1 | `just data-prep` | `tx/data-prep` | raw FASTQ files | `.envs/data-prep` |
| 2 | `just downstream` | `tx/downstream` | step 1 alignments | `.envs/downstream` |
| 3 | `just phospho` | `phospho` | `data/phospho-peptides-*.tsv` | R on `PATH` |
| 4 | `just pubmed` | `pubmed` | PubMed and PubTator files linked under `pubmed/data/` | Python on `PATH` (pandas, pyarrow, jupyter) |
| 5 | `just summary` | `summary` | step 2 results, `data/phospho-peptides-*.tsv`, `data/pubmed/` | R on `PATH` |
| 6 | `just figures` | `tx/figures` | step 2 results | R on `PATH` |

`just all` runs every step. First:

1. `just setup` creates the pinned conda environments of the two Snakemake pipelines (needs
   [micromamba](https://mamba.readthedocs.io/)). The R reports and the PubMed notebook use the R and
   Python found on `PATH`, with the packages listed in each directory's `requirements.txt` (or, for
   `tx/figures`, its `README.md`; the PubMed notebook needs pandas, pyarrow and jupyter).
2. Copy each step's `config/config.example.yml` to `config/config.yml` and set its paths. The
   phospho report sets its inputs at the top of `phosphoproteomics.Rmd`; the PubMed notebook reads
   the files linked under `pubmed/data/`.

The Snakemake recipes pass extra arguments to Snakemake (`just data-prep -n` for a dry run) and run
`JOBS` jobs in parallel (default 4). The summary reports read the PubMed results released with the
paper (`data/pubmed/`), not the output of step 4; copy `pubmed/output/*_article_gene_stats.csv`
there to use a new run.

## External references

The analyses use the following pinned external references. Local paths are set in each analysis's
config (or, for `phospho/`, at the top of the report); MD5 sums let a different copy be checked.

| Resource | Release | Used by | File (MD5) |
| --- | --- | --- | --- |
| GRCh38 HISAT2 index (refgenie) | 2020 | `tx/data-prep` | refgenie digest `2230c535660fb4774114bfa966a62f823fdb6d21acf138d4` |
| Ensembl GTF | 105 | `tx/data-prep` (counting), `tx/downstream` | `Homo_sapiens.GRCh38.105.gtf` (`1a4fd193e6f0de21381247bc0196d74d`) |
| Gene symbols for Ensembl ids | annotables 0.2.0 | `tx/downstream` (DESeq2 tables), `summary/` | pinned in `tx/downstream/env/env.yml` |
| UniProt ID mapping | 2022_10 | `phospho/`, `summary/` | `HUMAN_9606_idmapping.dat.gz` (`759556278cc3067ecaf006801eb066c9`) |
| MSigDB Hallmark gene sets | 2023.1 | `tx/downstream`, `phospho/` | `h.all.v2023.1.Hs.symbols.gmt` (`66826fff32bd438f655034e49648a6c5`) |
| Reactome pathways | release 98 (2026-11-22) | `tx/figures` | `ReactomePathways.gmt` (`5c80cf46ea1b3481c030e1c16010b848`) |
| Current gene symbols | org.Hs.eg.db (recorded in the session info) | `tx/figures` | |

UniProt 2022_10 matches the time of the Proteome Discoverer search. Later releases retire many of
the unreviewed (TrEMBL) accessions in the search results (release 2026_04 maps 232 fewer of them,
including CDCP1's `A0A024R2T5`), so the mapping is not updated to a current release. Its gene symbols
are also contemporary with the annotables symbols in the DESeq2 tables, which the summary report
matches them against.
