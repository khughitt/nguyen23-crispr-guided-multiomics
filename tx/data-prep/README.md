# CRISPR-guided multi-omics: RNA-Seq transcript abundance estimation

## Overview

This directory contains a Snakemake pipeline used to perform basic RNA-Seq read pre-processing and
QA, and to align the reads to the genome.

The pipeline was designed to be used with the raw reads (.fastq) from Nguyen et al. (2023).

Steps included:

1. Trimming ([cutadapt](https://cutadapt.readthedocs.io/en/stable/))
2. Alignment ([HISAT2](https://daehwankimlab.github.io/hisat2/manual/))
3. SAM -> BAM ([samtools](https://www.htslib.org/))
4. QA: [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) of the raw and trimmed
   reads, summarised with the cutadapt trimming and HISAT2 alignment statistics in a
   [MultiQC](https://multiqc.info/) report
5. ERCC spike-in QA: the libraries contain ERCC RNA spike-in controls, which are not in the GRCh38
   index and so count as unaligned. The trimmed reads are aligned separately to the 92 ERCC
   sequences to report each library's spike-in share and its GRCh38 alignment rate excluding
   spike-ins. This does not change the GRCh38 alignments or the read counts.

Read counting ([featureCounts](https://subread.sourceforge.net/)) is the first step of the
downstream pipeline (`../downstream`), which reads the BAM files written here.

## Outputs

Under the configured `output_dir`:

- `cutadapt/`: trimmed reads, and the cutadapt report for each sample (`reports/<sample>.txt`)
- `hisat2/`: sorted alignments (`<sample>_all_trimmed_sorted.bam`), and the HISAT2 alignment
  summary for each sample (`summary/<sample>.txt`)
- `ercc/`: the ERCC92 HISAT2 index (`index/`), the ERCC alignment summary (`summary/<sample>.txt`)
  and concordant pair counts per ERCC transcript (`counts/<sample>.tsv`) for each sample, and the
  per-library table shown in the MultiQC report (`ercc_mqc.tsv`)
- `fastqc/`: FastQC reports for the raw (`untrimmed/`) and trimmed (`trimmed/`) reads
- `multiqc/multiqc_report.html`: QA summary of all of the above (settings in
  `config/multiqc.yml`)

## Usage

Run `just setup` from the repository root to create the locked environment.
Copy the example config file to `config/config.yml` in this directory and
modify the directories to indicate where the pipeline should expect to find the required input
reads, HISAT2 index and ERCC92 sequences, and where outputs should be saved to:


```
cp config/config.example.yml config/config.yml
$EDITOR config/config.yml
```

From the repository root, launch the pipeline with the desired number of jobs:

```
JOBS=4 just data-prep
```

An output directory that already has the trimmed reads and HISAT2 summaries but no `ercc/` gains
only the ERCC steps and a refreshed MultiQC report.

An output directory written before the QA outputs were added (cutadapt reports, HISAT2 summaries)
lacks them, so Snakemake reruns trimming and alignment for every sample there; point `output_dir`
at a new directory to keep the earlier outputs intact.
