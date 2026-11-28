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

Read counting ([featureCounts](https://subread.sourceforge.net/)) is the first step of the
downstream pipeline (`../downstream`), which reads the BAM files written here.

## Outputs

Under the configured `output_dir`:

- `cutadapt/`: trimmed reads, and the cutadapt report for each sample (`reports/<sample>.txt`)
- `hisat2/`: sorted alignments (`<sample>_all_trimmed_sorted.bam`), and the HISAT2 alignment
  summary for each sample (`summary/<sample>.txt`)
- `fastqc/`: FastQC reports for the raw (`untrimmed/`) and trimmed (`trimmed/`) reads
- `multiqc/multiqc_report.html`: QA summary of all of the above (settings in
  `config/multiqc.yml`)

## Usage

To run the pipeline, start by creating a conda environment from the pinned environment file:

```
conda env create -n nguyen23-rnaseq-prep -f env/env.yml
```

Activate the environment using:

```
conda activate nguyen23-rnaseq-prep
```

(`requirements.txt` lists the same tools unpinned.)

Next, copy the example config file located at "config/config.example.yml" to "config.yml", and
modify the directories to indicate where the pipeline should expect to find the required input
reads and HISAT2 index, and where outputs should be saved to:


```
cp config/config.example.yml config/config.yml
$EDITOR config/config.yml
```

Finally, launch the pipeline with a desired number of jobs:

```
snakemake -j <num_jobs>
```

An output directory written before the QA outputs were added (cutadapt reports, HISAT2 summaries)
lacks them, so Snakemake reruns trimming and alignment for every sample there; point `output_dir`
at a new directory to keep the earlier outputs intact.
