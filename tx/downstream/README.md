# CRISPR-guided multi-omics: RNA-Seq Differential Expression & Functional Enrichment Analysis Pipeline

The pipeline in this directory accepts as input processed RNA-Seq reads from a previous step and
performs differential expression analysis using DESeq2 and functional enrichment analysis using
clusterProfiler.

Run `just setup` from the repository root to create the locked environment.
Copy `config/config.example.yml` to `config/config.yml` in this directory and modify the
filepaths to point to the location of the transcript abundance estimates from the previous step.

```
cp config/config.example.yml config/config.yml
$EDITOR config/config.yml
```

From the repository root, launch the pipeline with the desired number of jobs:

```
JOBS=4 just downstream
```
