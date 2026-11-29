# CRISPR-guided multi-omics: RNA-Seq Differential Expression & Functional Enrichment Analysis Pipeline

The pipeline in this directory accepts as input processed RNA-Seq reads from a previous step and
performs differential expression analysis using DESeq2 and functional enrichment analysis using
clusterProfiler.

For the `condition_*` contrasts, DESeq2 fits `~ condition` with knockout and nutrient status
combined into a single factor. The four libraries per condition are technical replicates from one
batch. Before fitting, the pipeline keeps genes with at least 10 counted fragments in at least
four libraries across the experiment. DESeq2 uses its default Cook's distance handling.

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
