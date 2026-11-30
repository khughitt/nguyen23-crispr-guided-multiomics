# Changelog

Notable changes to the analysis code and, where they change them, to the results. Entries are
relative to the version shared with co-authors in April 2023.

## Unreleased

### Fixed

- **Knockout vs. WT heatmaps (`tx/figures`):** ggrepel's default overlap limit silently dropped
  a highlight-gene label from crowded label clusters (CDCP1 in nutrient-fed ΔRPTOR); every DE
  gene of interest is now labelled. Effect on results: figure labels only.
- **Summary PDFs:** shorten the preview tables, round displayed values, and wrap long phosphosite
  annotations so the columns fit the page.
- **PubMed co-occurrence:** count distinct PMIDs per gene symbol, disambiguate TAFAZZIN/WWTR1
  and MST1/STK4, and require complete, specific mentions for the flagged RRAD, HHIP and INS concepts.
  Include spelling and punctuation variants of Hippo signaling, mTORC1 and mTORC2, and mTOR
  mentions fused to a residue label. Search the available field when a title or abstract is missing.
- **PubMed co-occurrence:** in Hippo-matching articles, credit rows containing only recognized
  TAZ or MST1 symbol variants to WWTR1 or STK4, respectively. This includes such articles in the
  mTOR and combined queries. Corpus-wide counts keep their specific-mention filters.
  **Effect on results** — Hippo WWTR1/STK4 counts rise from 195/129 to 990/606 in 2022 and
  from 465/126 to 1,872/805 in 2026. The updated counts feed the volcano colours and
  summed-count enrichment. At nominal p < 0.05, the starved ΔRICTOR transcriptome loses
  Hippo enrichment in 2022 (0.038 → 0.055) and the starved ΔRPTOR transcriptome gains it
  in 2026 (0.065 → 0.032). The BH-significant sets at 0.05 and the gene-count enrichment
  results stay the same in both corpora.
- **PubMed scoring:** add one to the observed and expected query counts in the association score
  to shrink sparse ratios toward 1. The exported article counts and expected counts are unadjusted.
- **Literature summaries:** use a unique knitr label for each chunk so both reports render.
- **DESeq2:** `knockout_*` contrast tables were written with the log2 fold-change sign inverted
  relative to their file names.
- **featureCounts:** reads on `chrM` and unplaced contigs were not counted, because the HISAT2 index
  uses UCSC chromosome names and the Ensembl GTF does not; `config/chrom-aliases.csv` now maps them.
  All 37 mitochondrial genes previously had zero counts.
- **featureCounts:** with subread >= 2.0.2 (the pinned environment has 2.0.3), `-p` alone counts
  reads rather than fragments; added `--countReadPairs`.
- **Sample QC:** batch-adjusted PCA/UMAP filtered genes on residual sums (keeping an arbitrary ~20%);
  they now use `edgeR::filterByExpr` and drop zero-variance genes. The library-size plot is drawn for
  raw counts only.
- **GSEA:** duplicate gene symbols were averaged, mixing well-measured fold changes with near-zero
  estimates; each symbol now keeps its most highly expressed entry. An empty result no longer fails
  the plotting step.
- **Summary report:**
  - "Shared" volcano colouring counted genes outside the significance cut-off and matched missing
    symbols to each other. It now requires adjusted P < 0.01 in the plotted comparison and matches
    rows by Ensembl ID (RNA) or symbol (phospho).
  - The starved RPTOR phospho volcano used the nutrient-fed lists.
  - Points beyond the axis limits were silently dropped (e.g. CDCP1); they are now drawn as
    triangles at the limit.
  - Phospho Venn diagrams counted phosphosites rather than genes.
  - The common-effect tables in both summary reports and the combined RNA-seq workbook sheets
    now rank by the largest adjusted p-value across the three knockout contrasts. Pairwise
    columns also use the larger adjusted p-value. Below a chosen threshold, every included
    contrast is significant. With the adopted RNA-seq and phosphoproteomics inputs, 6 of the
    top 50 nutrient-fed and 7 of the top 50 starved phosphosite rows are replaced. The top 50
    RNA-seq genes in each condition have the same membership.
- **Phospho and summary reports:** isoform accessions (e.g. `P09496-2`) were dropped because the
  UniProt mapping lists canonical accessions only; they now map through their canonical entry.
- **PubMed summary report:** literature counts for the mTOR target were labelled "Hippo"; fixed a
  duplicate chunk label, the isoform lookup and dropped out-of-range points.
- **PubMed summary report, literature enrichment:** random gene sets were drawn from all GRCh38
  protein-coding symbols (annotables, with duplicates and empty strings) and only their mean was
  shown. They are now drawn from the genes each experiment measured (a symbol and a computed
  adjusted p-value, de-duplicated; not restricted to protein-coding, like the significant sets),
  and the report gives the null 2.5-97.5% range, a one-sided empirical p-value per contrast and
  a BH adjustment over the 12 contrasts. Corpus (PubTator Central 2022-05-23) and metric (summed
  article counts) are unchanged. Effect: against measured genes, the mTOR phospho enrichment holds
  only for nutrient-fed ΔRICTOR (p = 0.010) and starved ΔMEAK7 (p = 0.023); nutrient-fed ΔRPTOR
  is p = 0.112, and none of the Hippo phospho contrasts is enriched (p >= 0.21). Transcriptome
  contrasts remain enriched for both targets (p <= 0.041; BH <= 0.08).

### Added

- **ERCC spike-in QA (`tx/data-prep`):** the RNA-seq libraries contain ERCC RNA spike-in
  controls, which the GRCh38 index lacks, so HISAT2 counted them as unaligned. That explains the
  lower alignment of starved RICTOR, starved RPTOR replicate 2 and fed MEAK7 replicate 4. A new
  step aligns the trimmed reads to the 92 ERCC sequences (config `ercc_fasta`). It adds each
  library's spike-in share and its GRCh38 alignment rate excluding spike-ins to the MultiQC
  report (`ercc/ercc_mqc.tsv`). Effect on results: QA only; GRCh38 alignments, counts, DE and
  GSEA are unchanged.

- **RNA-seq sample PCA (fig. S8A/B):** `tx/figures/sample_pca.R` plots one PCA per nutrient condition
  (16 libraries each) from the corrected counts. It uses the DE count filter, DESeq2 `vst(blind = TRUE)`
  and an unscaled PCA, with no replicate-index adjustment. The v18 panels have no recorded source;
  these replace them with a reproducible recipe. Effect on results: figure only; no DE or GSEA output changes.

- **RNA-seq sample labels.** Checked all 32 libraries against clone and nutrient expression profiles
  and refit the 11 condition contrasts after omitting each of 12 libraries in turn.

- A standalone Fig. S6 sensitivity analysis compares phosphoproteome Hallmark calls across
  20 random seeds, three phosphopeptide-to-gene collapse methods, and two GSEA settings.

- **Phosphosites against total protein:** a standalone check compared each phosphopeptide's
  knockout/vector ratio with its protein's ratio in the whole-proteome export of the same
  nutrient condition, and re-applied BH within phosphopeptides. Effect on results: none;
  the reported analysis is unchanged and not normalised to protein. 59% (fed) and 73%
  (starved) of phosphopeptide groups have a protein ratio. CDCP1 and KIF1A were not
  measured at the protein level. Proteome Discoverer's BH over all peptide groups is
  conservative: re-adjusting within phosphopeptides loses no site at q < 0.05 or q < 0.01.

- **RNA-seq GSEA sensitivity:** compared Wald-statistic and shrunken-fold-change rankings
  on the adopted filtered condition model, with three paired random seeds and a production
  seed control; this comparison informed the Wald ranking adopted below.

- `tx/figures`: knockout vs. WT summary figures (volcano plots, heatmaps, Reactome enrichment) for
  nutrient-fed and starved cells.
- `tx/downstream/config/config.example.yml`.
- `tx/data-prep` QA: the pipeline now runs FastQC on the raw and trimmed reads (the rules existed but
  were never requested), keeps the cutadapt and HISAT2 alignment summaries (previously discarded),
  and collects them in a MultiQC report. MultiQC 1.14 is added to the pinned environment. In an output
  directory from an earlier run, the new outputs make Snakemake redo trimming and alignment.
- A top-level `justfile` that runs the analyses in pipeline order (`just setup`, then one recipe per
  analysis, or `just all`), and `summary/render.R`, which renders the three summary PDFs.

- `pubmed/pubtator3/`: builds a human gene × article table from the PubTator3 2026-03-17
  snapshot (`just pubtator3`). It verifies the raw files against their download manifests and
  keeps text-mined, single-gene, human (taxon 9606) annotations, one per article and gene, without
  gene-list articles (more than 500 human genes), with PubTator's mention text for the notebook's
  alias filters. Gene symbols come from the snapshot's NCBI `gene_info`.
- **PubMed co-occurrence, 2026 corpus:** `just pubmed 2026-03-17` runs the notebook on that table
  and on PubMed titles and abstracts from the 2026 baseline and updates through 2026-03-17 (built
  by the lit-explore pubmed pipeline, which keeps every abstract section). Results go to
  `pubmed/output/2026-03-17/`; `just pubmed` runs the 2022 corpus into `pubmed/output/2022/`.
  Effect, against the 2022 corpus run through the same corrected notebook: 7.02 M annotated articles
  (4.88 M), and 5,269 Hippo (2,082), 53,970 mTOR (22,954) and 163 Hippo-and-mTOR (44) query
  articles. On genes in both tables, the Spearman correlation of scores is 0.78 (Hippo) and 0.79
  (mTOR); 42 and 40 of the top 50 genes are shared. In the summary report's literature enrichment
  (measured-gene backgrounds, 2022 → 2026 p-values), the phospho results are unchanged in substance:
  mTOR is enriched for nutrient-fed ΔRICTOR (0.008 → 0.008) and starved ΔMEAK7 (0.025 → 0.026; BH
  0.037 → 0.052), not for nutrient-fed ΔRPTOR (0.198 → 0.178), and no Hippo phospho contrast is
  enriched (p >= 0.21 in both). Four transcriptome contrasts weaken: mTOR ΔRICTOR nutrient-fed
  (0.006 → 0.076) and starved (0.016 → 0.044), Hippo ΔMEAK7 nutrient-fed (0.012 → 0.040) and
  ΔRPTOR starved (0.007 → 0.065); Hippo ΔRICTOR starved strengthens (0.038 → 0.025), and the other
  seven stay at p <= 0.003. The 2026 table renames 189 transcriptome and 21 phospho genes the assays
  name by their older symbols (for example MT-CO2, now COX2, and BMT2, now SAMTOR); those genes
  count zero articles, 0.2% of the matched counts.
- **PubMed summary report, literature gene count:** beside the summed article count, each
  significant set is tested for how many of its genes are literature-associated, by a one-sided
  Fisher exact test against the same measured-gene background, with two definitions: listed in the
  PubTator table (at least two co-mentioning articles), or co-mentioned more often than expected
  (association score > 1). Results go to `lit-gene-count-<target>.tsv`. Effect (corrected 2022
  corpus; p for listed / over-represented, summed-count p in brackets): two phospho contrasts the
  summed count did not find become enriched for Hippo, nutrient-fed ΔRPTOR (0.0001 / 0.0003
  [0.47]) and ΔRICTOR (0.0008 / 0.0005 [0.21]), and for mTOR, nutrient-fed ΔRPTOR becomes enriched
  (0.007 / 0.002 [0.20]) and ΔRICTOR stays so (0.008 / 0.001 [0.008]). Starved ΔMEAK7 is weaker by
  gene count (mTOR 0.047 / 0.051 [0.025]; Hippo 0.022 / 0.039 [0.50]); the other phospho contrasts
  stay at p >= 0.06 except mTOR starved ΔRPTOR over-represented (0.022) and ΔRICTOR listed (0.025).
  On the 2026 corpus the Hippo results hold (nutrient-fed ΔRPTOR 0.0005 / 0.0007, ΔRICTOR 0.0009 /
  0.002), and the mTOR ones weaken (nutrient-fed ΔRPTOR 0.020 / 0.12, ΔRICTOR 0.022 / 0.014). Every
  transcriptome contrast is enriched for both targets (p < 1e-11), but those sets hold up to 55% of
  the measured genes. The test does not adjust for how well studied a gene is overall: genes
  detected or called significant in these assays may be better studied in general, which inflates
  both statistics.

### Changed

- **Knockout vs. WT figures (`tx/figures`):** the heatmap labels the DE genes of interest beside
  their rows; the volcano y-axis is capped at -log10 adjusted P = 100 (`volcano_max_log10padj`),
  with points beyond it drawn at the limit as triangles; titles read "WT (vector control)". The
  README and example config state the existing Reactome gene set size limits (10–500 tested genes).
  Effect on results: figure layout only; the DE gene and Reactome workbooks are unchanged.
- **Knockout vs. WT heatmaps (`tx/figures`):** panel A shows DESeq2 `vst(~ condition)` row
  z-scores without `limma::removeBatchEffect` on the replicate index, which is not a batch (same-day
  technical replicates). Effect on results: display only; per-gene patterns match the adjusted
  display (median correlation 0.99 in each of the six comparisons), and the workbooks are unchanged.

- **Sample QC:** the raw-count PCA, UMAP and Pearson heatmap use log2-CPM (prior count 1) of the
  genes `edgeR::filterByExpr` keeps (grouped by knockout and nutrient) instead of unnormalised
  counts, so they no longer track library size and the most highly expressed genes. The Spearman
  heatmap is rank-based and changes only through the gene filter.
  The rule's `transform` parameter selects this; the batch-adjusted figures are unchanged, and plot
  titles name the values used. Effect on results: QC figures only.

- **RNA-seq GSEA:** rank by the signed, zero-null Wald statistic retained from DESeq2 before
  ashr shrinkage. Shrunken fold changes and DE p-values remain unchanged. Use the configured
  random seed explicitly with serial fgsea execution, avoiding the seed reset in pinned DOSE
  3.24.0. Older DE exports must be regenerated to supply `stat`; the summary report selects
  its established effect columns to keep the new ranking field out of its tables and workbook.

- **Phospho GSEA:** the six Hallmark runs use an explicit seed (`GSEA_SEED`, 1) for R and a
  serial fgsea worker stream, with `seed = FALSE`, as in the RNA-seq GSEA. Previously each run
  used `set.seed(1)` and `seed = TRUE`, which the pinned DOSE wrapper resets. Permutations,
  cutoff, Hallmark file and site-to-gene collapse are unchanged.

- **DESeq2:** the `condition_*` contrasts fit `~ condition` and require at least 10 counted
  fragments in at least four libraries before fitting. The four libraries per condition are
  technical replicates from one batch. The DESeq2 defaults for Cook's distance still apply.
- **Analysis environments:** `just setup` installs one explicit Linux x86-64 Conda lock per
  stage, and each analysis recipe runs in its own environment. The PDF reports use Tectonic.
- **External references:** the phospho report now uses the same UniProt ID mapping as the summary
  report (release 2022_10, previously 2023_03) and the same MSigDB Hallmark file as the RNA-seq GSEA
  (2023.1, previously `msigdbr` 7.5.1). The top-level README lists every pinned reference with its
  MD5 sum, and the phospho report prints the MD5 sums of its inputs.
- `summary/README-pubmed.Rmd`: the literature target (mTOR or Hippo) is a render parameter
  (`pubmed_target`) instead of a constant edited in the source.
- `summary/README-pubmed.Rmd` reads the literature gene stats from `data_dirs.pubmed` in
  `summary/config/config.yml` (`../data/pubmed` for the results released with the paper), so a
  notebook run can feed the report without copying files. Existing configs need that entry.
- `phospho/`: the results workbook is written with `openxlsx` (as in the other reports) instead of
  the Java-based `xlsx` package, with the same sheets and columns.

### Effect on results

- **Summary tables:** presentation only. Analysis values, rankings and spreadsheet and TSV exports
  are unchanged.

- The nutrient-response score agreed with the recorded treatment for all 32 libraries. The fed
  MEAK7 replicate 3 had a starved-like whole-expression profile. Omitting it increased the
  starved-versus-fed MEAK7 count from 2,273 to 3,175 genes at adjusted P < 0.01 and absolute
  ashr-shrunken log2 fold change ≥ 1. The primary analysis retains all 32 submitted labels.
  Five libraries carry expression caveats. Whole-expression profiles favored the opposite
  treatment for `m7_d5_nutri_3`, `Ric_d5_starved_3` and, more weakly, `v_d4_nutri_4`.
  The profiles of `Rap_d1_starved_2` and `v_d4_nutri_1` matched every group weakly.

- **Phosphoproteome Fig. S6 sensitivity:** nutrient-fed RPTOR MTORC1 signaling was the only
  Hallmark call with adjusted P < 0.05 in all 20 seeds under each of three site-to-gene
  collapse methods. Seven of the 14 entries shown in v18 never reached adjusted P < 0.15
  across the four tested variants. A SIGNOR lookup covered 103 of 2,558 localized quantified
  sites in nutrient-fed cells and 81 of 3,168 in starved cells.
- **Phospho GSEA seed control:** no call changes in any of the six contrasts. Nutrient-fed RPTOR
  MTORC1 signaling stays negatively enriched (NES -2.09, adjusted P 0.014; previously -2.10, 0.016)
  and is the only call below 0.05. The seven other nutrient-fed RPTOR calls at 0.15 have adjusted
  P 0.149 (previously 0.139), so they sit at the threshold. With seed 2, starved RICTOR UV response
  down also passes 0.15. Reordering tied ranks six ways left the MTORC1 call in place (adjusted P
  0.009-0.014).

- **GSEA ranking comparison:** Wald supports 37 of 44 assessed draft claims versus 36
  with shrunken fold changes in all three tested seeds, gaining starved MEAK7 mitotic-spindle
  enrichment without losing a supported claim. MEAK7 starved-versus-fed MTORC1 under Wald
  remains borderline (adjusted P 0.048–0.054 across seeds). The pipeline now uses Wald;
  the paired comparison keeps ranking effects separate from the corrected seed handling.


The `condition_*` DESeq2 rerun retains 18,920 of 42,315 nonzero genes and excludes the
single-library outlier ENSG00000286322. Across 11 contrasts, gene lists at adjusted P < 0.01
have Jaccard overlap 0.87–0.94 with the previous results. All 60 highlight-gene calls (10 genes
across six knockout-vs-vector contrasts, adjusted P < 0.01 and |shrunken log2 fold change| ≥ 1)
match. Before adopting Wald ranking, 36 of 44 draft Hallmark GSEA claims met adjusted
P < 0.05, up from 33, with no losses at that cut-off.

On the pinned 2022 PubMed/PubTator inputs, the revised query finds 2,082 Hippo articles
(previously 1,911) and 22,954 mTOR articles (previously 21,600), with 44 articles matching both
queries in each run. Hippo articles attributed to Entrez 6901 (tafazzin) drop from 897 to 29,
and those attributed to macrophage stimulating 1 (MST1) drop from 542 to 3. With the revised
counts and score, LATS1 and DEPTOR lead the Hippo and mTOR association rankings, respectively.

The locked figures run matched the previous DE and Reactome tables, including q-values and
workbook columns, across all six contrasts.

Rerunning RNA-seq with these fixes (2026-11): condition log2 fold changes correlate at r >= 0.999
with the 2023 run and DE gene counts change by < 1%; mitochondrial genes are now tested (1-17 DE per
contrast). Hallmark `MTORC1_SIGNALING` in RPTOR KO vs. vector (starved) moves from adjusted P 0.047
to 0.057.

Switching the phospho report to UniProt 2022_10 renames 3 genes (UniProt 2023_03 used newer
symbols, e.g. NHERF1 for SLC9A3R1) and maps one more (BNIP2). SLC9A3R1 is a Hallmark
`MTORC1_SIGNALING` member that the 2023_03 name did not match, so the RPTOR KO (nutrient-fed)
phospho `MTORC1_SIGNALING` call moves from adjusted P 0.088 to 0.013, and three more gene sets pass
the 0.15 cut-off, each just below it. Hallmark 2023.1 instead of 7.5.1 changes no phospho result.
