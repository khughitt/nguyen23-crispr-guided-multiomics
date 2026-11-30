"""Summarise ERCC spike-in alignment per library as a MultiQC custom-content table.

Run by the Snakemake `ercc_report` rule. Reads the HISAT2 --new-summary files for the ERCC92 and
GRCh38 alignments, and the per-transcript ERCC pair counts, and writes `ercc_mqc.tsv`.
"""
import os
import re


def parse_summary(path):
    text = open(path).read()
    pairs = int(re.search(r"Total pairs: (\d+)", text).group(1))
    conc = sum(int(n) for n in re.findall(r"Aligned concordantly (?:1|>1) times?: (\d+)", text))
    overall = float(re.search(r"Overall alignment rate: ([\d.]+)%", text).group(1))
    return pairs, conc, overall


def sample_name(path):
    return os.path.basename(path).rsplit(".", 1)[0]


human = {sample_name(p): parse_summary(p) for p in snakemake.input.human}
counts = {sample_name(p): p for p in snakemake.input.counts}

rows = []
for path in snakemake.input.ercc:
    sample = sample_name(path)
    pairs, conc, ercc_overall = parse_summary(path)
    human_pairs, _, human_overall = human[sample]
    if pairs != human_pairs:
        raise ValueError(f"{sample}: ERCC and GRCh38 alignments saw different pair counts ({pairs} vs {human_pairs})")
    with open(counts[sample]) as f:
        detected = sum(1 for line in f if line.strip())
    if ercc_overall >= 100:
        raise ValueError(f"{sample}: every read aligned to ERCC92")
    rows.append((sample, 100 * conc / pairs, ercc_overall, detected, human_overall,
                 100 * human_overall / (100 - ercc_overall)))

with open(snakemake.output[0], "w") as out:
    out.write("# id: 'ercc'\n")
    out.write("# section_name: 'ERCC spike-ins'\n")
    out.write("# description: 'Reads aligned to the 92 ERCC spike-in sequences, which are not in the "
              "GRCh38 index and so count as unaligned in the HISAT2 section. The last column is the "
              "GRCh38 overall alignment rate among reads that are not spike-ins.'\n")
    out.write("# plot_type: 'table'\n")
    out.write("Sample\tERCC pairs (% of pairs)\tERCC reads (% of reads)\tERCC transcripts detected"
              "\tGRCh38 overall (%)\tGRCh38 overall excluding ERCC (%)\n")
    for r in sorted(rows):
        out.write(f"{r[0]}\t{r[1]:.2f}\t{r[2]:.2f}\t{r[3]}\t{r[4]:.2f}\t{r[5]:.2f}\n")
