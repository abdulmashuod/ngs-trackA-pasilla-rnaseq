#!/usr/bin/env bash
set -euo pipefail

cd ~/ngs_trackA

echo "=== Running featureCounts strandedness test (-s 0, 1, 2) ==="
for strand in 0 1 2; do
  echo "--- Testing -s $strand ---"
  featureCounts -T 2 -p --countReadPairs -s $strand \
    -t exon -g gene_id \
    -a ref/Drosophila_melanogaster.BDGP6.32.109_UCSC.gtf \
    -o counts_demo/demo_counts_s${strand}.txt \
    bam/GSM461177_Aligned.sortedByCoord.out.bam \
    bam/GSM461180_Aligned.sortedByCoord.out.bam 2>&1 | tee logs/featureCounts_s${strand}.log
done

echo "=== Strandedness comparison summary ==="
for strand in 0 1 2; do
  echo "=== Strandedness -s $strand ==="
  grep -E "^Status|^Assigned|^Unassigned_NoFeatures|^Unassigned_Ambiguity|^Unassigned_MultiMapping" counts_demo/demo_counts_s${strand}.txt.summary
done | tee logs/strandedness_comparison.txt

echo "=== Exporting clean 2-sample raw gene count table (-s 0) ==="
grep -v "^#" counts_demo/demo_counts_s0.txt \
  | cut -f1,7,8 \
  | sed '1s|bam/GSM461177_Aligned.sortedByCoord.out.bam|GSM461177|; 1s|bam/GSM461180_Aligned.sortedByCoord.out.bam|GSM461180|' \
  > counts_demo/demo_gene_counts_s0_clean.tsv

echo "=== Preview of first 10 rows ==="
head -n 10 counts_demo/demo_gene_counts_s0_clean.tsv
