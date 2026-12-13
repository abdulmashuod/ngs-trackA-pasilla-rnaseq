#!/usr/bin/env bash
set -euo pipefail

cd ~/ngs_trackA

echo "=== 1. Building STAR genome index for Drosophila dm6 ==="
STAR --runMode genomeGenerate \
  --runThreadN 2 \
  --genomeDir star_index \
  --genomeFastaFiles ref/dm6.fa \
  --sjdbGTFfile ref/Drosophila_melanogaster.BDGP6.32.109_UCSC.gtf \
  --sjdbOverhang 36 \
  --genomeSAindexNbases 12 \
  --limitGenomeGenerateRAM 2800000000 2>&1 | tee logs/star_index.log

echo "=== 2. Aligning paired-end trimmed reads & indexing BAMs ==="
for s in GSM461177 GSM461180; do
  echo "--- Aligning $s ---"
  STAR --runThreadN 2 \
    --genomeDir star_index \
    --readFilesIn trimmed_fastq/${s}_1.clean.fastq.gz trimmed_fastq/${s}_2.clean.fastq.gz \
    --readFilesCommand zcat \
    --outFileNamePrefix bam/${s}_ \
    --outSAMtype BAM SortedByCoordinate \
    --limitBAMsortRAM 1500000000 2>&1 | tee logs/star_align_${s}.log

  samtools index bam/${s}_Aligned.sortedByCoord.out.bam
  samtools flagstat bam/${s}_Aligned.sortedByCoord.out.bam | tee logs/${s}_flagstat.txt
done

echo "=== Done! Sorted BAMs, indexes (.bai), and STAR logs saved in bam/ ==="
