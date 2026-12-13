#!/usr/bin/env bash
set -euo pipefail

cd ~/ngs_trackA

echo "=== 1. Running FastQC on raw FASTQ files ==="
fastqc --outdir qc_raw/ -t 2 -f fastq raw_fastq/*.fastqsanger 2>&1 | tee logs/fastqc_raw.log

echo "=== 2. Running fastp paired-end trimming ==="
for s in GSM461177 GSM461180; do
  echo "--- Trimming $s ---"
  fastp \
    -i raw_fastq/${s}_1_subsampled.fastqsanger \
    -I raw_fastq/${s}_2_subsampled.fastqsanger \
    -o trimmed_fastq/${s}_1.clean.fastq.gz \
    -O trimmed_fastq/${s}_2.clean.fastq.gz \
    --detect_adapter_for_pe \
    -q 20 -l 20 \
    -h qc_trimmed/${s}_fastp.html \
    -j qc_trimmed/${s}_fastp.json \
    -w 2 2>&1 | tee logs/fastp_${s}.log
done

echo "=== 3. Running FastQC on trimmed FASTQ files ==="
fastqc --outdir qc_trimmed/ -t 2 -f fastq trimmed_fastq/*.clean.fastq.gz 2>&1 | tee logs/fastqc_trimmed.log

echo "=== Done! QC reports saved in qc_raw/ and qc_trimmed/ ==="
