# Track A: RNA-Seq Differential Expression Analysis of *Pasilla* (*ps*) Knockdown in *Drosophila melanogaster*

**Course:** Next Generation Sequencing (Mini-Project, Fall 2026)  
**Institution:** School of Interdisciplinary Engineering & Sciences (SINES), NUST Islamabad  
**Dataset:** [Zenodo Record 6457007](https://zenodo.org/records/6457007) | Original Study: GEO **GSE18508** (Brooks et al., 2011)  
**Comparison:** *Pasilla*-depleted (**Treated**) vs. **Untreated** control (adjusted for sequencing layout: `~ layout + treatment`)

---

## 1. Scientific Objective & Study Design

This project investigates how RNAi-mediated depletion of the conserved RNA-binding splicing regulator ***Pasilla* (*ps*)** reshapes gene expression in *Drosophila melanogaster*.

To balance local Ubuntu/WSL compute limits with statistical rigor, the workflow separates two distinct stages:
1. **Mapping & Quantification Demonstration (2 Subsampled Paired-End Libraries):** Subsampled reads for `GSM461177` (untreated) and `GSM461180` (treated) are processed end-to-end through `FastQC`, `fastp`, `STAR`, `SAMtools`, and `featureCounts`.
2. **Differential Expression Analysis (7 Full-Depth Libraries):** All seven supplied gene-level `.counts` files from Zenodo 6457007 (4 untreated, 3 treated; 3 single-end, 4 paired-end) are modeled in **DESeq2** using `~ layout + treatment` with `untreated` as the reference level.

| Sample ID | Treatment | Read Layout | Role in Pipeline |
| :--- | :--- | :---: | :--- |
| `GSM461176` | Untreated | Single-end | 7-sample DESeq2 analysis |
| `GSM461177` | Untreated | Paired-end | Subsampled QC/STAR/featureCounts demo + DESeq2 |
| `GSM461178` | Untreated | Paired-end | 7-sample DESeq2 analysis |
| `GSM461179` | Treated (PS RNAi) | Single-end | 7-sample DESeq2 analysis |
| `GSM461180` | Treated (PS RNAi) | Paired-end | Subsampled QC/STAR/featureCounts demo + DESeq2 |
| `GSM461181` | Treated (PS RNAi) | Paired-end | 7-sample DESeq2 analysis |
| `GSM461182` | Untreated | Single-end | 7-sample DESeq2 analysis |

---

## 2. Quality Control (`FastQC` v0.13.0 & `fastp` v1.4.0)

Paired-end subsampled reads (`_1` and `_2`) were trimmed using `fastp --detect_adapter_for_pe -q 20 -l 20`.

| Metric | GSM461177 Before | GSM461177 After | GSM461180 Before | GSM461180 After |
| :--- | :---: | :---: | :---: | :---: |
| Total Reads (R1 + R2) | 2.115 M | 2.063 M | 2.453 M | 1.961 M |
| Read Retention (%) | 100.00% | **97.53%** | 100.00% | **79.94%** |
| Q20 Bases (%) | 94.54% | **95.44%** | 85.02% | **89.48%** |
| Q30 Bases (%) | 90.77% | **91.73%** | 79.12% | **83.83%** |
| Mean Read Length | 37 bp | 36 bp | 37 bp | 36 bp |
| Low-Quality Filtered | — | 2.28% | — | 19.90% |
| Adapter Content | 0.14–0.15% | PASS (0%) | 0.12–0.13% | PASS (0%) |

**Talking Point:** `GSM461180` had a higher proportion of low-quality raw reads (19.90% discarded), which boosted its Q30 base quality by **+4.71%** (79.12% → 83.83%). Post-trim FastQC warnings in *Per base sequence content* (random hexamer priming) and *Sequence Length Distribution* (20–37 bp) are normal for trimmed RNA-seq libraries.

---

## 3. STAR Alignment & `featureCounts` Quantification

Cleaned paired-end reads were aligned to the species-matched *Drosophila melanogaster* **dm6 / BDGP6.32** genome with Ensembl release 109 UCSC annotation (`Drosophila_melanogaster.BDGP6.32.109_UCSC.gtf`), coordinate-sorted, and indexed with `SAMtools`.

| STAR Metric (`Log.final.out`) | GSM461177 (Untreated) | GSM461180 (Treated) |
| :--- | :---: | :---: |
| Input Read Pairs | 1,031,552 | 980,394 |
| **Uniquely Mapped Read Pairs** | **863,352 (83.69%)** | **813,450 (82.97%)** |
| Multi-Mapped (%) | 5.45% | 4.66% |
| Unmapped: Too Many Mismatches | 0.00% | 0.00% |
| Unmapped: Too Short | 5.19% | 6.65% |
| Sorted BAM / BAI Size | 80 MB / 173 KB | 85 MB / 179 KB |

**Strandedness & Raw Counts:** `Subread featureCounts` (v2.1.1) was empirically tested across `-s 0` (unstranded), `-s 1` (forward), and `-s 2` (reverse) in paired-end fragment mode (`-p --countReadPairs`), confirming the libraries are **unstranded (`-s 0`)**. Raw integer counts—never TPM/FPKM—are required for DESeq2's negative binomial model.

---

## 4. Seven-Sample Differential Expression (`DESeq2` v1.50.2)

- **Raw Matrix:** `23,932` FlyBase genes × `7` samples (`deseq2/seven_sample_raw_counts.csv`)
- **Pre-Filtering:** Retained **`8,813` genes** with count `>= 10` in `>= 3` samples
- **Model:** `~ layout + treatment` (`untreated` reference; Wald test; Benjamini–Hochberg FDR)
- **Significant Genes (`padj < 0.05`):** `970` total
- **Significant DEGs (`padj < 0.05` & `|log2FC| >= 1`):** **`209` DEGs** (**`108` upregulated**, **`101` downregulated**)
- **Positive Control (`pasilla` / `ps`, `FBgn0261552`):** `baseMean = 6,045.65`, **`log2FoldChange = -1.774`** (~3.42-fold downregulation), `padj = 1.66 × 10⁻²⁸` — confirming successful RNAi knockdown.

---

## 5. Key Visualizations & Presentation Guide

### 5.1 Raw and Adjusted p-Value Distributions

*Figure 1. Raw Wald test p-values across 8,813 filtered genes. A sharp peak near 0 (~1,190 genes in the first bin) on a flat uniform baseline confirms well-calibrated statistical testing without p-value inflation.*


*Figure 2. Benjamini–Hochberg adjusted p-values (`padj`). Null genes shift toward 1.0 while 970 genes remain significant left of the dashed `padj = 0.05` cutoff.*

### 5.2 Volcano Plot

*Figure 3. Volcano plot (`padj < 0.05`, `|log2FC| >= 1`) showing a balanced response: 108 upregulated genes (top right: `Ant2`, `Ama`, `CG9119`, `Hsp27`, `Sema2a`, `Src64B`, `LpR2`) and 101 downregulated genes (top left: `sesB`, `SPARC`, `Kal1`, `Hml`, `CG3770`, `CG1544`, `gas`, `lncRNA:CR43883`, and target `ps`).*

### 5.3 Top 25 Differentially Expressed Genes Heatmap

*Figure 4. Variance-stabilized (VST) row z-score heatmap of the top 25 DEGs. Hierarchical clustering cleanly separates the 3 treated samples (`GSM461179`–`GSM461181`) from the 4 untreated controls (`GSM461176`–`GSM461178`, `GSM461182`) with reproducible opposing expression blocks.*

### 5.4 Sample Structure: PCA & Sample-to-Sample Distance

*Figure 5. PCA of VST-normalized expression (top 500 variable genes). **PC1 (52% variance)** cleanly separates treatment (`treated` vs. `untreated`), while **PC2 (33% variance)** separates sequencing layout (`SE` vs. `PE`)—directly justifying the `~ layout + treatment` model.*


*Figure 6. Sample-to-sample Euclidean distances confirm primary clustering by treatment and tightest pairwise concordance between paired-end replicates (`GSM461177`/`GSM461178` and `GSM461180`/`GSM461181`), with no severe outlier samples.*

---

## 6. Biological Highlights

1. **Target Confirmation — *pasilla* (`ps`, `FBgn0261552`; `log2FC = -1.77`, `padj = 1.66 × 10⁻²⁸`):** Strongly depleted (~3.42-fold), confirming experimental knockdown and correct contrast direction.
2. **Reciprocal Mitochondrial Translocator Shift — `sesB` (`log2FC = -3.16`) vs. `Ant2` (`log2FC = +2.82`):** Opposite regulation of tandemly duplicated *Drosophila* mitochondrial ADP/ATP carriers (`stress-sensitive B` strongly repressed; `Adenine nucleotide translocase 2` strongly induced), reflecting splicing/transcript-processing disruption at this locus.
3. **Extracellular Matrix & Stress-Response Remodeling:** Repression of secreted matrix/hemocyte genes (`SPARC`, `log2FC = -2.46`; `Hml`, `log2FC = -2.19`) paired with induction of small heat-shock proteins (`Hsp27`, `log2FC = +1.68`; `Hsp23`, `log2FC = +1.46`).
4. **Uncharacterized Loci:** Top uncharacterized genes (`CG3770`, `CG1544`, `CG3168`, `CG15695`, `CG9119`, `lncRNA:CR43883`) are reported conservatively without speculative functional claims.

---

## 7. Key Limitations

- **Subsampled FASTQs vs. Full Counts:** The 2 subsampled paired-end libraries validate local WSL alignment/counting only and are not interchangeable with the 7 full-depth count files.
- **Sample Size & Mixed Layout:** Seven total samples split across SE and PE protocols limit statistical power for small fold changes (`|log2FC| < 1`).
- **Gene-Level vs. Isoform-Level Resolution:** Because *Pasilla* regulates alternative splicing, exon-level analysis (e.g., `DEXSeq`) is needed to detect isoform switches that do not alter total gene counts.
- **Short 37 bp Reads:** Increase multi-mapping (4.66–5.45%) and too-short unmapped rates (5.19–6.65%).

---

## 8. Repository Structure & Software Versions

| Folder | Contents |
| :--- | :--- |
| `scripts/` | Executable Bash and R pipeline scripts |
| `qc_raw/`, `qc_trimmed/` | Raw and post-`fastp` FastQC & `fastp` HTML/JSON reports |
| `bam/` | STAR alignment summary logs (`*Log.final.out`; `.bam`/`.bai` excluded via `.gitignore`) |
| `counts_demo/`, `counts_full/` | Subsampled `featureCounts` outputs and 7 full `.counts` files |
| `deseq2/` | Raw count matrix, metadata, full results, significant DEGs, top-10 up/down CSVs |
| `plots/` | All 6 publication-ready DESeq2 figures |
| `logs/` | Environment tool versions and DESeq2 summary logs |

**Key Software Versions (Ubuntu/WSL Mamba):** `FastQC v0.13.0`, `fastp v1.4.0`, `Subread featureCounts v2.1.1`, `R v4.5.3`, `DESeq2 v1.50.2`, `org.Dm.eg.db v3.22.0`, `ggplot2 v4.0.5`, `pheatmap v1.0.13`.

## 9. References

1. Brooks, A. N., et al. (2011). Conservation of an RNA regulatory map between *Drosophila* and mammals. *Genome Research*, 21(2), 193–202. (GEO: GSE18508).
2. Zenodo Record 6457007: *Drosophila melanogaster* Pasilla RNA-Seq Dataset (`https://zenodo.org/records/6457007`).
3. Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology*, 15(12), 550.
4. Dobin, A., et al. (2013). STAR: ultrafast universal RNA-seq aligner. *Bioinformatics*, 29(1), 15–21.
5. Liao, Y., Smyth, G. K., & Shi, W. (2014). featureCounts: an efficient general purpose program for assigning sequence reads to genomic features. *Bioinformatics*, 30(7), 923–930.
6. Chen, S., et al. (2018). fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics*, 34(17), i884–i890.
