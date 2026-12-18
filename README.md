# c00465137_Lab-Report

## Author
<p> Maria Josephine
<p> 200465137
<p> School of Biomedical, Nutritional and Sport Sciences,
<p> Newcastle University

## Process
<p> Data is downloaded and processed with R provided in the Practical_08 RNASeq_real rstudio file embedded in this repository. All file paths are relative to this directory.

## Data
<p> Reference transcriptome is downloaded from Gencode - mouse transcriptome rel M31 (October 2022).
<p> RNA-Seq experiment is found on GEO: GSE116583 - references to the SRA sample IDs can be found therein (or documented below). FASTQ format data for the sequencing reads were downloaded using sra-tools (fastq-dump v2.8.0) on 2022-09-26.
<p> Read data from SRA was quantified against the reference transcriptome from Gencode using Salmon (v1.9.0). Salmon writes output to results/counts/${sample}.

## Software
<p> RStudio and R programming language v4.6.2 was utilised for analysis of this dataset.</p>
