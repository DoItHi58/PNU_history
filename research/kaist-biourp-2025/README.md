# KAIST BioURP 2025: Upf1-Depleted Neuro-2A RNA-seq Analysis

## Overview

This project documents my KAIST summer BioURP work on transcriptomic changes in Upf1-depleted Neuro-2A cells. The analysis focused on building and documenting an RNA-seq workflow, identifying differentially expressed genes, and interpreting the result in relation to NMD activity, autophagy, and aging-related mechanisms.

## Role

- Organized the RNA-seq analysis workflow from public sequencing data to gene-level interpretation.
- Performed QC, pseudoalignment, count aggregation, normalization, batch correction, DEG analysis, and functional interpretation.
- Prepared presentation materials explaining the biological question, analysis logic, and key findings.

## Methods / Tools

- FastQC
- Kallisto
- R / Bioconductor
- RUVSeq, NOISeq, DESeq2
- DAVID / over-representation analysis

## Key Notes

- Condition of interest: Upf1 knockdown / depletion in mouse Neuro-2A cells
- Organism: mouse
- Analysis direction: transcriptome-level effect of reduced NMD activity
- Working interpretation: reduced NMD activity may be linked with downregulation of autophagy-related genes and conserved aging-related mechanisms

## Files

- [pipeline-notes.md](pipeline-notes.md): original detailed pipeline notes from the earlier version of this repository

## Next Curation Tasks

- Add a short figure summary of the final DEG and enrichment results.
- Add only shareable presentation exports after checking lab/publication constraints.
- Separate analysis code from environment-specific absolute paths before publishing executable scripts.
