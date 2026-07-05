# ctDNA Aptamer Design Pipeline for Lung Cancer Detection

## Overview
This repository contains the complete in silico pipeline for designing DNA aptamer candidates targeting tumor-enriched circulating tumor DNA (ctDNA) fragment-end motifs in lung cancer patients. The pipeline identifies unique sequence patterns at the ends of tumor-derived cfDNA fragments and designs structured DNA aptamers to capture them from blood plasma, enabling non-invasive early cancer detection.

**Author:** Mirza Muhammad Maroof Baig
**Client:** Sandy Turimella
**Tools:** Python 3.12, ViennaRNA 2.7.2, NUPACK 4.0.1.8, BWA-MEM, samtools, bedtools, RNAcomposer

## Repository Structure
- scripts/ — all pipeline scripts numbered in execution order
- results_summary/ — key output CSV files from each milestone
- docs/ — training material and pipeline documentation

## Top Candidate: APT004
- Target motif: GCTGTATA (21x tumor enrichment)
- Probe: TATACAGC
- Sequence: 5-GCGCGAATTCGCGCGAATTCGTATACAGCCGAATTCGCGCGAATTCGCGC-3
- ViennaRNA MFE: -38.9 kcal/mol
- Probe accessibility: 0.9942 avg unpaired probability
- Binding energy: -9.92 kcal/mol
- Melting temperature: 64 degrees C
- Capture enrichment: 17.5x at 1% ctDNA input

## Capture Simulation Summary
- Top 1 aptamer: 17.50x enrichment, 99.999% specificity
- Top 10 aptamers: 14.25x enrichment, 99.989% specificity
- Top 50 aptamers: 9.20x enrichment, 99.903% specificity
- At 0.1% ctDNA (early detection): 16.20x enrichment with top 10 panel

## Requirements

### Linux/WSL
- Python 3.12
- pip install pandas scipy statsmodels ViennaRNA
- sudo apt install bwa samtools bedtools tabix

### Windows (NUPACK only)
- Python 3.12 from python.org
- NUPACK 4.0.1.8 from github.com/ww-rm/nupack-win/releases
- py -3.12 -m pip install nupack-4.0.1.8-cp312-cp312-win_amd64.whl

### Reference Data
- hg38 reference genome (UCSC Genome Browser)
- Healthy cfDNA: FinaleDB (finaledb.research.cchmc.org)
- Tumor cfDNA: NCBI SRA (SRR33483167, SRR33483183, SRR33483184, SRR33483185)
