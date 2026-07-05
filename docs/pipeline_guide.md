# ctDNA Aptamer Design Pipeline for Lung Cancer Detection

## 1. What This Pipeline Does
This pipeline takes raw DNA sequencing data from lung cancer patient blood samples and finds short sequence patterns (motifs) that appear more often at the ends of cancer-derived DNA fragments than healthy DNA fragments, designs DNA aptamer molecules that bind to these motifs, predicts their 3D structure and binding properties, and simulates how well the aptamer panel would enrich cancer DNA from a blood sample.

## 2. Background Concepts

### What is ctDNA?
When cancer cells die they release DNA fragments into the bloodstream called circulating tumor DNA (ctDNA). In early-stage cancer, ctDNA makes up only about 0.1-1% of total cell-free DNA in blood. Detecting and enriching this tiny fraction is the key challenge.

### What are fragment-end motifs?
Cancer-derived DNA fragments tend to break at different positions in the genome compared to healthy cell fragments. The sequences at the ends of cancer fragments have distinct patterns called fragment-end motifs.

### What are aptamers?
Aptamers are short single-stranded DNA molecules (30-60 nucleotides) that fold into specific 3D shapes and bind tightly to target sequences. They work like molecular fishing hooks designed to grab specific DNA fragments from a complex mixture.

### What is a stem-loop aptamer?
The aptamers in this pipeline use a stem-loop architecture. The STEM is a stable double-stranded region formed by GC-rich flanking sequences. The LOOP contains the probe sequence which is the reverse complement of the target motif. The loop is exposed and free to bind its target while the stem provides structural stability.

## 3. Data Requirements

### Input Data
- Tumor cfDNA: WGS sequencing data in FASTQ or SRA format
- Healthy cfDNA: fragment coordinate files from FinaleDB or similar public databases
- Reference genome: hg38

### Data Used in This Project
- 4 lung cancer patient samples from NCBI SRA: SRR33483167, SRR33483183, SRR33483184, SRR33483185
- Healthy reference: EE85757 from FinaleDB (Jiang et al. 2015)
- Reference genome: hg38

## 4. Environment Setup

### Linux/WSL
Install tools: sudo apt install bwa samtools bedtools tabix
Install Python packages: pip install pandas scipy statsmodels ViennaRNA
Verify ViennaRNA: python3 -c "import RNA; print(RNA.__version__)"

### Windows (for NUPACK only)
Install Python 3.12 from python.org
Download nupack-4.0.1.8-cp312-cp312-win_amd64.whl from github.com/ww-rm/nupack-win/releases
Install: pip install nupack-4.0.1.8-cp312-cp312-win_amd64.whl

## 5. Pipeline Steps

### Step 1: Alignment (done once, not in scripts folder)
Align tumor FASTQ to hg38 using BWA-MEM, sort and index with samtools.
Filter quality reads (MAPQ >= 30) and remove PCR duplicates using samtools markdup.
Extract fragment end positions using awk and bedtools getfasta.

### Step 2: 01_kmer_enrichment.py
Tests every possible 4-8 letter sequence pattern and finds which appear significantly more in tumor vs healthy fragments using Fisher exact test and Benjamini-Hochberg FDR correction.
Filters: fold enrichment > 4x, tumor count >= 5, FDR q-value < 0.05.
Output: ranked_motifs_final.csv (576 significant motifs)

### Step 3: 02_specificity_analysis.py
Validates top 50 motifs against healthy cfDNA frequency (threshold < 0.5%) and human genome background (threshold < 0.1%).
Output: milestone5_prioritized_final.csv (50 validated motifs)

### Step 4: 03_motif_clustering.py
Groups overlapping motifs to remove redundancy. Two motifs are clustered if one contains the other as substring or they share 4+ overlapping nucleotides.
Output: milestone5_clusters.csv (28 consensus clusters)

### Step 5: 04_aptamer_design.py (Linux/WSL)
Designs stem-loop aptamers for all 50 motifs in three sizes: 30nt, 40nt, 50nt.
Scaffold: left flank + probe (reverse complement of motif) + right flank (reverse complement of left).
Flank template: GCGCGAATTCGCGCGAATTCGCGC
Uses ViennaRNA to predict secondary structure, MFE, ensemble free energy.
Output: aptamer_all_final.csv (150 aptamers)

### Step 6: 05_nupack_binding_energy.py (Windows)
Run with: py -3.12 05_nupack_binding_energy.py
Calculates duplex MFE between each probe and its target motif at 37 degrees C.
Output: nupack_binding.csv

### Step 7: 06_nupack_base_pair_probabilities.py (Windows)
Run with: py -3.12 06_nupack_base_pair_probabilities.py
Calculates per-nucleotide unpaired probability for probe region of top 10 aptamers.
Values close to 1.0 mean fully accessible. Values close to 0.0 mean buried in stem.
Output: nupack_bpp.csv

### Step 8: 07_temperature_stability.py (Linux/WSL)
Calculates MFE and fraction folded at 4, 25, 37, 42, 55, 65 degrees C for all 10 aptamers.
Output: temperature_stability.csv

### Step 9: 08_melt_curve.py (Linux/WSL)
Generates full melt curve from 4 to 100 degrees C in 1 degree steps.
Calculates melting temperature (Tm) for each aptamer.
Output: melt_curve.csv, melting_temperatures.csv

### Step 10: 09_complex_analysis.py (Linux/WSL)
ViennaRNA cofold analysis of full aptamer sequence with its target motif.
Calculates complex MFE and interaction energy (cost of opening loop to bind target).
Output: complex_analysis.csv

### Step 11: 10_nupack_temp_duplex.py (Windows)
Run with: py -3.12 10_nupack_temp_duplex.py
NUPACK duplex binding energy at 4, 25, 37, 42, 55, 65 degrees C.
Output: nupack_temp_duplex.csv

### Step 12: 11_suboptimal_structures.py (Linux/WSL)
Enumerates alternative conformations within 5 kcal/mol of MFE.
Checks whether probe sits in accessible loop in the dominant conformation.
Output: suboptimal_structures.csv

### Step 13: 12_nupack_ionic_strength.py (Windows)
Run with: py -3.12 12_nupack_ionic_strength.py
Compares binding energy at default (1M NaCl) vs physiological (150mM NaCl) ionic conditions.
Output: nupack_ionic.csv

### Step 14: 13_capture_simulation.py (Linux/WSL)
Simulates aptamer-based ctDNA enrichment using motif presence in 21bp fragment end sequences.
Evaluates panel sizes 1, 5, 10, 20, 50 aptamers.
Simulates different pre-capture ctDNA fractions (0.1% to 10%).
Generates cumulative capture curve and ROC-style analysis.
Output: capture_simulation.csv, cumulative_capture_curve.csv, roc_analysis.csv

## 6. Key Results

### Top Motif: GCTGTATA
- Fold enrichment: 21x (tumor vs healthy)
- Healthy cfDNA frequency: 0.001%
- Genome background: 0.022%

### Top Aptamer: APT004
- Target motif: GCTGTATA
- Probe sequence: TATACAGC
- Full 50nt sequence: GCGCGAATTCGCGCGAATTCGTATACAGCCGAATTCGCGCGAATTCGCGC
- ViennaRNA MFE at 37C: -38.9 kcal/mol
- NUPACK MFE at 37C: -29.24 kcal/mol
- Probe accessibility: 0.9942 average unpaired probability
- Binding energy: -9.92 kcal/mol
- Binding at 150mM NaCl: -8.41 kcal/mol
- Melting temperature: 64 degrees C
- Interaction energy: 2.1 kcal/mol (lowest among top 10)
- 3D dimensions: 24.08 x 79.18 x 29.81 Angstroms
- Capture enrichment: 17.5x at 1% ctDNA input

### Capture Simulation Results
- Top 1 aptamer: 17.50x enrichment, 99.999% specificity, 0.021% sensitivity
- Top 10 aptamers: 14.25x enrichment, 99.989% specificity, 0.181% sensitivity
- Top 50 aptamers: 9.20x enrichment, 99.903% specificity, 0.973% sensitivity
- At 0.1% ctDNA (very early stage): 16.20x enrichment with top 10 panel

## 7. Limitations
- Tumor data is single-end 75bp sequencing so fragment length filtering (120-140bp) was not possible
- Healthy controls are from FinaleDB and not matched to the tumor patient cohort
- MEME suite was not used for motif clustering due to installation constraints
- NUPACK runs on Windows only and is not compatible with Linux/WSL
- All results are purely computational and experimental validation is required
- Capture simulation uses binary motif matching so real aptamer binding would also capture partial matches

## 8. Contact
Mirza Muhammad Maroof Baig
Freelance Bioinformatician
GitHub: github.com/maroofb88
