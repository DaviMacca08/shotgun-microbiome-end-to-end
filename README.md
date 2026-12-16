Shotgun Metagenomic Analysis: Microbial Profiling and Downstream
Analysis
================

![R](https://img.shields.io/badge/R-Bioconductor-blue)
![Metagenomics](https://img.shields.io/badge/Shotgun-Metagenomics-purple)
![MetaPhlAn](https://img.shields.io/badge/MetaPhlAn-4.1.2-green)
![Status](https://img.shields.io/badge/status-in%20progress-orange)

------------------------------------------------------------------------

# 💼 Bioinformatics Service Demonstration

This repository presents a reproducible **shotgun metagenomic analysis
workflow** for the characterization of microbial communities and their
functional potential from sequencing data.

The project is based on a publicly available human gut microbiome
dataset and implements a modular workflow covering taxonomic profiling,
microbial diversity and differential abundance analysis, with additional
functional profiling and downstream analyses in development.

**Main analytical objectives:**

- Characterization of gut microbial communities.
- Assessment of within-sample and between-sample diversity.
- Identification of taxa associated with ulcerative colitis.
- Functional profiling of microbial communities.
- Integration of taxonomic and functional results.
- Reproducible processing, statistical analysis and visualization.

------------------------------------------------------------------------

# 📊 Case Study

**Organism:** Homo sapiens

**Biological system:** Human gut microbiome (fecal samples)

**Cohort:** 42 samples (23 Healthy controls and 19 ulcerative colitis
samples)

**Experimental groups:** Healthy and ulcerative colitis (UC)

**Sequencing approach:** Shotgun metagenomic sequencing

**Public dataset:** NCBI BioProject PRJNA759642

**Source study:** Zuo et al. (2022), *Scientific Reports*. DOI:
10.1038/s41598-022-07995-7

The dataset originates from a study investigating gut microbiome
signatures associated with pediatric ulcerative colitis using both 16S
rRNA and shotgun metagenomic sequencing.

------------------------------------------------------------------------

# 🧬 Biological Context

Shotgun metagenomic sequencing provides a culture-independent approach
for characterizing microbial communities by sequencing the total DNA
present in a biological sample. Unlike 16S rRNA gene amplicon
sequencing, which targets a specific phylogenetic marker, shotgun
sequencing captures genomic fragments from the microbial community,
enabling taxonomic profiling at higher resolution and the investigation
of microbial functional potential.

The analysis of shotgun metagenomic data requires consideration of
several characteristics that distinguish these datasets from
conventional bulk transcriptomic data.

In particular:

- sequencing depth can vary substantially between samples
- microbial abundance profiles are sparse, with many taxa detected at
  low abundance or not detected
- microbial abundance data are compositional
- taxonomic features can differ substantially in prevalence and
  abundance
- sequencing depth and technical variation can influence observed
  community structure
- taxonomic and functional profiles require appropriate normalization
  and statistical approaches

The pipeline therefore separates **sequencing quality assessment,
taxonomic profiling, ecological characterization and statistical
testing** into distinct analytical stages.

The workflow begins with quality assessment of the input FASTQ files and
proceeds through marker-gene-based taxonomic profiling using MetaPhlAn,
followed by integration of the resulting abundance profiles with sample
metadata.

The resulting data are used to characterize:

- microbial taxonomic composition at species level
- within-sample diversity
- between-sample community structure
- condition-associated differences in microbial abundance
- microbial functional potential through downstream functional profiling

The use of shotgun metagenomic sequencing provides a broader
characterization of microbial communities compared with targeted 16S
rRNA gene sequencing. By capturing genomic information beyond a single
phylogenetic marker, this approach also enables the investigation of
microbial genes and metabolic pathways, providing complementary
taxonomic and functional perspectives on microbiome composition.

------------------------------------------------------------------------

# 📌 Analytical Framework

The workflow is organized into independent analytical modules.

**FASTQ data → quality control → taxonomic profiling → microbiome data
integration → diversity analysis → differential abundance → functional
profiling → downstream analysis**

## Sequencing Quality Control

Raw sequencing quality was assessed using:

- **FastQC** for sample-level quality assessment.
- **MultiQC** for aggregated quality reporting.

The QC stage was used to evaluate sequencing quality and identify
potential technical issues before downstream analysis.

## Taxonomic Profiling

Microbial taxonomic profiling is performed using **MetaPhlAn 4.1.2**.

The workflow uses the MetaPhlAn database:

`mpa_vJun23_CHOCOPhlAnSGB_202403`

The script `run_metaphlan_kaggle` was executed on **Kaggle**, using the
platform’s computational environment to process the 42 samples.

MetaPhlAn estimates microbial taxonomic composition through marker-gene
profiling, generating species-level relative abundance profiles and
associated read statistics.

The resulting profiles are integrated with sample metadata to support
downstream ecological and statistical analyses.

## Microbiome Data Integration

Taxonomic profiles and sample metadata are integrated into structured R
objects using **phyloseq**.

------------------------------------------------------------------------

# 📈 Diversity Analysis

## Alpha Diversity <img src="https://img.shields.io/badge/Status-completed-success"/>

Alpha diversity is used to characterize microbial diversity within
individual samples.

The analysis includes:

- Shannon diversity index.
- Comparison between Healthy and UC samples.
- Covariate-adjusted statistical analysis.
- Sequencing-depth sensitivity assessment, including repeated
  rarefaction.

## Beta Diversity <img src="https://img.shields.io/badge/Status-completed-success"/>

Beta diversity is used to characterize differences in microbial
community composition between samples.

The analysis is based on **Bray-Curtis dissimilarity** and includes:

- Principal Coordinates Analysis (PCoA).
- PERMANOVA adjusted for age and gender.
- Homogeneity of multivariate dispersion testing.
- Multiple Regression on distance Matrices (MRM).
- Sensitivity analyses.

------------------------------------------------------------------------

# 📊 Differential Abundance Analysis

<img src="https://img.shields.io/badge/Status-in%20progress-orange"/>

Differential abundance analysis aims to identify microbial species
associated with ulcerative colitis compared with healthy controls.

The statistical workflow is based on **edgeR** and includes:

- Species-level feature filtering.
- TMM normalization.
- Exploratory analysis of normalized data.
- Negative-binomial statistical modeling.
- Differential abundance testing.
- Benjamini–Hochberg FDR correction.
- Volcano plots and heatmaps.

Results are interpreted considering the compositional nature of
microbiome sequencing data and the characteristics of MetaPhlAn-derived
taxonomic profiles.

------------------------------------------------------------------------

# Functional Profiling and Downstream Analysis

<img src="https://img.shields.io/badge/Status-in%20progress-orange"/>

The next analytical stage will focus on microbial functional
characterization using **HUMAnN**.

Planned analyses include:

- Functional pathway profiling.
- Gene family abundance characterization.
- Comparison of microbial functional profiles between Healthy and UC
  samples.
- Integration of taxonomic and functional results.
- Biological interpretation of disease-associated microbial signatures.

------------------------------------------------------------------------

# Analysis Status

| Analysis                       | Status      |
|:-------------------------------|:------------|
| Beta diversity                 | Completed   |
| Alpha diversity                | Completed   |
| Differential abundance         | In progress |
| HUMAnN and downstream analyses | In progress |

This section will be updated as additional analytical modules are
implemented.

------------------------------------------------------------------------

# Reproducibility

The project follows a modular and reproducible workflow.

- R-based downstream statistical analyses.
- Environment management using **renv**.
- Centralized configuration and utility functions.
- Structured storage of intermediate objects and analytical results.
- Reproducible visualizations and statistical outputs.
- Documentation of software versions and session information.

------------------------------------------------------------------------

# 📁 Project Structure

``` text
Metagenomics_shotgun_project/
├── data/
│   ├── metadata/
│   └── raw FASTQ files (not versioned)
│
├── results/
│   ├── fastqc/
│   ├── multiqc/
│   ├── plots/
│   │   └── Analysis-specific visualization outputs
│   │
│   ├── objects/
│   │   └── Generated analytical summaries and RDS objects
│   │
│   ├── tables/
│   │   └── Generated analytical summaries and RDS objects
│   │
│   └── log/
│       └── Execution logs and reproducibility information
│
├── scripts/
│   ├── 01_prepareData
│   ├── 02_beta_diversity
│   └── 03_alpha_diversity
│
├── scripts_bash/
│   ├── download_shotgun_fastq.sh
│   ├── qc_shotgun.sh
│   ├── check_fastq_completeness.sh
│   └── run_metaphlan_kaggle.sh
│
├── Setup_Environment/
│   ├── 00_paths.R
│   ├── 01_environment.R
│   ├── 02_io_helpers.R
│   ├── 03_seed.R
│   ├── 04_config_shotgun.R
│   └── setup.R
│
├── README.md
├── Metagenomic_shotgun_PRJNA759642.Rproj
├── renv.lock
└── LICENSE.txt
```

------------------------------------------------------------------------

# 📚 References

- Zuo W, Wang B, Bai X, Luan Y, Fan Y, Michail S, Sun F. (2022). **16S
  rRNA and metagenomic shotgun sequencing data revealed consistent
  patterns of gut microbiome signature in pediatric ulcerative
  colitis.** *Scientific Reports*. DOI: 10.1038/s41598-022-07995-7.

- Blanco-Míguez A, Beghini F, Cumbo F, et al. (2023). **Extending and
  improving metagenomic taxonomic profiling with uncharacterized species
  using MetaPhlAn 4.** *Nature Biotechnology*, 41, 1633–1644.

- Franzosa EA, McIver LJ, Rahnavard G, et al. (2018). **Species-level
  functional profiling of metagenomes and metatranscriptomes.** *Nature
  Methods*, 15, 962–968.

------------------------------------------------------------------------

# 🛠 Tools and Resources

**Sequencing quality control** - FastQC - MultiQC

**Taxonomic profiling** - MetaPhlAn 4.1.2 -
mpa_vJun23_CHOCOPhlAnSGB_202403 database

**Microbiome data analysis** - R - phyloseq - vegan - ecodist

**Statistical analysis** - edgeR - limma

**Functional profiling** - HUMAnN (planned)

**Visualization** - ggplot2 - ComplexHeatmap - pheatmap

**Data resources** - NCBI Sequence Read Archive (SRA) - European
Nucleotide Archive (ENA) - BioProject PRJNA759642

------------------------------------------------------------------------

# 📬 Contact

For questions, collaborations, or bioinformatics consulting inquiries:

**Davide Maccarrone**

- GitHub: <https://github.com/DaviMacca08>
- LinkedIn: <https://www.linkedin.com/in/davidemaccarrone>
- Email: <davide_maccarrone@icloud.com>
