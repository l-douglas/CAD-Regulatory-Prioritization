# Integrative Computational Framework for Prioritizing Noncoding Regulatory Variants in Coronary Artery Disease

## Project Overview

This project aims to develop a reproducible computational genomics framework for prioritizing coronary artery disease (CAD)-associated noncoding variants with putative regulatory effects in endothelial cells and identifying candidate target genes.

The project integrates genetic fine-mapping evidence with regulatory annotations, chromatin accessibility, histone modification data, enhancer–gene predictions, and expression quantitative trait loci (eQTL) evidence. The goal is to develop a transparent, tiered evidence framework for prioritizing candidate variant–gene relationships.

This is an eight-week computational research project. It does not include experimental validation or the development of a machine-learning model.

## Research Objectives

1. Identify noncoding variants from published CAD fine-mapping results.
2. Harmonize variant genomic coordinates and genome-build information.
3. Annotate variants using endothelial-cell regulatory evidence.
4. Integrate regulatory annotations with candidate enhancer–gene links and eQTL evidence.
5. Develop a tiered framework for prioritizing variant–gene relationships.
6. Document results, limitations, and opportunities for future experimental validation.

## Planned Data Sources

| Data source | Planned use |
|---|---|
| Aragam et al. (2022) CAD fine-mapping results | Starting set of CAD-associated variants |
| TeloHAEC ATAC-seq peaks (GEO: GSE210489) | Chromatin accessibility evidence |
| TeloHAEC H3K27ac ChIP-seq peaks (GEO: GSE210491) | Putative active regulatory-region evidence |
| ENCODE SCREEN candidate cis-regulatory elements (cCREs) | Broader regulatory annotation |
| Published TeloHAEC Activity-by-Contact (ABC) predictions | Candidate enhancer–gene links |
| Hodonsky et al. (2024) coronary-artery eQTL evidence | Support for candidate target genes |
| GWAS/eQTL colocalization evidence, where feasible | Assessment of shared genetic signals |

These are planned sources; file availability, metadata, genome builds, and compatibility will be checked before integration.

## Planned Workflow

1. **Data inventory:** Acquire, document, and inspect the source datasets and their metadata.
2. **Variant harmonization:** Identify noncoding variants and standardize genomic coordinates.
3. **Regulatory annotation:** Overlap variants with endothelial-cell ATAC-seq, H3K27ac, and ENCODE SCREEN annotations.
4. **Variant–gene linking:** Integrate ABC predictions and relevant eQTL evidence.
5. **Colocalization:** Incorporate published or otherwise feasible GWAS/eQTL colocalization evidence.
6. **Prioritization:** Apply a transparent, tiered evidence framework to candidate variant–gene relationships.
7. **Interpretation:** Summarize findings, limitations, and potential future validation strategies.

## Scope and Limitations

The core project focuses on computational integration and prioritization. It does not include raw sequencing read processing, new genome-wide eQTL mapping, experimental validation, comprehensive multi-cell-type analysis, or machine-learning model development.

Potential extensions, depending on time and data availability, include GTEx V8 evidence, transcription-factor motif analysis, and enrichment analyses.

## Project Structure

- `config/` — Analysis configuration files and parameters.
- `data/raw/` — Original input data, preserved without modification.
- `data/external/` — External reference datasets.
- `data/interim/` — Intermediate files generated during processing.
- `data/processed/` — Curated and analysis-ready datasets.
- `docs/` — Project documentation and methodological notes.
- `environment/` — Software and system environment records.
- `logs/` — Execution logs.
- `results/figures/` — Generated figures.
- `results/tables/` — Generated tables.
- `scripts/` — Analysis scripts organized by workflow stage.
- `tests/` — Tests for pipeline components and data-processing functions.

Large datasets and generated outputs are excluded from version control by the repository's `.gitignore` rules. Their provenance, metadata, and reproducibility information should be documented separately.

## Reproducibility and Software

The primary computational environment is Ubuntu 24.04 under WSL2. The project uses R 4.5.2 and Python 3.12.3, with `renv` for R package dependency management and a Python virtual environment for Python dependencies.

- `renv.lock` records the R package environment.
- `environment/python_requirements.txt` records Python package versions.
- `environment/system_info.txt` documents relevant system and software details.
- Git tracks scripts, configuration, documentation, and environment specifications.

System-level tools, external datasets, genome builds, and reference resources must also be documented because they are not fully captured by the R lockfile.

## Current Status

The repository structure and initial software environment have been established. Project-specific R package management has been initialized with `renv`.

Data acquisition, dataset inspection, variant harmonization, regulatory annotation, and downstream analyses have not yet begun.
