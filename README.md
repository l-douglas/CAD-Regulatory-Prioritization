# Integrative Computational Framework for Prioritizing Noncoding Regulatory Variants in Coronary Artery Disease

## Project Status and Scope

## Project Status and Scope

This repository contains the computational workflow and supporting outputs developed for an integrative analysis of coronary artery disease (CAD)-associated noncoding regulatory variants and their potential target genes.

The completed workflow combines CAD fine-mapping data, endothelial ATAC-seq and H3K27ac regulatory annotations, coronary artery eQTL summary statistics, regional CAD GWAS associations, variant-mapping assessments, and Bayesian colocalization analyses. These evidence sources were integrated through a tiered prioritization framework to evaluate candidate variant–gene relationships.

The analysis characterized 1,514 CAD fine-mapped variants, identifying 172 with overlap in at least one endothelial regulatory annotation. A focused set of 20 candidate regulatory variants was subsequently selected for integrated assessment, yielding 410 candidate variant–gene relationships. These relationships were classified into four Strong, 31 Moderate, and 375 Weak prioritization categories based on the combined genetic, endothelial regulatory, and expression-based evidence.

Focused Bayesian colocalization analyses were also performed for seven selected gene–region relationships to evaluate evidence for shared CAD and coronary artery eQTL signals. These analyses included sensitivity assessments across alternative shared-association prior settings and were used to refine the interpretation of selected candidates.

The repository includes source scripts, processed datasets, supporting quality-control summaries, selected figures, and project documentation. Large intermediate datasets and certain external source files may not be included in the accompanying project package; their locations and roles are documented where applicable.

The progress package excludes two large intermediate datasets that are retained in the full project archive:

- `data/interim/colocalization/coloc_ready_associations.tsv` — filtered GWAS/eQTL association dataset prepared for colocalization analysis.
- `data/interim/regional_gwas_eqtl/regional_gwas_eqtl_associations.tsv` — integrated regional GWAS/eQTL association dataset.

These files are not required to review the documented workflow and are omitted to keep the progress package manageable. Their corresponding generation and processing steps are documented in the relevant script entries.

## Software Requirements and Reproducibility
- **R version:** 4.5.2
- **Package management:** R package environment managed with `renv`.
- **Working directory:** Scripts should be run from the project working directory.
- **Environment documentation:** System configuration and package information are provided under `environment/` and in `renv.lock`.

## 01 — Data Inventory

### `01_inventory_files.R`
- **Purpose:** Recursively inventory project data files across the raw, external, interim, and processed data directories.
- **Inputs:** `data/raw/`, `data/external/`, `data/interim/`, and `data/processed/`.
- **Output:** `results/tables/data_inventory.csv`.
- **Status:** Complete; supporting utility / QC.
- **Description:** Recursively inventories files in the project's raw, external, interim, and processed data directories. Records project-relative paths, filenames, extensions, file sizes, and modification times. This is a file-level inventory based on file metadata; it does not inspect dataset contents or modify source files.

### `02_characterize_credible_sets.R`
- **Purpose:** Import, clean, and validate the Aragam et al. (2022) CAD fine-mapping workbook.
- **Input:** `data/raw/credible_sets_only.xlsx`.
- **Outputs:**
  - `data/processed/fine_mapped_regions_clean.csv`
  - `data/processed/credible_sets_clean.csv`
  - `results/tables/region_variant_reconciliation.csv`
- **Status:** Complete; core data preparation.
- **Description:** Imports and cleans the region-level and variant-level fine-mapping tables, validates region identifiers and posterior inclusion probabilities (PPA), and reconciles supplied credible-set variant counts against reported region-level counts. Retains all supplied variant records without PPA-based or biological filtering.


## 02 — Variant Harmonization

### `01_audit_variant_ids.R`
- **Purpose:** Audit variant identifiers in the cleaned Aragam et al. (2022) CAD credible sets before coordinate mapping.
- **Input:** `data/processed/credible_sets_clean.csv`.
- **Output:** `results/tables/variant_id_audit.csv`.
- **Status:** Complete; supporting QC.
- **Description:** Audits identifier completeness, format, uniqueness, and FGWAS region coverage in the cleaned CAD credible sets. Distinguishes standard rsID-format identifiers from nonstandard position-based identifiers and parses the latter into chromosome, position, REF, and ALT fields for inspection.
- **Notes:** Parsing position-based identifiers does not independently verify their genome assembly or coordinate accuracy.

### `02_map_rsids_grch37_v3_updated.R`
- **Purpose:** Map CAD credible-set variants to GRCh37 coordinates and generate a primary-chromosome mapping table for downstream regulatory annotation.
- **Input:** `data/processed/credible_sets_clean.csv`.
- **Outputs:**
  - `data/interim/ensembl_grch37_raw/`
  - `data/processed/variant_mappings_grch37.csv`
  - `data/processed/variant_mappings_grch37_primary.csv`
  - `results/tables/variant_mapping_qc.csv`
  - `results/tables/rsid_identifier_reconciliation.csv`
- **Status:** Complete; core data preparation.
- **Description:** Maps standard rsID identifiers to GRCh37 genomic coordinates using the Ensembl GRCh37 REST API. Reconciles identifiers through direct Ensembl matches and synonyms, with additional dbSNP merge-history resolution for eligible unresolved identifiers. Parses position-based identifiers directly and combines the resulting records into a comprehensive mapping inventory. Generates a separate primary-chromosome mapping table for downstream analysis, alongside identifier-reconciliation and mapping quality-control summaries.
- **Notes:** The complete mapping inventory preserves alternate and patch-sequence records, while the primary-chromosome table is intended to provide a more restricted set of mappings for downstream analyses. Insertion-style records with End = Start - 1 are retained in their original representation. This workflow establishes and assesses GRCh37 mappings; it does not convert coordinates to hg38.

## 03 - Regulatory Annotation

### `01_regulatory_data_inventory.R`
- **Purpose:** Inventory locally available regulatory datasets and supporting reference resources.
- **Inputs:** `data/raw/regulatory/`, `data/external/`, and `data/interim/regulatory/`.
- **Output:** `results/tables/regulatory_file_inventory.csv`.
- **Status:** Complete; supporting QC utility.
- **Description:** Recursively inventories available files, recording file paths, names, sizes, and modification times. Assigns dataset categories based on directory paths to summarize the regulatory and reference resources available to the project.
- **Notes:** Provides a file-level inventory rather than validating dataset contents or biological suitability.

### `02_characterize_atac_peaks.R`
- **Purpose:** Characterize processed MACS2 ATAC-seq peak calls from six untreated, parental TeloHAEC samples.
- **Input:** `data/raw/regulatory/telohaec_atac/peaks/*.txt.gz`.
- **Outputs:**
  - `results/tables/atac_peak_summary.csv`
  - `results/tables/atac_chromosome_distribution.csv`
- **Dependencies:** Base R and `ggplot2`.
- **Status:** Complete; supporting characterization and QC.
- **Description:** Characterizes processed MACS2 ATAC-seq peak calls from six untreated, parental TeloHAEC samples. Summarizes peak counts, chromosome distributions, coordinate ranges, and basic coordinate and statistical-field quality-control metrics, including checks of reported peak lengths and summit positions.
- **Notes:** Samples are assigned to preparation groups, not biological conditions. This script characterizes individual peak calls; consensus interval generation is performed separately.

### `03_compare_atac_peak_reproducibility.R`
- **Purpose:** Evaluate pairwise reproducibility of MACS2 ATAC-seq peak calls across six untreated, parental TeloHAEC samples and construct consensus accessibility intervals.
- **Inputs:** Six processed MACS2 peak files from `data/raw/regulatory/telohaec_atac/peaks/`.
- **Outputs:**
  - `data/processed/atac_consensus_intervals.tsv`
  - `data/processed/atac_consensus_peak_support.tsv`
  - `results/figures/atac_jaccard_similarity.png`
- **Dependencies:** `GenomicRanges`, `IRanges`, `igraph`, `ggplot2`, `dplyr`, `tidyr`, and `patchwork`.
- **Status:** Complete; core regulatory data preparation with supporting reproducibility analysis.
- **Description:** Evaluates pairwise peak overlap, reciprocal overlap, genomic-coverage similarity, and summit correspondence across samples. Constructs consensus regions by grouping cross-sample summits within 200 bp, identifying connected components, and applying a maximum 200-bp summit-span constraint. Generates region-level sample-support annotations and retains the contributing individual peaks.
- **Notes:** Samples are assigned to preparation groups, not biological conditions. The 200-bp maximum summit span is an analytical parameter, and sample-support categories describe observed reproducibility rather than statistical confidence.

### `04_characterize_h3k27ac_peaks.R`
- **Purpose:** Characterize processed MACS2 H3K27ac ChIP-seq peak calls from four untreated, parental TeloHAEC samples and generate sample-support interval annotations.
- **Input:** `data/raw/regulatory/telohaec_h3k27ac/peaks/*.txt.gz`.
- **Outputs:**
  - `data/processed/h3k27ac_atomic_intervals.tsv`
  - `data/processed/h3k27ac_consensus_intervals.tsv`
- **Status:** Complete; core regulatory data preparation with supporting QC.
- **Description:** Evaluates peak counts, chromosome distributions, coordinate integrity, peak widths, MACS2 signal characteristics, pairwise overlap, genomic-coverage similarity, and summit correspondence. Constructs non-overlapping atomic genomic intervals with sample-support annotations and merges adjacent intervals sharing identical support patterns.
- **Notes:** The four ChIP-seq samples are assigned to preparation groups, not biological conditions. Associated INPUT control metadata are provided for reference but the INPUT peak files are not incorporated into the downstream analysis. Coordinates are retained as one-based, closed genomic intervals.

### `05_prepare_variant_overlap_inputs.R`
- **Purpose:** Classify CAD credible-set variants by allele structure and prepare genomic coordinates for overlap with endothelial regulatory intervals.
- **Input:** `data/processed/variant_mappings_grch37_primary.csv`.
- **Output:** `data/processed/variant_overlap_input.tsv`.
- **Status:** Complete; core variant-coordinate preparation and QC.
- **Description:** Classifies mapped variants using Ensembl allele strings or explicit REF/ALT representations, distinguishing SNPs, MNVs, insertions, and deletions. Prepares overlap coordinates using variant-class-specific rules, including breakpoint representations for anchored and unanchored insertions. Preserves original mapped coordinates and records the method used to prepare each variant for overlap analysis.
- **Notes:** Uses GRCh37 coordinates with one-based, closed interval conventions. Variants that cannot be assigned valid overlap coordinates are retained but marked as unresolved. Final validation confirms 1,514 unique variants, with 1,504 overlap-ready and 10 unresolved.

### `06_annotate_regulatory_overlaps.R`
- **Purpose:** Annotate CAD credible-set variants for overlap with TeloHAEC ATAC-seq and H3K27ac consensus intervals.
- **Inputs:**
  - `data/processed/variant_overlap_input.tsv`
  - `data/processed/atac_consensus_intervals.tsv`
  - `data/processed/h3k27ac_consensus_intervals.tsv`
- **Outputs:**
  - `results/tables/variant_atac_interval_overlaps.tsv`
  - `results/tables/variant_h3k27ac_interval_overlaps.tsv`
  - `results/tables/variant_regulatory_overlap_summary.tsv`
  - `results/tables/regulatory_overlap_qc.tsv`
- **Dependencies:** `data.table`.
- **Status:** Complete; core regulatory overlap annotation and QC.
- **Description:** Intersects overlap-ready CAD variants with ATAC-seq and H3K27ac consensus intervals, separately handling ordinary reference intervals and insertion breakpoints. Summarizes interval matches and per-sample support, including support across the two sample preparation groups. Combines the results into a unified variant-level summary that distinguishes variants overlapping both datasets, either dataset alone, neither dataset, and variants that could not be evaluated.
- **Notes:** Retains all 1,514 CAD variants in the unified summary, distinguishing zero observed overlap from unresolved coordinates. Final QC reconciles 119 variants with ATAC-seq overlap, 116 with H3K27ac overlap, and 63 with overlap in both datasets. Sample groups represent preparation groups rather than biological conditions.

## 04 - Variant-Gene Linking

### `07_eqtl_variant_inventory.R`
- **Purpose:** Inventory and characterize the Hodonsky et al. (2024) UVA coronary artery mixQTL summary statistics and assess their coverage of CAD fine-mapping variants.
- **Inputs:**
  - `data/external/hodonsky_2024/UVA_coronary_mixQTL_sumstats_by_chromosome/`
  - `data/processed/credible_sets_clean.csv`
  - `data/processed/variant_mappings_grch37.csv` (exploratory downstream inspection)
- **Outputs:**
  - `results/tables/eqtl_file_inventory.csv`
  - `results/tables/eqtl_header_inventory.csv`
  - `results/tables/eqtl_chromosome_summary.csv`
  - `results/tables/eqtl_missingness_by_chromosome.csv`
  - `results/tables/eqtl_method_distribution.csv`
  - `results/tables/eqtl_stat_type_distribution.csv`
  - `results/tables/eqtl_method_availability.csv`
  - `results/tables/eqtl_global_summary.csv`
  - `results/tables/eqtl_global_missingness.csv`
  - `results/tables/cad_eqtl_variant_overlap.csv`
  - `results/tables/cad_eqtl_overlap_by_ppa.csv`
  - `results/tables/cad_eqtl_association_matches.csv`
  - `results/tables/cad_eqtl_association_multiplicity.csv`
  - `results/tables/eqtl_chr1_summary.csv`
  - `results/tables/eqtl_chr1_missingness.csv`
  - `results/tables/eqtl_chr1_meta_method_counts.csv`
  - `results/tables/eqtl_chr1_trc_stat_type_counts.csv`
  - `results/tables/eqtl_chr1_asc_stat_type_counts.csv`
  - Additional chromosome 1 characterization tables.
- **Dependencies:** `data.table`; system `gzip` utility.
- **Status:** Complete; dataset characterization and initial CAD variant-to-eQTL association matching.
- **Description:** Inventories chromosome-specific coronary artery mixQTL summary statistics and evaluates file consistency, dataset dimensions, identifier coverage, statistical-field missingness, and TRC/ASC/meta-analysis method availability. Processes all 22 autosomes to generate global and chromosome-level summaries. Matches Aragam et al. (2022) CAD credible-set variants against the eQTL variant identifiers, stratifies coverage by posterior inclusion probability (PPA), and extracts corresponding variant–gene association records. Further characterizes association multiplicity, gene coverage, association p-value distributions, and exploratory multiple-testing-adjusted results.
- **Notes:** The initial overlap analysis evaluates identifier presence rather than statistical evidence of association. Extracted association records retain the reported meta-analysis statistics and method annotations. Subsequent p-value and multiple-testing analyses are restricted to the extracted CAD-variant association set and should not be interpreted as genome-wide eQTL significance assessments. Additional exploratory analyses investigate selected candidate gene and FGWAS-region relationships.

### `08_aragam_gwas_inventory.R`
- **Purpose:** Characterize the Aragam et al. (2022) CAD GWAS summary statistics and validate the accompanying fine-mapped region definitions.
- **Inputs:**
  - `data/external/aragam_2022/CAD_GWAS_primary_discovery_meta.tsv`
  - `data/raw/credible_sets_only.xlsx`
- **Dependencies:** `data.table`, `readxl`.
- **Status:** Complete; exploratory dataset characterization and supporting QC.
- **Description:** Inspects the Aragam et al. (2022) CAD GWAS summary-statistic structure and characterizes the first 100,000 records, including variable types, missingness, effect estimates, standard errors, p-value distributions, contributing meta-analysis sources, and sample-size characteristics. Separately imports and filters the fine-mapped region definitions from the Aragam et al. workbook for exploratory quality-control assessment of region identifiers, chromosome assignments, coordinate validity, interval widths, duplicate identifiers, and pairwise interval overlap.
- **Notes:** GWAS summary-statistic characterization is based on a 100,000-record sample rather than the complete summary-statistic dataset. Fine-mapped region overlap is evaluated using both inclusive-coordinate and positive-width definitions to distinguish intervals that overlap by genomic span from intervals that merely share a boundary. Region processing and QC are currently performed through exploratory inspection and console output; the script does not export persistent result tables or a cleaned region dataset.

### `09_extract_aragam_regional_gwas.R`
- **Purpose:** Extract complete Aragam et al. (2022) CAD GWAS summary-statistic associations falling within the original FGWAS fine-mapped regions.
- **Inputs:**
  - `data/raw/credible_sets_only.xlsx`
  - `data/external/aragam_2022/CAD_GWAS_primary_discovery_meta.tsv`
- **Outputs:**
  - `data/interim/aragam_regional_gwas/aragam_cad_gwas_regional_associations.csv`
  - `results/tables/aragam_regional_gwas_qc.csv`
  - `results/tables/aragam_regional_gwas_region_counts.csv`
- **Dependencies:** `data.table`, `readxl`.
- **Status:** Complete; regional GWAS extraction and extraction QC.
- **Description:** Imports and validates the 127 original FGWAS region definitions from the Aragam et al. (2022) fine-mapped regions worksheet. Loads the complete CAD GWAS summary statistics and extracts associations with nonmissing genomic positions falling within the corresponding original GRCh37 region intervals. Uses data.table::foverlaps() to match point intervals representing individual GWAS variants against the FGWAS region intervals. Retains variant identifiers, genomic coordinates, alleles, allele frequencies, effect estimates, standard errors, p-values, sample-size information, and meta-analysis annotations. Evaluates regional association coverage, variant assignment across regions, missingness, and extraction integrity.
- **Notes:** Original FGWAS region boundaries are retained rather than redefining regions around the credible-set variants. Interval matching uses inclusive boundaries, so variants located at shared endpoints may be assigned to multiple adjacent regions. Consequently, the number of regional association records may exceed the number of unique variants. Extraction QC summaries are saved separately from the association-level dataset.

### `10_map_regional_gwas_to_dbsnp.R`
- **Purpose:** Map unique regional CAD GWAS variants to dbSNP rsIDs using GRCh37 genomic coordinates and allele-aware matching.
- **Inputs:**
  - `data/interim/aragam_regional_gwas/aragam_cad_gwas_regional_associations.csv`
  - `data/interim/dbsnp_mapping/regional_gwas_dbsnp_records.tsv` (retrieved dbSNP records generated by a separate lookup operation)
- **Outputs:**
  - `data/interim/dbsnp_mapping/regional_gwas_positions.tsv`
  - `data/interim/dbsnp_mapping/regional_gwas_positions.bed`
  - `data/interim/dbsnp_mapping/regional_gwas_dbsnp_mapping_long.tsv`
  - `data/interim/dbsnp_mapping/regional_gwas_dbsnp_mapping_summary.tsv`
- **Dependencies:** `data.table`.
- **Status:** Complete; dbSNP position lookup preparation and allele-aware variant mapping.
- **Description:** Extracts unique chromosome-position combinations from the regional GWAS association dataset and assigns the corresponding GRCh37 RefSeq chromosome accessions. Generates a position lookup file and converts the genomic coordinates into one-base BED intervals using zero-based, half-open coordinates. Imports dbSNP records retrieved for these positions, expands multiallelic records into individual alternate-allele records, and standardizes allele capitalization. Matches regional GWAS variants to dbSNP records using chromosome accession, position, and exact allele-pair agreement, allowing reversed allele orientation. Evaluates mapping multiplicity and classifies variants according to whether they have unmatched, unique, or multiple rsID mappings, based on the number of distinct matching rsIDs. Produces a long-format mapping table retaining individual matches and a summary table with one row per unique GWAS variant.
- **Notes:** dbSNP record retrieval is performed separately from this R script; the retrieved records must be available at the specified input path before mapping can proceed. Position-level matching is followed by allele-level validation to reduce incorrect identifier assignments. Multiallelic dbSNP records are expanded before matching. Multiple rsID mappings are retained rather than arbitrarily selecting one identifier. Allele matching currently accommodates direct and reversed allele-pair orientation but does not explicitly test strand-complement representations.


## 05 - Colocalization
- Regional CAD GWAS and coronary artery eQTL integration, statistical input auditing, and variant-mapping workflows have been implemented.
- Candidate variant-mapping ambiguities have been investigated using NCBI Variation API resources, with additional bulk dbSNP annotation performed for selected ambiguous mappings.
- A preliminary colocalization pilot has been completed for four candidate genes. This analysis is exploratory and does not represent a comprehensive colocalization assessment across all CAD-associated regions and genes.

### `01_extract_regional_gwas_eqtl.R`
- **Purpose:** Integrate regional CAD GWAS associations with Hodonsky et al. (2024) coronary artery eQTL summary statistics using dbSNP rsID mappings.
- **Inputs:**
  - `data/interim/aragam_regional_gwas/aragam_cad_gwas_regional_associations.csv`
  - `data/interim/dbsnp_mapping/regional_gwas_dbsnp_mapping_long.tsv`
  - `data/external/hodonsky_2024/UVA_coronary_mixQTL_sumstats_by_chromosome/chr*_mixQTL_UVA_coronary_sumstats.tsv.gz`
- **Outputs:**
  - `data/interim/regional_gwas_eqtl/regional_gwas_dbsnp_mapping.tsv`
  - `data/interim/regional_gwas_eqtl/regional_gwas_target_rsids.tsv`
  - `data/interim/regional_gwas_eqtl/regional_gwas_eqtl_associations.tsv`
- **Dependencies:** `data.table`.
- **Status:** Implemented; regional GWAS/eQTL integration and preliminary QC.
- **Description:** Integrates regional CAD GWAS associations with the previously generated GWAS-to-dbSNP mapping results. Retains multiple rsID mappings per GWAS variant and generates a unique rsID lookup set for downstream eQTL extraction. Searches all 22 chromosome-specific Hodonsky et al. (2024) coronary artery mixQTL summary-statistic files for matching rsIDs, retaining the reported TRC, ASC, and meta-analysis association statistics. Combines chromosome-specific matches and integrates the resulting eQTL records with regional GWAS associations through shared rsIDs. Performs preliminary QC of chromosome consistency, rsID distribution across chromosome files, and gene-variant association uniqueness.
- **Notes:** The workflow uses rsIDs as the intermediate identifier connecting GWAS and eQTL records. Multiple GWAS-to-rsID mappings and multiple gene associations per rsID are retained through Cartesian joins. The script performs preliminary QC but does not currently persist all QC summaries as separate output files. Chromosome-level consistency is assessed after integration.

### `02_coloc_input_audit.R`
- **Purpose:** Audit the statistical completeness and validity of integrated CAD GWAS–coronary artery eQTL associations and prepare eQTL statistics for downstream colocalization analyses.
- **Inputs:**
  - `data/interim/regional_gwas_eqtl/regional_gwas_eqtl_associations.tsv`
  - Original Hodonsky et al. (2024) chromosome-specific mixQTL summary-statistic files under `data/external/hodonsky_2024/UVA_coronary_mixQTL_sumstats_by_chromosome/`
- **Outputs:**
  - `data/interim/colocalization/selected_eqtl_statistics_qc_by_method.tsv`
  - `data/interim/colocalization/selected_eqtl_statistics_qc_overall.tsv`
  - `data/interim/colocalization/coloc_ready_associations.tsv`
- **Dependencies:** `data.table`.
- **Status:** Complete; statistical input auditing, method-specific eQTL statistic selection, and preliminary eligibility filtering.
- **Description:** Audits missingness and validity of GWAS and coronary artery eQTL statistical fields in the integrated association dataset. Examines GWAS effect estimates, standard errors, p-values, allele frequencies, and sample-size information, alongside Hodonsky TRC, ASC, and meta-analysis statistics. Investigates associations with missing meta-analysis statistics according to their selected method, including tracing affected gene-variant associations back to the original chromosome-specific source files. Constructs standardized eQTL beta, standard error, and p-value fields according to the reported `method.meta` selection (meta, ASC, or TRC). Evaluates selected-statistic completeness and validity, stratifies QC results by method, and retains associations with finite beta estimates, positive standard errors, and valid p-values.
- **Notes:** Missing meta-analysis statistics do not automatically disqualify an association when the selected ASC or TRC statistics are available. The resulting `coloc_ready_associations.tsv` dataset is filtered for valid selected eQTL statistics; GWAS statistical eligibility and the remaining colocalization requirements must be evaluated in subsequent preparation steps. The script performs input auditing and eligibility filtering but does not perform colocalization.

### `03_coloc_variant_mapping.R`
- **Purpose:** Characterize ambiguous GWAS-to-dbSNP mappings and evaluate whether multiple candidate rsIDs represent the same underlying GRCh37 variant.
- **Inputs:**
  - `data/interim/dbsnp_mapping/regional_gwas_dbsnp_mapping_long.tsv`
  - `data/interim/colocalization/coloc_ready_associations.tsv`
- **External resources:**
  - NCBI Variation API (RefSNP and SPDI-to-VCF endpoints).
- **Outputs:**
  - `data/interim/colocalization/variant_mapping/mapping_inventory.tsv`
  - `data/interim/colocalization/variant_mapping/one_to_many_marker_mappings.tsv`
  - `data/interim/colocalization/variant_mapping/many_to_one_rsid_mappings.tsv`
  - `data/interim/colocalization/variant_mapping/one_to_many_mapping_details.tsv`
  - `data/interim/colocalization/variant_mapping/one_to_many_mapping_summary.tsv`
  - `data/interim/colocalization/variant_mapping/one_to_many_allele_comparison.tsv`
  - `data/interim/colocalization/variant_mapping/one_to_many_allele_summary.tsv`
  - `data/interim/colocalization/variant_mapping/one_to_many_representation_summary.tsv`
  - `data/interim/colocalization/variant_mapping/one_to_many_candidate_sample.tsv`
  - `data/interim/colocalization/variant_mapping/representative_marker_resolution_summary.tsv`
  - Additional candidate-resolution outputs and cached NCBI API responses under `data/interim/colocalization/variant_mapping/`.
- **Dependencies:** `data.table`, `jsonlite`.
- **Status:** Implemented; ambiguous variant mapping characterization and candidate-aware GRCh37 resolution.
- **Description:** Audits existing GWAS-to-dbSNP mapping relationships, identifying one-to-many GWAS marker mappings and many-to-one rsID relationships. Characterizes ambiguous mappings according to candidate rsID counts, genomic positions, variant classes, and allele representations. Compares GWAS and dbSNP allele pairs independently of allele ordering. For GWAS markers with multiple candidate rsIDs, retrieves current NCBI RefSNP records and converts GRCh37 SPDI allele representations into VCF representations. Compares candidate chromosome, position, and unordered allele pairs against the original GWAS marker to evaluate whether multiple rsIDs represent consistent genomic variant identities. Classifies candidate mappings as allele-consistent, conflicting, or unresolved, while retaining the original mapping relationships and detailed candidate-level results.
- **Notes:** NCBI API responses are cached locally to support reproducibility and resumable execution. Candidate resolution is restricted to markers with multiple candidate rsIDs; single-rsID mappings are not independently re-evaluated by this script. Multiple identifiers are retained when all candidates agree with the original GWAS position and allele representation. API failures and unavailable GRCh37 placements are treated as unresolved rather than automatically interpreted as mapping disagreements. The script performs mapping characterization and resolution, not GWAS/eQTL colocalization.

### `04_bulk_dbsnp_annotation_production.R`
**Purpose:** Perform resumable, bulk NCBI dbSNP annotation of unique GRCh37 VCF representations associated with one-to-many regional GWAS-to-dbSNP mappings. This production workflow expands the candidate-aware mapping investigation from Script 03 by submitting unique chromosome, position, REF, and ALT combinations to NCBI's bulk `set_rsids` endpoint.
**Input:**
- `data/interim/dbsnp_mapping/regional_gwas_dbsnp_mapping_long.tsv` — allele-aware regional GWAS-to-dbSNP mapping records.
**Processing:**
1. Identify GWAS markers associated with more than one candidate rsID.
2. Retain usable candidate records with genomic coordinates and REF/ALT alleles.
3. Collapse candidate records into unique GRCh37 VCF allele representations while preserving links to their source markers and candidate rsIDs.
4. Generate a production VCF input manifest and divide records into batches of 1,000.
5. Submit each batch to NCBI's Variation API bulk `set_rsids` endpoint using the GRCh37 assembly (`GCF_000001405.25`).
6. Save raw API responses, parse returned VCF records, and validate returned chromosome, position, REF, and ALT against the submitted records.
7. Compare returned rsIDs against the original candidate rsID sets and quantify candidate annotation coverage.
8. Produce candidate-level and marker-level annotation summaries.
9. Reuse validated completed batches and retry failed or incomplete batches on subsequent runs.
**Outputs:**
Directory: `data/interim/colocalization/variant_mapping/bulk_vcf_annotation_production/`
- `production_vcf_input_manifest.tsv` — unique submitted VCF representations and their source marker/candidate mappings.
- `batch_run_status.tsv` — batch-level processing status, including input and response row counts.
- `bulk_annotation_all_parsed_rows.tsv` — aggregated parsed API results, including records that do not pass genomic identity validation.
- `bulk_annotation_identity_validated.tsv` — parsed records whose returned genomic identity agrees with the submitted representation.
- `candidate_rsID_bulk_annotation_comparison.tsv` — candidate-level comparison of source rsIDs against returned dbSNP annotations.
- `marker_level_bulk_annotation_summary.tsv` — marker-level summary of candidate annotation coverage and completeness.
- `batches/` — individual batch input VCFs, raw response VCFs, parsed TSV files, curl status records, and completion markers.
**Dependencies:**
- R package: `data.table`
- System utility: `curl`
**Important interpretation:** The workflow measures whether original candidate rsIDs are returned for their corresponding submitted VCF representations. It does not resolve every one-to-many mapping to a unique rsID or establish that multiple candidate identifiers are biologically interchangeable. Candidate ambiguity is deliberately retained for downstream assessment.

### `05_mapping_ambiguity_audit.R`
**Purpose:** Consolidate the original GWAS-to-dbSNP candidate mappings with the results of bulk dbSNP annotation. Preserve the candidate rsIDs associated with each GWAS marker while explicitly classifying mappings as unique or ambiguous and auditing annotation completeness and identity.
**Inputs:**
- `data/interim/dbsnp_mapping/regional_gwas_dbsnp_mapping_long.tsv`
- `data/interim/colocalization/variant_mapping/bulk_vcf_annotation_production/candidate_rsID_bulk_annotation_comparison.tsv`
- `data/interim/colocalization/variant_mapping/bulk_vcf_annotation_production/marker_level_bulk_annotation_summary.tsv`
**Processing:**
1. Identify GWAS markers represented in the bulk annotation marker-level summary.
2. Retrieve the corresponding original GWAS-to-dbSNP candidate mappings.
3. Compare the original candidate relationships with those represented in the bulk annotation results.
4. Check for missing or unexpected candidate relationships, failed genomic-identity checks, and candidate rsIDs not returned by annotation.
5. Construct a candidate-level audit retaining the original mapping records and adding annotation checks and mapping classifications.
6. Construct a marker-level summary reporting the number and identities of candidate rsIDs, mapping status, and bulk annotation coverage.
7. Save the audit tables and a compact QC summary.
**Dependencies:** `data.table`
**Outputs** (under `data/interim/colocalization/variant_mapping/mapping_ambiguity_audit/`):
- `candidate_mapping_audit.tsv` — candidate-level audit, retaining original mapping records and adding annotation validation fields and unique/ambiguous mapping classifications.
- `marker_mapping_summary.tsv` — marker-level summary of candidate counts, candidate rsIDs, mapping classifications, and bulk annotation results.
- `mapping_audit_qc_summary.tsv` — expected-versus-observed counts and pass/fail summaries for key candidate-set and annotation checks.
**Interpretation:** This audit consolidates the original candidate mappings and bulk annotation evidence. A marker classified as `ambiguous_mapping` retains multiple candidate rsIDs; this classification does not establish that those candidates are interchangeable or identify a definitive causal variant representation. Annotation coverage and mapping ambiguity should be considered separately.

### `06_genome_assembly_harmonization.R`
**Purpose:** Characterize the existing GRCh37 mappings for CAD credible-set variants and establish a variant-level strategy for reconciling CAD and coronary artery eQTL data across genome assemblies. Preserve mapping multiplicity and uncertainty rather than converting coordinates preemptively.
**Inputs:**
- `data/processed/credible_sets_clean.csv`
- `data/processed/variant_mappings_grch37.csv`
**Processing:**
1. Inspect the CAD credible-set variant inventory and GRCh37 mapping records.
2. Characterize mapping multiplicity, including identifiers with multiple mapping records.
3. Summarize mapping coverage, mapping status, and assembly-verification status for CAD credible-set variants.
4. Identify duplicate rsID–mapping-index relationships.
5. Summarize the number of distinct genomic coordinate/allele representations associated with each CAD variant.
6. Construct a harmonization strategy table retaining one row per CAD credible-set variant, with mapping classifications and proposed matching/reconciliation approaches.
7. Validate the expected variant-level structure and save the mapping summaries and strategy tables.
**Dependencies:** `data.table`, `readr`, `dplyr`
**Outputs** (under `data/interim/colocalization/variant_mapping/genome_assembly_harmonization/`):
- `cad_variant_mapping_multiplicity.tsv` — mapping-record counts and mapping multiplicity classifications for CAD credible-set variants.
- `cad_variants_multiple_grch37_mappings.tsv` — CAD variants with multiple GRCh37 mapping records.
- `grch37_mapping_status_summary.tsv` — mapping-status distribution among CAD credible-set mapping records.
- `grch37_assembly_verification_summary.tsv` — mapping assembly and assembly-verification summary.
- `duplicate_mapping_relationships.tsv` — duplicate rsID–mapping-index relationships.
- `cad_variant_harmonization_strategy.tsv` — variant-level mapping evidence and proposed harmonization approach.
- `harmonization_strategy_summary.tsv` — counts by mapping-review category and coordinate-reconciliation status.
**Interpretation:** This script characterizes existing GRCh37 mapping information and documents a conservative matching strategy. It does not perform GRCh37-to-hg38 coordinate conversion. Initial matching is based on rsID, with coordinate and allele reconciliation reserved for unmatched or ambiguous cases requiring further investigation.

### `07_define_colocalization_regions.R`
**Purpose:** Establish and validate the authoritative CAD FGWAS region inventory for downstream colocalization analysis. Integrate the original region definitions with cleaned credible-set variants, regional GWAS associations, and regional GWAS/eQTL coverage while retaining regions with incomplete or absent eQTL evidence.
**Inputs:**
- `data/processed/fine_mapped_regions_clean.csv`
- `data/processed/credible_sets_clean.csv`
- `data/interim/aragam_regional_gwas/aragam_cad_gwas_regional_associations.csv`
- `data/interim/regional_gwas_eqtl/regional_gwas_eqtl_coverage.tsv`
**Processing:**
1. Load and validate the required input tables and their schemas.
2. Establish the original FGWAS region definitions as the authoritative region inventory, checking region identifiers, coordinates, uniqueness, and expected region count.
3. Summarize cleaned credible-set variants and posterior probabilities by region, including variants with missing region assignments.
4. Summarize regional GWAS records and marker coverage by region.
5. Audit GWAS chromosome consistency against the original region definitions.
6. Assemble a one-row-per-region inventory by joining region definitions, credible-set summaries, regional GWAS summaries, and eQTL coverage.
7. Audit source-table coverage, including regions without GWAS summaries or eQTL coverage records.
8. Compare source-reported 95% credible-set counts with counts derived from the cleaned credible-set table.
9. Check whether regional GWAS marker coordinate spans fall within their original FGWAS intervals.
10. Review selected regions of interest and investigate regions with incomplete credible-set reporting, including cases where a lead variant has a missing region assignment.
11. Save the consolidated region inventory and a compact region-level QC summary.
**Dependencies:** `data.table`
**Outputs** (under `data/interim/colocalization/`):
- `colocalization_region_inventory.tsv` — one-row-per-region inventory containing original FGWAS definitions, credible-set summaries, regional GWAS coverage, chromosome consistency, and eQTL coverage.
- `colocalization_region_inventory_qc.tsv` — summary counts documenting region coverage, incomplete credible-set reporting, chromosome inconsistencies, and GWAS marker spans outside source intervals.
**Interpretation:** The original FGWAS intervals define the region inventory. Missing eQTL coverage does not exclude a region from the overall CAD assessment. The inventory is intended to preserve the complete set of source regions and document differences in the availability and consistency of supporting evidence.

### `08_coloc_abf_pilot.R`
- **Purpose:** Conduct an exploratory Bayesian colocalization analysis using `coloc.abf()` to evaluate potential shared genetic signals between CAD-associated regional GWAS associations and coronary artery eQTL associations.
- **Inputs:**
  - `data/interim/aragam_regional_gwas/aragam_cad_gwas_regional_associations.csv`
  - `data/interim/colocalization/coloc_ready_associations.tsv`
  - `data/processed/fine_mapped_regions_clean.csv`
- **Process:**
  1. Load and validate the regional GWAS, colocalization-ready eQTL, and fine-mapped region datasets.
  2. Extract regional GWAS associations and gene-specific eQTL associations for selected FGWAS regions.
  3. Calculate minor allele frequencies, exclude zero-MAF variants, and identify variants shared between the GWAS and eQTL datasets.
  4. Check variant identifier uniqueness, ordering, and GWAS allele-pair consistency.
  5. Construct GWAS case-control and eQTL quantitative-trait input datasets for `coloc.abf()`.
  6. Run an initial TCF21 pilot analysis in FGWAS region 2108.
  7. Define a reusable candidate-level colocalization function and apply it to JUND, PTX3, and ITGA2.
  8. Evaluate sensitivity across four candidate genes using three values of the shared-variant prior (`p12`), while holding `p1` and `p2` constant.
- **Dependencies:** `data.table`, `coloc`.
- **Outputs:**
  - `results/tables/coloc_candidate_summary.tsv` — primary-prior colocalization results for the four candidate genes.
  - `results/tables/coloc_prior_sensitivity.tsv` — posterior probability results across the tested `p12` values.
  - `results/tables/coloc_candidate_qc.tsv` — candidate-level input and analysis quality-control summaries.
- **Interpretation:** This is an exploratory pilot of the Bayesian colocalization workflow involving TCF21, JUND, PTX3, and ITGA2. Posterior probabilities are conditional on the selected variants, input summary statistics, sample-size assumptions, and prior probabilities. The `p12` sensitivity analysis evaluates the effect of varying the shared-variant prior while holding the other priors constant. The four candidates do not represent a comprehensive colocalization assessment across all CAD-associated regions and genes.

### `09_coloc_prioritized_candidates.R`
- **Purpose:** Perform focused Bayesian colocalization analyses for selected prioritized CAD variant–gene relationships and assess sensitivity to shared-association prior assumptions.
- **Inputs:**
  - `results/tables/regulatory_variant_gene_prioritization.tsv`
  - `data/interim/aragam_regional_gwas/aragam_cad_gwas_regional_associations.csv`
  - `data/interim/colocalization/coloc_ready_associations.tsv`
- **Outputs:**
  - `results/tables/focused_coloc_candidate_summary.tsv`
  - `results/tables/focused_coloc_prior_sensitivity.tsv`
  - `results/tables/focused_coloc_candidate_qc.tsv`
  - `results/tables/focused_coloc_input_audit.tsv`
  - `results/tables/focused_coloc_variant_results.tsv`
- **Dependencies:** `data.table` and `coloc`.
- **Status:** Complete; focused colocalization analysis and prior-sensitivity assessment.
- **Description:** Selects seven candidate gene–region relationships from the integrated prioritization results (six primary and one exploratory) and performs candidate-specific `coloc.abf` analyses using shared GWAS and coronary artery eQTL variants. Evaluates input coverage, marker identifiers, allele representation, allele frequencies, minor allele frequencies, and association statistics before analysis. Repeats each analysis across three shared-association prior settings.
- **Notes:** These analyses represent focused follow-up of prioritized candidate relationships rather than genome-wide colocalization. The primary analysis uses `p1 = p2 = 1e-4` and `p12 = 1e-5`; sensitivity analyses use `p12` values of `1e-6`, `1e-5`, and `5e-5`. The AC020908.3 candidate is exploratory and should be interpreted accordingly.

## 06. Prioritization

### `01_characterize_finemapping_evidence.R`
- **Purpose:** Characterize fine-mapping posterior probability evidence among CAD-associated variants and assess its distribution across regulatory-overlap classes and FGWAS regions.
- **Inputs:**
  - `data/processed/credible_sets_clean.csv`
  - `results/tables/variant_regulatory_overlap_summary.tsv`
- **Outputs:** Console summaries of overall PPA distributions, PPA distributions by regulatory-overlap class, PPA threshold counts, regional fine-mapping evidence, and high-PPA regulatory candidates.
- **Dependencies:** `data.table`.
- **Status:** Complete; fine-mapping evidence characterization.
- **Description:** Combines CAD credible-set variants with regulatory-overlap annotations to summarize posterior probability of association (PPA) across regulatory classes and genomic regions. Identifies regions containing high-PPA regulatory candidates and examines their sample-level ATAC-seq and H3K27ac support.
- **Notes:** Uses all 1,514 credible-set variants, distinguishing variants with no regulatory overlap from those whose regulatory status was not evaluated. This script is primarily exploratory and does not export a standalone results table.

### `02_characterize_eqtl_evidence.R`
- **Purpose:** Characterize coronary artery eQTL evidence for CAD-associated regulatory-overlap variants and identify statistically supported variant–gene relationships.
- **Inputs:**
  - `results/tables/cad_eqtl_association_matches.csv`
  - `results/tables/variant_regulatory_overlap_summary.tsv`
- **Outputs:**
  - `results/tables/regulatory_candidate_fdr_supported_eqtls.tsv`
- **Dependencies:** `data.table`.
- **Status:** Complete; eQTL evidence characterization and FDR assessment.
- **Description:** Evaluates eQTL association coverage among regulatory-overlap candidates, summarizes association significance and effect sizes, and characterizes variant–gene relationship coverage across regulatory classes. Applies Benjamini–Hochberg (BH) adjustment to meta-analysis p-values using two adjustment scopes: nonmissing p-values among all CAD-matched associations (primary) and the full CAD-matched association family (sensitivity). Exports primary FDR-supported variant–gene associations for subsequent candidate assessment.
- **Notes:** The exported table contains associations with primary BH-adjusted p-values below 0.05. The full-family adjustment is retained as a sensitivity measure to assess the robustness of these associations.

### `03_integrate_variant_gene_evidence.R`
- **Purpose:** Integrate CAD fine-mapping, endothelial regulatory overlap, and coronary artery eQTL evidence to characterize regulatory variants and variant–gene relationships.
- **Inputs:**
  - `results/tables/variant_regulatory_overlap_summary.tsv`
  - `results/tables/cad_eqtl_association_matches.csv`
  - `data/processed/credible_sets_clean.csv`
  - `results/tables/regulatory_candidate_fdr_supported_eqtls.tsv`
- **Outputs:** Console summaries and exploratory candidate-level analyses; no primary results tables are exported.
- **Dependencies:** `data.table`.
- **Status:** Complete; exploratory evidence integration and validation.
- **Description:** Reproduces and validates the primary and full-CAD sensitivity BH adjustments, summarizes eQTL evidence at the variant and variant–gene levels, and combines fine-mapping, regulatory, and expression evidence. Identifies high-priority FGWAS regions containing at least one regulatory-overlap variant with PPA ≥0.50, then characterizes all regulatory candidates within those regions. Includes additional inspection of selected variant–gene relationships and colocalization inputs.
- **Notes:** Identifies 11 high-priority regions containing 18 regulatory candidates. These are regional candidates, not the final 20-variant prioritization set. This script is exploratory and does not export the integrated evidence tables used in the final workflow.

### `04_build_integrated_evidence_tables.R`
- **Purpose:** Generate integrated variant-level and variant–gene-level evidence tables combining CAD fine-mapping, endothelial regulatory overlap, and coronary artery eQTL evidence.
- **Inputs:**
  - `results/tables/variant_regulatory_overlap_summary.tsv`
  - `results/tables/cad_eqtl_association_matches.csv`
- **Outputs:**
  - `results/tables/integrated_variant_evidence.tsv`
  - `results/tables/integrated_variant_gene_evidence.tsv`
- **Dependencies:** `data.table`.
- **Status:** Complete; production integration of variant-level and variant–gene-level evidence.
- **Description:** Recalculates primary and full-CAD sensitivity BH-adjusted eQTL p-values, summarizes eQTL coverage and FDR-supported associations by variant, and integrates these results with regulatory annotations. Produces a variant-level table retaining all CAD credible-set variants and a variant–gene-level table containing eQTL associations for regulatory-overlap candidates. Includes validation of variant and variant–gene identifiers, evidence coverage, and FDR-supported association counts.
- **Notes:** The variant-level table retains all 1,514 CAD credible-set variants, including those without eQTL associations. The variant–gene-level table is restricted to regulatory-overlap candidates with observed eQTL associations. Primary FDR support is based on BH-adjusted p-values below 0.05, with full-CAD adjustment retained as a sensitivity measure.

### `05_prioritize_regulatory_candidates.R`
- **Purpose:** Characterize and prioritize CAD regulatory variant candidates using integrated genetic, endothelial regulatory, and coronary artery eQTL evidence.
- **Inputs:**
  - `results/tables/integrated_variant_evidence.tsv`
  - `results/tables/integrated_variant_gene_evidence.tsv`
- **Outputs:**
  - `results/tables/regulatory_variant_gene_prioritization.tsv`
- **Dependencies:** `data.table`.
- **Status:** Complete; integrated evidence classification and candidate prioritization.
- **Description:** Defines a focused set of regulatory candidates requiring overlap with both ATAC-seq and H3K27ac datasets, ATAC-seq support in both sample groups, and H3K27ac support in at least one group. Applies a PPA threshold of ≥0.10 to identify 20 expanded candidates. Classifies genetic, endothelial regulatory, and target-gene evidence as Strong, Moderate, Weak, or Unavailable, as appropriate. Integrates these evidence dimensions at the variant–gene level and assigns prioritization tiers based on evidence convergence. Exports a consolidated table containing evidence classifications, association statistics, FDR support, and prioritization rationale.
- **Notes:** Genetic evidence categories use PPA thresholds of ≥0.50 (Strong) and ≥0.10 to <0.50 (Moderate). Endothelial regulatory evidence reflects ATAC-seq and H3K27ac overlap and support across the two sample groups. Target-gene evidence is Strong when the meta-analysis association passes primary BH FDR <0.05, Moderate for nominally significant associations (p<0.05) that do not pass primary FDR, Weak for available nonsignificant associations, and Unavailable when no usable meta-analysis p-value is available. These are operational evidence categories for this candidate set, not universal biological cutoffs. Prioritization uses convergence across evidence dimensions rather than an additive numerical score.

## 07 Figures

### `01_generate_figure1.R`
- **Purpose:** Generates a two-panel figure summarizing regulatory overlap among CAD fine-mapped variants and the PPA distribution among variants with regulatory overlap.
- **Input:** `results/tables/variant_regulatory_overlap_summary.tsv`
- **Outputs:**
  - `results/figures/Figure1_regulatory_overlap_PPA.png`
  - `results/figures/Figure1_regulatory_overlap_PPA.pdf`
- **Dependencies:** `data.table`, `ggplot2`, `patchwork`, `scales`
- **Status:** Complete.
- **Description:** Calculates regulatory-overlap category counts and PPA distributions directly from the regulatory overlap summary. Distinguishes variants not evaluated for regulatory overlap from those with no observed overlap and validates calculated counts against expected results.

### `02_generate_colocalization_heatmap.R`
- **Purpose:** Generates a two-panel heatmap showing posterior support for distinct (H3) and shared (H4) causal-variant hypotheses across the focused colocalization prior-sensitivity analyses.
- **Input:** `results/tables/focused_coloc_prior_sensitivity.tsv`
- **Outputs:**
  - `results/figures/Figure2_colocalization_heatmap.png`
  - `results/figures/Figure2_colocalization_heatmap.pdf`
- **Dependencies:** `data.table`, `ggplot2`, `viridis`
- **Status:** Complete.
- **Description:** Visualizes PP.H3 and PP.H4 across seven focused candidate gene–region relationships and three shared-association prior settings (p12 = 1e-6, 1e-5, and 5e-5). Preserves the exploratory designation for AC020908.3 when available in the input.
