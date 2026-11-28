# Environmental DNA Metabarcoding and Parameter Evaluation Pipeline

## Overview

This repository contains a reproducible, containerized bioinformatics workflow for processing environmental DNA (eDNA) metabarcoding data and evaluating the effects of analytical parameter choices on downstream ASV recovery and taxonomic assignment.

The pipeline is designed to support high-throughput metabarcoding studies in which researchers need not only to generate sequence-based biological evidence, but also to understand how bioinformatic processing decisions influence the resulting data.

Built using **QIIME 2**, **Snakemake**, and **Docker**, the workflow integrates sequence preparation, read processing, amplicon sequence variant (ASV) inference, ASV filtering, reference-sequence retrieval, taxonomic assignment, and downstream evaluation and visualization.

A central feature of the pipeline is its structured experimental framework. Rather than treating a single set of bioinformatic parameters as inherently optimal, the workflow allows researchers to systematically evaluate alternative parameter configurations against a defined baseline. This provides an empirical basis for understanding the sensitivity of ASV recovery and taxonomic assignments to analytical choices.

The workflow was developed in the context of environmental DNA monitoring and freshwater mussel research, but its modular design is intended to support adaptation to other metabarcoding applications.

## Scientific and analytical objectives

The pipeline was developed around several complementary objectives:

1. **Reproducible sequence processing:** Establish a consistent and traceable workflow for processing raw paired-end amplicon sequencing data.
2. **ASV recovery:** Generate sequence-resolved ASV datasets using DADA2-based denoising and inference.
3. **Controlled filtering:** Evaluate the consequences of alternative ASV abundance, prevalence, and negative-control filtering criteria.
4. **Reference-sequence retrieval:** Assess the effects of BLAST retrieval-depth settings on the reference evidence available for downstream taxonomic assignment.
5. **Taxonomic assignment:** Evaluate how alternative sequence-identity and query-coverage thresholds affect qualifying reference hits and taxonomic resolution.
6. **Parameter sensitivity:** Quantify differences between baseline and alternative configurations using consistent, explicitly defined comparison metrics.
7. **Reproducible reporting:** Generate standardized tabular outputs, validation summaries, and visualizations that facilitate interpretation of analytical results.

Importantly, the objective is not to identify a universally optimal parameter combination. Instead, the pipeline measures the consequences of analytical choices and provides the information necessary for researchers to evaluate those consequences in the context of their study objectives, controls, reference databases, and sampling design.

## Workflow architecture

The pipeline is organized into sequential processing stages followed by parallel evaluation, synthesis, and visualization components.

### General workflow

To Be Added

*Figure 1. Conceptual overview of the metabarcoding workflow and its parameter-evaluation framework. Evaluation components use standardized outputs from the corresponding processing stages to quantify the effects of alternative configurations.*

### 1. Sample preparation and read processing

Raw paired-end sequencing data are organized and validated against sample metadata and the experimental configuration.

The preparation stage establishes the inputs required for downstream processing, including sample identifiers, marker-specific primer information, and relevant processing settings.

Primer trimming and read preparation are performed using Cutadapt. The resulting reads are passed to DADA2 for denoising and ASV inference.

### 2. ASV inference and DADA2 evaluation

DADA2 is used to infer amplicon sequence variants from quality-controlled paired-end reads.

The evaluation framework supports comparisons of alternative DADA2 settings, including:

- Forward-read maximum expected errors (`max_ee_f`)
- Reverse-read maximum expected errors (`max_ee_r`)
- Truncation quality (`trunc_q`)

The resulting comparisons quantify changes in ASV recovery, read retention, sample-level ASV richness, and related measures.

### 3. ASV filtering and evaluation

Following ASV inference, configurable filtering criteria are applied to remove ASVs that do not meet specified abundance, prevalence, or negative-control criteria.

The filtering evaluation framework supports comparisons of alternative settings, including:

- Minimum total read abundance
- Minimum sample prevalence
- Minimum per-sample read abundance
- Negative-control abundance multipliers

The evaluation outputs characterize the effects of these filtering choices on ASV retention and distribution across samples.

### 4. BLAST reference-sequence retrieval and evaluation

Filtered ASV sequences are compared against configured reference databases using BLAST.

The retrieval-depth evaluation framework examines the consequences of alternative `max_target_seqs` settings on the number and composition of retrieved reference-sequence records.

Comparisons include reference retrieval depth, observed reference-sequence recovery, and stability of top-scoring reference evidence.

Importantly, the union of reference sequences retrieved across tested configurations is an observed comparison set, not an independently established complete reference universe. Retrieval depth and database completeness are therefore treated as distinct concepts.

### 5. Taxonomic assignment and threshold evaluation

Retrieved reference-sequence evidence is used for taxonomic assignment under configurable identity and query-coverage thresholds.

The taxonomy evaluation framework examines the effects of alternative:

- Minimum sequence identity (`min_identity`)
- Minimum query coverage (`min_query_coverage`)

The resulting comparisons quantify changes in qualifying reference hits, overall ASV assignment, taxonomic rank resolution, and the number of unique taxonomic labels represented at each rank.

ASVs without qualifying reference evidence are retained in the analytical outputs rather than silently discarded. This distinction allows the evaluation framework to distinguish between the absence of qualifying reference hits and the assignment of a taxonomic label.

## Parameter evaluation framework

A defining feature of this pipeline is the use of structured parameter experiments.

Rather than independently modifying settings in an ad hoc fashion, alternative configurations are declared in a dedicated experiment configuration file and compared against a designated baseline.

The framework supports systematic evaluation of:

| Processing stage | Parameters evaluated |
|---|---|
| DADA2 | Forward and reverse maximum expected errors; truncation quality |
| ASV filtering | Global read abundance; sample prevalence; per-sample abundance; negative-control multiplier |
| BLAST | Maximum number of retrieved target sequences |
| Taxonomy | Minimum sequence identity; minimum query coverage |

The evaluation framework generates direct metrics for each configuration as well as baseline-relative comparisons.

This distinction is important: direct metrics describe the outcomes observed under a given configuration, while baseline-relative metrics describe how those outcomes differ from the designated reference configuration.

The resulting outputs are intended to support interpretation of parameter sensitivity rather than automated selection of a single preferred configuration.

## Software and computational environment

The pipeline uses the following primary software components:

| Software | Role |
|---|---|
| Docker Desktop | Container runtime and computational environment management |
| WSL2 | Linux environment for Windows-based execution |
| Conda / Mamba | Environment and dependency management |
| QIIME 2 | Amplicon sequence processing framework |
| DADA2 | ASV inference and denoising |
| Cutadapt | Primer trimming and read preparation |
| BLAST+ | Reference-sequence similarity searches |
| Snakemake | Workflow orchestration, dependency management, and execution |
| Python | Evaluation, synthesis, validation, and visualization scripts |

Specific software versions and installation instructions are provided in the accompanying setup documentation.

The workflow is designed to minimize dependence on the host operating system by using a controlled computational environment. This supports reproducibility and reduces the need for users to independently configure every bioinformatics dependency.

## Repository organization

The metabarcoding pipeline is organized into modular workflow components.

The principal directories and their roles are:

| Directory | Purpose |
|---|---|
| `config/` | Configuration files defining processing settings and parameter experiments |
| `resources/` | Sample metadata and supporting reference resources |
| `data/` | Raw sequencing data and associated inputs |
| `workflow/` | Snakemake workflow definitions and supporting scripts |
| `workflow/rules/` | Modular Snakemake rule files defining processing, evaluation, synthesis, and visualization stages |
| `workflow/scripts/` | Python scripts used for data processing, evaluation, synthesis, validation, and visualization |
| `results/` | Generated processing outputs, evaluation tables, synthesis products, and figures |
| `logs/` | Workflow execution logs and diagnostic information |

Actual directory contents may vary depending on the project configuration and the stages executed.

## Expected outputs and functionality

The pipeline produces several categories of outputs.

### Processing outputs

- Prepared and validated sequencing inputs
- Primer-trimmed sequence data
- DADA2-derived ASV sequences and feature tables
- Filtered ASV tables and representative sequences
- BLAST reference-sequence retrieval outputs
- Taxonomic assignment artifacts and associated tabular records
- Exported analysis artifacts for downstream use

### Evaluation outputs

For each evaluated processing stage, the pipeline generates structured tabular outputs describing the performance and consequences of alternative parameter configurations.

These include:

- Configuration metadata
- Run-level summaries
- Sample-level metrics
- ASV prevalence and recovery summaries
- Pairwise configuration comparisons
- Baseline-relative effects
- Taxonomic assignment comparisons
- Rank-specific assignment summaries
- Validation and diagnostic records

Evaluation tables are written as tab-separated values (TSV) files to facilitate inspection and use in downstream analytical workflows.

### Synthesis outputs

Synthesis components integrate evaluation records across markers and parameter configurations.

These outputs provide consolidated datasets for comparing parameter effects across the workflow and support consistent downstream reporting.

### Visualization outputs

The visualization component generates standardized figures and accompanying reports from the evaluation and synthesis outputs.

The current version includes visualizations for:

- DADA2 parameter effects
- ASV filtering effects
- BLAST retrieval-depth effects
- Taxonomy threshold effects

Each visualization component is designed to consume existing evaluation or synthesis products rather than independently reprocess sequence data or introduce new analytical metrics.

## Important considerations for interpretation

The outputs of a metabarcoding workflow are influenced by multiple interacting factors, including sequencing depth, primer specificity, sample composition, reference database coverage, and bioinformatic processing choices.

Consequently, several considerations are important when interpreting the results:

**Parameter effects are conditional on the tested data.** Differences observed in a subset of samples may not necessarily represent the same effects in a larger or differently composed dataset.

**ASV recovery and taxonomic assignment are distinct forms of evidence.** The recovery of an ASV does not guarantee that it can be assigned to a taxonomic label, particularly when reference-sequence coverage is incomplete.

**Reference database limitations matter.** Taxonomic assignments are constrained by the taxonomic representation and quality of the reference database. An absence of qualifying reference hits should not automatically be interpreted as evidence that an organism was absent from a sample.

**More permissive thresholds do not necessarily produce more accurate assignments.** Changes in qualifying hits, assignment rates, or taxonomic resolution describe the consequences of threshold choices, not independent confirmation of taxonomic correctness.

**Negative controls and mock communities provide complementary evidence.** Control samples can help assess contamination and expected sequence recovery, but they do not independently establish the accuracy of every environmental-sample assignment.

The pipeline is intended to make these limitations and analytical trade-offs more transparent.

## Documentation and getting started

Detailed documentation is divided into several walkthroughs so that users can complete setup and execution in manageable stages.

The following documents are intended to accompany this README:

1. **Initial software and dependencies** — Installation and configuration of Docker Desktop, WSL2, Conda/Mamba, and the initial computational environment.

2. **Pipeline setup and execution** — Configuration of the pipeline's primary configuration files, initialization of Docker, installation of any additional container dependencies, workflow validation, dry runs, and strategic execution of the processing stages.

3. **Advanced pipeline customization** — Instructions for adapting the workflow to independent sequencing datasets, alternative marker genes, custom primer pairs, reference databases, and additional parameter experiments.

The pipeline should not necessarily be executed as a single uninterrupted workflow. Some processing and evaluation stages can require substantial computational time, particularly when many parameter combinations are evaluated. The execution walkthrough will therefore describe how to run selected workflow stages, inspect intermediate outputs, and use dry runs to understand the computational requirements before launching larger jobs.

## Version 1.0 scope

Version 1.0 establishes the core metabarcoding processing and parameter-evaluation framework.

The current release provides:

- A modular Snakemake workflow for sequence preparation and processing
- DADA2-based ASV inference
- Configurable ASV filtering
- BLAST reference-sequence retrieval
- Threshold-based taxonomic assignment
- Structured parameter experiment definitions
- Baseline-relative evaluation across processing stages
- Integrated synthesis of evaluation outputs
- Validation and diagnostic outputs
- Standardized visualizations and reports

The release is intended to provide a reproducible foundation for processing eDNA metabarcoding data and examining the sensitivity of analytical outcomes to bioinformatic parameter choices.

## Future development

Potential future development will focus on extending the analytical and reporting capabilities of the existing framework while preserving its modular architecture.

Areas for future development may include:

- ASV clustering, mock community comparisons and replicate post hoc analyses
- Effect on rare taxon/read retention and effect on biodiversity metrics
- Additional parameter experiments and evaluation metrics
- Expanded reference-database support and database-specific validation
- Additional marker genes and primer configurations
- Further integration of sample-level ecological and experimental metadata
- Expanded visualization and reporting functionality
- Additional validation and quality-control procedures
- Streamlined execution and resource-management options for larger datasets
- Improved support for reproducible publication-ready reporting

Future additions will be evaluated in the context of the existing workflow architecture rather than incorporated as independent, disconnected analysis steps.

## Citation and use

If you use or adapt this pipeline in research, please cite the associated repository and any publications or software resources that are identified in the project documentation.

The pipeline is provided as a research tool. Users are responsible for validating its configuration, reference resources, and analytical outputs for their specific study objectives.

For questions, suggestions, or contributions, please use the repository's issue-tracking and contribution mechanisms.

---

**Version:** 1.0  
**Status:** Initial release  
**Primary workflow:** Environmental DNA metabarcoding and parameter evaluation  
**Workflow orchestration:** Snakemake  
**Sequence processing:** QIIME 2 / DADA2
