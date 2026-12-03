# ============================================================
# VISUALIZATION WORKFLOW
# ============================================================
#
# Generates figures illustrating the effects of experimental
# parameter changes on:
#
#   1. Immediate outputs from the corresponding QIIME 2 phase.
#   2. Downstream outputs affected by those parameter changes.
#
# All visualizations use existing evaluation and synthesis
# outputs. No additional analytical processing is performed.
#
# Visualization groups:
#
#   1. DADA2 effects
#   2. ASV filtering effects
#   3. BLAST retrieval effects
#   4. Taxonomy threshold effects
#
# Each group has its own:
#
#   - Snakemake rule
#   - Python visualization script
#   - Explicit input dependencies
#   - Output directory
#   - Execution log
#
# Analysis and plotting logic lives in the corresponding
# scripts in workflow/scripts/.
#
# ============================================================


# ============================================================
# SHARED PATHS
# ============================================================

VISUALIZATION_RESULTS_ROOT = RESULTS_ROOT

VISUALIZATION_LOGS_ROOT = LOGS_ROOT

VISUALIZATION_RESULTS_DIR = (
    VISUALIZATION_RESULTS_ROOT
    / "visualization"
)


# ============================================================
# 1. DADA2 VISUALIZATION
# ============================================================

# ------------------------------------------------------------
# Paths
# ------------------------------------------------------------

DADA2_VISUALIZATION_RESULTS_DIR = (
    VISUALIZATION_RESULTS_DIR
    / "dada2"
)

DADA2_VISUALIZATION_FIGURES_DIR = (
    DADA2_VISUALIZATION_RESULTS_DIR
    / "figures"
)

DADA2_VISUALIZATION_MANIFEST = (
    DADA2_VISUALIZATION_RESULTS_DIR
    / "visualization_manifest.tsv"
)

DADA2_VISUALIZATION_REPORT = (
    DADA2_VISUALIZATION_RESULTS_DIR
    / "visualization_report.md"
)

DADA2_VISUALIZATION_LOG = (
    VISUALIZATION_LOGS_ROOT
    / "visualization"
    / "dada2_visualization.log"
)

DADA2_VISUALIZATION_SCRIPT = (
    BASE_DIR
    / "workflow"
    / "scripts"
    / "visualize_dada2_effects.py"
)


# ------------------------------------------------------------
# Synthesis dependencies
# ------------------------------------------------------------
#
# Explicit outputs declared by synthesize_dada2:
#
#   - configuration_metadata.tsv
#   - integrated_metrics.tsv
#   - baseline_effects.tsv
#
# ------------------------------------------------------------

DADA2_VISUALIZATION_SYNTHESIS_INPUTS = [
    str(path)
    for path in DADA2_SYNTHESIS_TARGETS
]


# ------------------------------------------------------------
# Visualization rule
# ------------------------------------------------------------

rule visualize_dada2_effects:
    input:
        synthesis=DADA2_VISUALIZATION_SYNTHESIS_INPUTS,
        script=str(DADA2_VISUALIZATION_SCRIPT)

    output:
        results=directory(
            str(DADA2_VISUALIZATION_RESULTS_DIR)
        )

    params:
        synthesis_dir=str(
            SYNTHESIS_DADA2_RESULTS_DIR
        ),

        output_dir=str(
            DADA2_VISUALIZATION_RESULTS_DIR
        )

    threads: 1

    log:
        str(DADA2_VISUALIZATION_LOG)

    shell:
        r"""
        set -euo pipefail

        mkdir -p "$(dirname {log:q})"
        mkdir -p {params.output_dir:q}

        python {input.script:q} \
            --synthesis-dir {params.synthesis_dir:q} \
            --output-dir {params.output_dir:q} \
            > {log:q} 2>&1
        """


# ============================================================
# 2. ASV FILTERING VISUALIZATION
# ============================================================

# ------------------------------------------------------------
# Paths
# ------------------------------------------------------------

ASV_FILTERING_VISUALIZATION_RESULTS_DIR = (
    VISUALIZATION_RESULTS_DIR
    / "asv_filtering"
)

ASV_FILTERING_VISUALIZATION_FIGURES_DIR = (
    ASV_FILTERING_VISUALIZATION_RESULTS_DIR
    / "figures"
)

ASV_FILTERING_VISUALIZATION_MANIFEST = (
    ASV_FILTERING_VISUALIZATION_RESULTS_DIR
    / "visualization_manifest.tsv"
)

ASV_FILTERING_VISUALIZATION_REPORT = (
    ASV_FILTERING_VISUALIZATION_RESULTS_DIR
    / "visualization_report.md"
)

ASV_FILTERING_VISUALIZATION_LOG = (
    VISUALIZATION_LOGS_ROOT
    / "visualization"
    / "asv_filtering_visualization.log"
)

ASV_FILTERING_VISUALIZATION_SCRIPT = (
    BASE_DIR
    / "workflow"
    / "scripts"
    / "visualize_asv_filtering_effects.py"
)


# ------------------------------------------------------------
# Synthesis dependencies
# ------------------------------------------------------------
#
# Explicit outputs declared by synthesize_asv_filtering:
#
#   - configuration_metadata.tsv
#   - integrated_metrics.tsv
#   - filtering_baseline_effects.tsv
#   - sample_baseline_effects.tsv
#   - taxonomy_baseline_effects.tsv
#   - taxonomy_comparison_diagnostics.tsv
#   - filtering_interaction_details.tsv
#   - summaries/filtering_strategy_summary.tsv
#   - summaries/filtering_by_dada2_summary.tsv
#   - summaries/filtering_interaction_summary.tsv
#
# ------------------------------------------------------------

ASV_FILTERING_VISUALIZATION_SYNTHESIS_INPUTS = [
    str(path)
    for path in ASV_FILTERING_SYNTHESIS_TARGETS
]


# ------------------------------------------------------------
# Visualization rule
# ------------------------------------------------------------

rule visualize_asv_filtering_effects:
    input:
        synthesis=ASV_FILTERING_VISUALIZATION_SYNTHESIS_INPUTS,
        script=str(ASV_FILTERING_VISUALIZATION_SCRIPT)

    output:
        results=directory(
            str(ASV_FILTERING_VISUALIZATION_RESULTS_DIR)
        )

    params:
        synthesis_dir=str(
            ASV_FILTERING_SYNTHESIS_RESULTS_DIR
        ),

        output_dir=str(
            ASV_FILTERING_VISUALIZATION_RESULTS_DIR
        )

    threads: 1

    log:
        str(ASV_FILTERING_VISUALIZATION_LOG)

    shell:
        r"""
        set -euo pipefail

        mkdir -p "$(dirname {log:q})"
        mkdir -p {params.output_dir:q}

        python {input.script:q} \
            --synthesis-dir {params.synthesis_dir:q} \
            --output-dir {params.output_dir:q} \
            > {log:q} 2>&1
        """


# ============================================================
# 3. BLAST RETRIEVAL VISUALIZATION
# ============================================================

# ------------------------------------------------------------
# Paths
# ------------------------------------------------------------

BLAST_VISUALIZATION_RESULTS_DIR = (
    VISUALIZATION_RESULTS_DIR
    / "blast"
)

BLAST_VISUALIZATION_SCRIPT = (
    BASE_DIR
    / "workflow"
    / "scripts"
    / "visualize_blast_effects.py"
)

BLAST_RETRIEVAL_EVALUATION_DIR = (
    RESULTS_ROOT
    / "evaluation"
    / "blast_retrieval"
)

BLAST_VISUALIZATION_LOG = (
    VISUALIZATION_LOGS_ROOT
    / "visualization"
    / "blast_visualization.log"
)


# ------------------------------------------------------------
# Evaluation dependencies
# ------------------------------------------------------------
#
# Explicit outputs declared by evaluate_blast_retrieval:
#
#   - retrieval_summary.tsv
#   - asv_retrieval_comparison.tsv
#   - best_hit_stability.tsv
#   - reference_recovery.tsv
#
# Four outputs per registered marker.
#
# ------------------------------------------------------------

BLAST_VISUALIZATION_MARKERS = MARKERS

BLAST_RETRIEVAL_EVALUATION_TABLES = [
    "retrieval_summary.tsv",
    "asv_retrieval_comparison.tsv",
    "best_hit_stability.tsv",
    "reference_recovery.tsv",
]

BLAST_RETRIEVAL_EVALUATION_INPUTS = expand(
    str(
        BLAST_RETRIEVAL_EVALUATION_DIR
        / "{marker}"
        / "{table}"
    ),
    marker=BLAST_VISUALIZATION_MARKERS,
    table=BLAST_RETRIEVAL_EVALUATION_TABLES,
)


# ------------------------------------------------------------
# Synthesis dependencies
# ------------------------------------------------------------
#
# Explicit outputs declared by synthesize_blast:
#
#   - configuration_metadata.tsv
#   - retrieval_summary_integrated.tsv
#   - integrated_metrics.tsv
#   - baseline_effects.tsv
#   - retrieval_depth_effects.tsv
#   - asv_retrieval_effects.tsv
#   - reference_recovery_long.tsv
#   - reference_recovery_summary.tsv
#   - first_pair_recovery_summary.tsv
#   - best_hit_stability_diagnostics.tsv
#   - best_hit_stability_summary.tsv
#   - retrieval_completeness_assessment.tsv
#   - synthesis_validation.tsv
#   - summaries/marker_summary.tsv
#   - summaries/retrieval_depth_summary.tsv
#   - summaries/best_hit_stability_summary.tsv
#
# ------------------------------------------------------------

BLAST_RETRIEVAL_SYNTHESIS_INPUTS = [
    str(path)
    for path in BLAST_SYNTHESIS_TARGETS
]


# ------------------------------------------------------------
# Visualization rule
# ------------------------------------------------------------

rule visualize_blast_effects:
    input:
        evaluation=BLAST_RETRIEVAL_EVALUATION_INPUTS,

        synthesis=BLAST_RETRIEVAL_SYNTHESIS_INPUTS,

        script=str(BLAST_VISUALIZATION_SCRIPT)

    output:
        results=directory(
            str(BLAST_VISUALIZATION_RESULTS_DIR)
        )

    params:
        synthesis_dir=str(
            SYNTHESIS_BLAST_RESULTS_DIR
        ),

        evaluation_dir=str(
            BLAST_RETRIEVAL_EVALUATION_DIR
        ),

        output_dir=str(
            BLAST_VISUALIZATION_RESULTS_DIR
        )

    threads: 1

    log:
        str(BLAST_VISUALIZATION_LOG)

    shell:
        r"""
        set -euo pipefail

        mkdir -p "$(dirname {log:q})"
        mkdir -p {params.output_dir:q}

        python {input.script:q} \
            --synthesis-dir {params.synthesis_dir:q} \
            --evaluation-dir {params.evaluation_dir:q} \
            --output-dir {params.output_dir:q} \
            > {log:q} 2>&1
        """


# ============================================================
# 4. TAXONOMY VISUALIZATION
# ============================================================

# ------------------------------------------------------------
# Paths
# ------------------------------------------------------------

TAXONOMY_VISUALIZATION_RESULTS_DIR = (
    VISUALIZATION_RESULTS_DIR
    / "taxonomy"
)

TAXONOMY_VISUALIZATION_SCRIPT = (
    BASE_DIR
    / "workflow"
    / "scripts"
    / "visualize_taxonomy_effects.py"
)

TAXONOMY_VISUALIZATION_LOG = (
    VISUALIZATION_LOGS_ROOT
    / "visualization"
    / "taxonomy_visualization.log"
)


# ------------------------------------------------------------
# Synthesis dependencies
# ------------------------------------------------------------
#
# Explicit outputs declared by synthesize_taxonomy:
#
#   - threshold_effects.tsv
#   - rank_threshold_effects.tsv
#
# ------------------------------------------------------------

TAXONOMY_VISUALIZATION_SYNTHESIS_INPUTS = [
    str(path)
    for path in TAXONOMY_SYNTHESIS_TARGETS
]


# ------------------------------------------------------------
# Visualization rule
# ------------------------------------------------------------

rule visualize_taxonomy_effects:
    input:
        synthesis=TAXONOMY_VISUALIZATION_SYNTHESIS_INPUTS,

        script=str(
            TAXONOMY_VISUALIZATION_SCRIPT
        )

    output:
        results=directory(
            str(TAXONOMY_VISUALIZATION_RESULTS_DIR)
        )

    params:
        synthesis_dir=str(
            SYNTHESIS_TAXONOMY_RESULTS_DIR
        ),

        output_dir=str(
            TAXONOMY_VISUALIZATION_RESULTS_DIR
        )

    threads: 1

    log:
        str(
            VISUALIZATION_LOGS_ROOT
            / "visualization"
            / "taxonomy_visualization.log"
        )

    shell:
        r"""
        set -euo pipefail

        mkdir -p "$(dirname {log:q})"
        mkdir -p {params.output_dir:q}

        python {input.script:q} \
            --synthesis-dir {params.synthesis_dir:q} \
            --output-dir {params.output_dir:q} \
            > {log:q} 2>&1
        """


# ============================================================
# VISUALIZATION TARGETS
# ============================================================

VISUALIZATION_MODULE_TARGETS = [
    str(DADA2_VISUALIZATION_RESULTS_DIR),
    str(ASV_FILTERING_VISUALIZATION_RESULTS_DIR),
    str(BLAST_VISUALIZATION_RESULTS_DIR),
    str(TAXONOMY_VISUALIZATION_RESULTS_DIR),
]