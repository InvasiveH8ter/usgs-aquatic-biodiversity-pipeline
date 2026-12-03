# ============================================================
# SYNTHESIS WORKFLOW
# ============================================================
#
# Integrates and interprets outputs from the evaluation
# workflow.
#
# Architectural principles:
#
#   1. Evaluation scripts calculate experimental metrics.
#   2. Synthesis scripts integrate and compare those metrics.
#   3. Synthesis does not modify evaluation outputs.
#   4. Each experimental stage has a dedicated synthesis rule
#      and script.
#   5. Synthesis rules explicitly declare files consumed by
#      downstream visualization rules.
#
# ============================================================


# ============================================================
# SHARED PATHS AND CONFIGURATION
# ============================================================

SYNTHESIS_RESULTS_ROOT = RESULTS_ROOT
SYNTHESIS_LOGS_ROOT = LOGS_ROOT

SYNTHESIS_RESULTS_DIR = (
    SYNTHESIS_RESULTS_ROOT / "synthesis"
)

SYNTHESIS_LOG_DIR = (
    SYNTHESIS_LOGS_ROOT / "synthesis"
)

SYNTHESIS_SCRIPT_DIR = (
    BASE_DIR / "workflow" / "scripts"
)

SYNTHESIS_CONFIG_FILE = (
    BASE_DIR / "config" / "config.yml"
)

SYNTHESIS_EXPERIMENTS_FILE = (
    BASE_DIR / "config" / "experiments.yml"
)


# ============================================================
# SHARED SYNTHESIS INPUTS
# ============================================================

SYNTHESIS_REGISTRY_FILE = (
    RESULTS_ROOT
    / "experiments"
    / "registry.tsv"
)

SYNTHESIS_BASELINE_ID = BASELINE_ID

SYNTHESIS_MARKERS = list(MARKERS)


# ============================================================
# EVALUATION INPUT DIRECTORIES
# ============================================================

SYNTHESIS_EVALUATION_RESULTS_DIR = (
    RESULTS_ROOT / "evaluation"
)

SYNTHESIS_EVALUATION_DADA2_DIR = (
    SYNTHESIS_EVALUATION_RESULTS_DIR / "dada2"
)

SYNTHESIS_EVALUATION_FILTERING_DIR = (
    SYNTHESIS_EVALUATION_RESULTS_DIR / "asv_filters"
)

SYNTHESIS_EVALUATION_BLAST_DIR = (
    SYNTHESIS_EVALUATION_RESULTS_DIR / "blast_retrieval"
)

SYNTHESIS_EVALUATION_TAXONOMY_DIR = (
    SYNTHESIS_EVALUATION_RESULTS_DIR / "taxonomy"
)


# ============================================================
# STAGE-SPECIFIC SYNTHESIS OUTPUT DIRECTORIES
# ============================================================

SYNTHESIS_DADA2_RESULTS_DIR = (
    SYNTHESIS_RESULTS_DIR / "dada2"
)

ASV_FILTERING_SYNTHESIS_RESULTS_DIR = (
    SYNTHESIS_RESULTS_DIR / "asv_filtering"
)

SYNTHESIS_BLAST_RESULTS_DIR = (
    SYNTHESIS_RESULTS_DIR / "blast_retrieval"
)

SYNTHESIS_TAXONOMY_RESULTS_DIR = (
    SYNTHESIS_RESULTS_DIR / "taxonomy"
)


# ============================================================
# SHARED PATH HELPERS
# ============================================================

def synthesis_evaluation_dada2_table(filename):
    """
    Return the path to a DADA2 evaluation output table.
    """

    return (
        SYNTHESIS_EVALUATION_DADA2_DIR / filename
    )


# ============================================================
# DADA2 SYNTHESIS INPUTS
# ============================================================

SYNTHESIS_DADA2_INPUTS = {
    "run_summary": synthesis_evaluation_dada2_table(
        "run_summary.tsv"
    ),

    "sample_metrics": synthesis_evaluation_dada2_table(
        "sample_metrics.tsv"
    ),

    "asv_prevalence": synthesis_evaluation_dada2_table(
        "asv_prevalence.tsv"
    ),

    "input_validation": synthesis_evaluation_dada2_table(
        "input_validation.tsv"
    ),

    "pairwise_config_comparison": (
        synthesis_evaluation_dada2_table(
            "pairwise_config_comparison.tsv"
        )
    ),

    "sample_config_comparison": (
        synthesis_evaluation_dada2_table(
            "sample_config_comparison.tsv"
        )
    ),

    "taxonomy_run_summary": synthesis_evaluation_dada2_table(
        "taxonomy_run_summary.tsv"
    ),

    "taxonomy_assignment_comparison": (
        synthesis_evaluation_dada2_table(
            "taxonomy_assignment_comparison.tsv"
        )
    ),

    "taxonomy_assignment_changes": (
        synthesis_evaluation_dada2_table(
            "taxonomy_assignment_changes.tsv"
        )
    ),

    "taxonomy_rank_comparison": (
        synthesis_evaluation_dada2_table(
            "taxonomy_rank_comparison.tsv"
        )
    ),
}


# ============================================================
# 1. DADA2 PARAMETER SENSITIVITY SYNTHESIS
# ============================================================

SYNTHESIZE_DADA2_SCRIPT = (
    SYNTHESIS_SCRIPT_DIR / "dada2_synthesis.py"
)


# ------------------------------------------------------------
# Visualization-facing synthesis outputs
# ------------------------------------------------------------

DADA2_SYNTHESIS_OUTPUT_FILES = [
    "configuration_metadata.tsv",
    "integrated_metrics.tsv",
    "baseline_effects.tsv",
]

DADA2_SYNTHESIS_TARGETS = [
    str(
        SYNTHESIS_DADA2_RESULTS_DIR / filename
    )
    for filename in DADA2_SYNTHESIS_OUTPUT_FILES
]


# ------------------------------------------------------------
# Synthesize DADA2 evaluation results
# ------------------------------------------------------------

rule synthesize_dada2:
    input:
        script=str(
            SYNTHESIZE_DADA2_SCRIPT
        ),

        registry=str(
            SYNTHESIS_REGISTRY_FILE
        ),

        experiments=str(
            SYNTHESIS_EXPERIMENTS_FILE
        ),

        run_summary=str(
            SYNTHESIS_DADA2_INPUTS["run_summary"]
        ),

        sample_metrics=str(
            SYNTHESIS_DADA2_INPUTS["sample_metrics"]
        ),

        asv_prevalence=str(
            SYNTHESIS_DADA2_INPUTS["asv_prevalence"]
        ),

        input_validation=str(
            SYNTHESIS_DADA2_INPUTS["input_validation"]
        ),

        pairwise_config_comparison=str(
            SYNTHESIS_DADA2_INPUTS[
                "pairwise_config_comparison"
            ]
        ),

        sample_config_comparison=str(
            SYNTHESIS_DADA2_INPUTS[
                "sample_config_comparison"
            ]
        ),

        taxonomy_run_summary=str(
            SYNTHESIS_DADA2_INPUTS[
                "taxonomy_run_summary"
            ]
        ),

        taxonomy_assignment_comparison=str(
            SYNTHESIS_DADA2_INPUTS[
                "taxonomy_assignment_comparison"
            ]
        ),

        taxonomy_assignment_changes=str(
            SYNTHESIS_DADA2_INPUTS[
                "taxonomy_assignment_changes"
            ]
        ),

        taxonomy_rank_comparison=str(
            SYNTHESIS_DADA2_INPUTS[
                "taxonomy_rank_comparison"
            ]
        )

    output:
        configuration_metadata=str(
            SYNTHESIS_DADA2_RESULTS_DIR
            / "configuration_metadata.tsv"
        ),

        integrated_metrics=str(
            SYNTHESIS_DADA2_RESULTS_DIR
            / "integrated_metrics.tsv"
        ),

        baseline_effects=str(
            SYNTHESIS_DADA2_RESULTS_DIR
            / "baseline_effects.tsv"
        )

    params:
        baseline_id=SYNTHESIS_BASELINE_ID,

        markers=",".join(
            SYNTHESIS_MARKERS
        ),

        evaluation_dir=str(
            SYNTHESIS_EVALUATION_DADA2_DIR
        ),

        output_dir=str(
            SYNTHESIS_DADA2_RESULTS_DIR
        )

    threads: 1

    log:
        str(
            SYNTHESIS_LOG_DIR
            / "dada2"
            / "synthesize_dada2.log"
        )

    shell:
        r"""
        set -euo pipefail

        mkdir -p "$(dirname {log:q})"
        mkdir -p {params.output_dir:q}

        python {input.script:q} \
            --registry {input.registry:q} \
            --experiments {input.experiments:q} \
            --evaluation-dir {params.evaluation_dir:q} \
            --baseline-id {params.baseline_id:q} \
            --markers {params.markers:q} \
            --output-dir {params.output_dir:q} \
            > {log:q} 2>&1
        """


# ============================================================
# 2. ASV FILTERING RESULTS SYNTHESIS
# ============================================================

ASV_FILTERING_SYNTHESIS_SCRIPT = (
    SYNTHESIS_SCRIPT_DIR
    / "asv_filtering_synthesis.py"
)


# ------------------------------------------------------------
# Evaluation input configuration
# ------------------------------------------------------------

ASV_FILTERING_MARKERS = MARKERS

ASV_FILTERING_DADA2_CONFIGS = DADA2_IDS

ASV_FILTERING_CONFIGS = FILTERING_IDS

ASV_FILTERING_EVALUATION_DIR = (
    RESULTS_ROOT
    / "evaluation"
    / "asv_filters"
)


# ------------------------------------------------------------
# Expected evaluation tables
# ------------------------------------------------------------

ASV_FILTERING_EVALUATION_TABLES = [
    "asv_metrics.tsv",
    "filtering_summary.tsv",
    "ntc_asv_metrics.tsv",
    "ntc_summary.tsv",
    "removal_reason_summary.tsv",
    "sample_metrics.tsv",
    "sequence_metrics.tsv",
    "taxonomy_assignment_changes.tsv",
    "taxonomy_assignment_comparison.tsv",
    "taxonomy_retention_summary.tsv",
    "taxonomy_validation.tsv",
]


# ------------------------------------------------------------
# Explicit evaluation dependencies
# ------------------------------------------------------------

ASV_FILTERING_EVALUATION_INPUTS = expand(
    str(
        ASV_FILTERING_EVALUATION_DIR
        / "{marker}"
        / "{dada2_id}"
        / "{filtering_id}"
        / "{table}"
    ),
    marker=ASV_FILTERING_MARKERS,
    dada2_id=ASV_FILTERING_DADA2_CONFIGS,
    filtering_id=ASV_FILTERING_CONFIGS,
    table=ASV_FILTERING_EVALUATION_TABLES,
)


# ------------------------------------------------------------
# Visualization-facing synthesis outputs
# ------------------------------------------------------------

ASV_FILTERING_SYNTHESIS_OUTPUT_FILES = [
    "configuration_metadata.tsv",
    "integrated_metrics.tsv",
    "filtering_baseline_effects.tsv",
    "sample_baseline_effects.tsv",
    "taxonomy_baseline_effects.tsv",
    "taxonomy_comparison_diagnostics.tsv",
    "filtering_interaction_details.tsv",
    "summaries/filtering_strategy_summary.tsv",
    "summaries/filtering_by_dada2_summary.tsv",
    "summaries/filtering_interaction_summary.tsv",
]

ASV_FILTERING_SYNTHESIS_TARGETS = [
    str(
        ASV_FILTERING_SYNTHESIS_RESULTS_DIR / filename
    )
    for filename in ASV_FILTERING_SYNTHESIS_OUTPUT_FILES
]


# ------------------------------------------------------------
# Synthesize ASV filtering evaluation results
# ------------------------------------------------------------

rule synthesize_asv_filtering:
    input:
        script=str(
            ASV_FILTERING_SYNTHESIS_SCRIPT
        ),

        registry=str(
            SYNTHESIS_REGISTRY_FILE
        ),

        evaluation_tables=ASV_FILTERING_EVALUATION_INPUTS

    output:
        configuration_metadata=str(
            ASV_FILTERING_SYNTHESIS_RESULTS_DIR
            / "configuration_metadata.tsv"
        ),

        integrated_metrics=str(
            ASV_FILTERING_SYNTHESIS_RESULTS_DIR
            / "integrated_metrics.tsv"
        ),

        filtering_baseline_effects=str(
            ASV_FILTERING_SYNTHESIS_RESULTS_DIR
            / "filtering_baseline_effects.tsv"
        ),

        sample_baseline_effects=str(
            ASV_FILTERING_SYNTHESIS_RESULTS_DIR
            / "sample_baseline_effects.tsv"
        ),

        taxonomy_baseline_effects=str(
            ASV_FILTERING_SYNTHESIS_RESULTS_DIR
            / "taxonomy_baseline_effects.tsv"
        ),

        taxonomy_comparison_diagnostics=str(
            ASV_FILTERING_SYNTHESIS_RESULTS_DIR
            / "taxonomy_comparison_diagnostics.tsv"
        ),

        filtering_interaction_details=str(
            ASV_FILTERING_SYNTHESIS_RESULTS_DIR
            / "filtering_interaction_details.tsv"
        ),

        filtering_strategy_summary=str(
            ASV_FILTERING_SYNTHESIS_RESULTS_DIR
            / "summaries"
            / "filtering_strategy_summary.tsv"
        ),

        filtering_by_dada2_summary=str(
            ASV_FILTERING_SYNTHESIS_RESULTS_DIR
            / "summaries"
            / "filtering_by_dada2_summary.tsv"
        ),

        filtering_interaction_summary=str(
            ASV_FILTERING_SYNTHESIS_RESULTS_DIR
            / "summaries"
            / "filtering_interaction_summary.tsv"
        )

    params:
        evaluation_dir=str(
            ASV_FILTERING_EVALUATION_DIR
        ),

        output_dir=str(
            ASV_FILTERING_SYNTHESIS_RESULTS_DIR
        )

    threads: 1

    resources:
        mem_mb=4096

    log:
        str(
            SYNTHESIS_LOG_DIR
            / "asv_filtering"
            / "synthesize_asv_filtering.log"
        )

    shell:
        r"""
        set -euo pipefail

        mkdir -p "$(dirname {log:q})"
        mkdir -p {params.output_dir:q}
        mkdir -p {params.output_dir:q}/summaries

        python {input.script:q} \
            --registry {input.registry:q} \
            --evaluation-dir {params.evaluation_dir:q} \
            --outdir {params.output_dir:q} \
            --verbose \
            > {log:q} 2>&1
        """


# ============================================================
# 3. BLAST RETRIEVAL-DEPTH SENSITIVITY SYNTHESIS
# ============================================================

SYNTHESIZE_BLAST_SCRIPT = (
    SYNTHESIS_SCRIPT_DIR
    / "blast_retrieval_synthesis.py"
)


# ------------------------------------------------------------
# Evaluation configuration
# ------------------------------------------------------------

BLAST_SYNTHESIS_MARKERS = MARKERS

BLAST_RETRIEVAL_SYNTHESIS_IDS = BLAST_RETRIEVAL_IDS

BLAST_EVALUATION_DIR = (
    RESULTS_ROOT
    / "evaluation"
    / "blast_retrieval"
)


# ------------------------------------------------------------
# Expected evaluation tables
# ------------------------------------------------------------

BLAST_EVALUATION_TABLES = [
    "retrieval_summary.tsv",
    "asv_retrieval_comparison.tsv",
    "best_hit_stability.tsv",
    "reference_recovery.tsv",
]


# ------------------------------------------------------------
# Explicit evaluation dependencies
# ------------------------------------------------------------

BLAST_EVALUATION_INPUTS = expand(
    str(
        BLAST_EVALUATION_DIR
        / "{marker}"
        / "{table}"
    ),
    marker=BLAST_SYNTHESIS_MARKERS,
    table=BLAST_EVALUATION_TABLES,
)


# ------------------------------------------------------------
# Visualization-facing synthesis outputs
# ------------------------------------------------------------

BLAST_SYNTHESIS_OUTPUT_FILES = [
    "configuration_metadata.tsv",
    "retrieval_summary_integrated.tsv",
    "integrated_metrics.tsv",
    "baseline_effects.tsv",
    "retrieval_depth_effects.tsv",
    "asv_retrieval_effects.tsv",
    "reference_recovery_long.tsv",
    "reference_recovery_summary.tsv",
    "first_pair_recovery_summary.tsv",
    "best_hit_stability_diagnostics.tsv",
    "best_hit_stability_summary.tsv",
    "retrieval_completeness_assessment.tsv",
    "synthesis_validation.tsv",
    "summaries/marker_summary.tsv",
    "summaries/retrieval_depth_summary.tsv",
    "summaries/best_hit_stability_summary.tsv",
]

BLAST_SYNTHESIS_TARGETS = [
    str(
        SYNTHESIS_BLAST_RESULTS_DIR / filename
    )
    for filename in BLAST_SYNTHESIS_OUTPUT_FILES
]


# ------------------------------------------------------------
# Synthesize BLAST retrieval evaluation results
# ------------------------------------------------------------

rule synthesize_blast:
    input:
        script=str(
            SYNTHESIZE_BLAST_SCRIPT
        ),

        registry=str(
            SYNTHESIS_REGISTRY_FILE
        ),

        evaluation_tables=BLAST_EVALUATION_INPUTS

    output:
        configuration_metadata=str(
            SYNTHESIS_BLAST_RESULTS_DIR
            / "configuration_metadata.tsv"
        ),

        retrieval_summary_integrated=str(
            SYNTHESIS_BLAST_RESULTS_DIR
            / "retrieval_summary_integrated.tsv"
        ),

        integrated_metrics=str(
            SYNTHESIS_BLAST_RESULTS_DIR
            / "integrated_metrics.tsv"
        ),

        baseline_effects=str(
            SYNTHESIS_BLAST_RESULTS_DIR
            / "baseline_effects.tsv"
        ),

        retrieval_depth_effects=str(
            SYNTHESIS_BLAST_RESULTS_DIR
            / "retrieval_depth_effects.tsv"
        ),

        asv_retrieval_effects=str(
            SYNTHESIS_BLAST_RESULTS_DIR
            / "asv_retrieval_effects.tsv"
        ),

        reference_recovery_long=str(
            SYNTHESIS_BLAST_RESULTS_DIR
            / "reference_recovery_long.tsv"
        ),

        reference_recovery_summary=str(
            SYNTHESIS_BLAST_RESULTS_DIR
            / "reference_recovery_summary.tsv"
        ),

        first_pair_recovery_summary=str(
            SYNTHESIS_BLAST_RESULTS_DIR
            / "first_pair_recovery_summary.tsv"
        ),

        best_hit_stability_diagnostics=str(
            SYNTHESIS_BLAST_RESULTS_DIR
            / "best_hit_stability_diagnostics.tsv"
        ),

        best_hit_stability_summary=str(
            SYNTHESIS_BLAST_RESULTS_DIR
            / "best_hit_stability_summary.tsv"
        ),

        retrieval_completeness_assessment=str(
            SYNTHESIS_BLAST_RESULTS_DIR
            / "retrieval_completeness_assessment.tsv"
        ),

        synthesis_validation=str(
            SYNTHESIS_BLAST_RESULTS_DIR
            / "synthesis_validation.tsv"
        ),

        marker_summary=str(
            SYNTHESIS_BLAST_RESULTS_DIR
            / "summaries"
            / "marker_summary.tsv"
        ),

        retrieval_depth_summary=str(
            SYNTHESIS_BLAST_RESULTS_DIR
            / "summaries"
            / "retrieval_depth_summary.tsv"
        ),

        best_hit_stability_summary_aggregate=str(
            SYNTHESIS_BLAST_RESULTS_DIR
            / "summaries"
            / "best_hit_stability_summary.tsv"
        )

    params:
        evaluation_dir=str(
            BLAST_EVALUATION_DIR
        ),

        output_dir=str(
            SYNTHESIS_BLAST_RESULTS_DIR
        )

    threads: 1

    resources:
        mem_mb=8192

    log:
        str(
            SYNTHESIS_LOG_DIR
            / "blast_retrieval"
            / "synthesize_blast.log"
        )

    shell:
        r"""
        set -euo pipefail

        mkdir -p "$(dirname {log:q})"
        mkdir -p {params.output_dir:q}
        mkdir -p {params.output_dir:q}/summaries

        python {input.script:q} \
            --registry {input.registry:q} \
            --evaluation-dir {params.evaluation_dir:q} \
            --outdir {params.output_dir:q} \
            --verbose \
            > {log:q} 2>&1
        """


# ============================================================
# 4. TAXONOMY ASSIGNMENT SENSITIVITY SYNTHESIS
# ============================================================

SYNTHESIZE_TAXONOMY_SCRIPT = (
    SYNTHESIS_SCRIPT_DIR
    / "taxonomy_synthesis.py"
)


# ------------------------------------------------------------
# Evaluation configuration
# ------------------------------------------------------------

TAXONOMY_SYNTHESIS_MARKERS = MARKERS

TAXONOMY_SYNTHESIS_IDS = TAXONOMY_IDS

TAXONOMY_EVALUATION_DIR = (
    RESULTS_ROOT
    / "evaluation"
    / "taxonomy"
)


# ------------------------------------------------------------
# Expected evaluation tables
# ------------------------------------------------------------

TAXONOMY_EVALUATION_TABLES = [
    "taxonomy_run_summary.tsv",
    "taxonomic_rank_summary.tsv",
    "threshold_sensitivity.tsv",
    "asv_taxonomy_comparison.tsv",
    "assignment_changes.tsv",
]


# ------------------------------------------------------------
# Explicit evaluation dependencies
# ------------------------------------------------------------

TAXONOMY_EVALUATION_INPUTS = expand(
    str(
        TAXONOMY_EVALUATION_DIR
        / "{marker}"
        / "{table}"
    ),
    marker=TAXONOMY_SYNTHESIS_MARKERS,
    table=TAXONOMY_EVALUATION_TABLES,
)


# ------------------------------------------------------------
# Visualization-facing synthesis outputs
# ------------------------------------------------------------

TAXONOMY_SYNTHESIS_OUTPUT_FILES = [
    "threshold_effects.tsv",
    "rank_threshold_effects.tsv",
]

TAXONOMY_SYNTHESIS_TARGETS = [
    str(
        SYNTHESIS_TAXONOMY_RESULTS_DIR / filename
    )
    for filename in TAXONOMY_SYNTHESIS_OUTPUT_FILES
]


# ------------------------------------------------------------
# Synthesize taxonomy evaluation results
# ------------------------------------------------------------

rule synthesize_taxonomy:
    input:
        script=str(
            SYNTHESIZE_TAXONOMY_SCRIPT
        ),

        registry=str(
            SYNTHESIS_REGISTRY_FILE
        ),

        evaluation_tables=TAXONOMY_EVALUATION_INPUTS

    output:
        threshold_effects=str(
            SYNTHESIS_TAXONOMY_RESULTS_DIR
            / "threshold_effects.tsv"
        ),

        rank_threshold_effects=str(
            SYNTHESIS_TAXONOMY_RESULTS_DIR
            / "rank_threshold_effects.tsv"
        )

    params:
        evaluation_dir=str(
            TAXONOMY_EVALUATION_DIR
        ),

        output_dir=str(
            SYNTHESIS_TAXONOMY_RESULTS_DIR
        )

    threads: 1

    resources:
        mem_mb=4096

    log:
        str(
            SYNTHESIS_LOG_DIR
            / "taxonomy"
            / "synthesize_taxonomy.log"
        )

    shell:
        r"""
        set -euo pipefail

        mkdir -p "$(dirname {log:q})"
        mkdir -p {params.output_dir:q}

        python {input.script:q} \
            --registry {input.registry:q} \
            --evaluation-dir {params.evaluation_dir:q} \
            --outdir {params.output_dir:q} \
            --verbose \
            > {log:q} 2>&1
        """


# ============================================================
# SYNTHESIS TARGETS
# ============================================================

SYNTHESIS_MODULE_TARGETS = [
    *DADA2_SYNTHESIS_TARGETS,
    *ASV_FILTERING_SYNTHESIS_TARGETS,
    *BLAST_SYNTHESIS_TARGETS,
    *TAXONOMY_SYNTHESIS_TARGETS,
]