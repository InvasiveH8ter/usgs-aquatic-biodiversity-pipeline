
# ============================================================
# EVALUATION WORKFLOW — SCHEMA V3
# ============================================================
#
# Purpose:
#   Quantify the consequences of processing and parameter
#   choices using existing pipeline outputs.
#
#   Evaluation is downstream and non-mutating. It does not
#   modify feature tables, representative sequences, or
#   taxonomy assignments.
#
# ACTIVE EVALUATION MODULES:
#
#   1. DADA2 parameter sensitivity
#   2. BLAST candidate retrieval-depth sensitivity
#   3. ASV filtering sensitivity
#   4. Taxonomic assignment threshold sensitivity
#
# IMPORTANT DISTINCTIONS:
#
#   evaluate_asv_filters.py:
#       Evaluates Phase 1 ASV filtering effects, including
#       downstream taxonomic retention and assignment changes.
#       Taxonomy thresholds are held at baseline.
#
#   evaluate_taxonomic_filtering.py:
#       Evaluates min_identity and min_query_coverage effects.
#       ASV filtering and BLAST retrieval are held at baseline.
#
# Visualization is intentionally downstream of this file.
#
# SCHEMA-V3 IDENTIFIERS:
#   marker
#   dada2_id
#   filtering_id
#   taxonomy_id
#
# ============================================================

from pathlib import Path
import re
import shlex


# ============================================================
# SHARED PATHS AND CONFIGURATION
# ============================================================

EVALUATION_RESULTS_ROOT = RESULTS_ROOT
EVALUATION_LOGS_ROOT = LOGS_ROOT

EVALUATION_RESULTS_DIR = (
    EVALUATION_RESULTS_ROOT / "evaluation"
)

EVALUATION_LOG_DIR = (
    EVALUATION_LOGS_ROOT / "evaluation"
)

EVALUATION_SCRIPT_DIR = (
    Path(BASE_DIR) / "workflow" / "scripts"
)

EVALUATION_CONFIG_FILE = (
    Path(BASE_DIR) / "config" / "config.yml"
)

EVALUATION_EXPERIMENTS_FILE = (
    Path(BASE_DIR) / "config" / "experiments.yml"
)

EVALUATION_METADATA_FILE = Path(METADATA_FILE)

DADA2_EXPORTS_DIR = (
    EVALUATION_RESULTS_ROOT / "exports" / "dada2"
)

FILTERING_RESULTS_DIR = (
    EVALUATION_RESULTS_ROOT / "filtering"
)

TAXONOMY_RESULTS_DIR = (
    EVALUATION_RESULTS_ROOT / "taxonomy"
)

EVALUATION_BASELINE_ID = BASELINE_ID

EVALUATION_REPLICATE_MANIFEST = Path(REPLICATE_MANIFEST)

EVALUATION_EXPECTED_MOCK_FILE = Path(MOCK_EXPECTED)


# ============================================================
# REGISTRY VALIDATION
# ============================================================

_REQUIRED_EVALUATION_REGISTRIES = {
    "MARKERS": MARKERS,
    "DADA2_IDS": DADA2_IDS,
    "FILTERING_IDS": FILTERING_IDS,
    "TAXONOMY_IDS": TAXONOMY_IDS,
    "FILTERING_CONFIGS": FILTERING_CONFIGS,
    "TAXONOMY_CONFIGS": TAXONOMY_CONFIGS,
    "BLAST_RETRIEVAL_IDS": BLAST_RETRIEVAL_IDS,
    "BLAST_RETRIEVAL_CONFIGS": BLAST_RETRIEVAL_CONFIGS,
}

for registry_name, registry_value in (
    _REQUIRED_EVALUATION_REGISTRIES.items()
):
    if not registry_value:
        raise ValueError(
            f"Evaluation requires a non-empty {registry_name}."
        )


for stage_name, identifiers in [
    ("DADA2", DADA2_IDS),
    ("Phase 1 filtering", FILTERING_IDS),
    ("Taxonomy", TAXONOMY_IDS),
    ("BLAST retrieval", BLAST_RETRIEVAL_IDS),
]:
    if len(identifiers) != len(set(identifiers)):
        raise ValueError(
            f"Duplicate identifiers detected in {stage_name}."
        )


for stage_name, identifiers in [
    ("DADA2", DADA2_IDS),
    ("Phase 1 filtering", FILTERING_IDS),
    ("Taxonomy", TAXONOMY_IDS),
    ("BLAST retrieval", BLAST_RETRIEVAL_IDS),
]:
    if EVALUATION_BASELINE_ID not in identifiers:
        raise ValueError(
            f"The evaluation baseline "
            f"{EVALUATION_BASELINE_ID!r} is not registered "
            f"for {stage_name}."
        )


for retrieval_id in BLAST_RETRIEVAL_IDS:
    if retrieval_id not in BLAST_RETRIEVAL_CONFIGS:
        raise ValueError(
            "BLAST retrieval configuration is missing for "
            f"{retrieval_id!r}."
        )


# ============================================================
# WILDCARD CONSTRAINTS
# ============================================================

def evaluation_wildcard_pattern(values):
    """
    Build a regular-expression alternative from registered IDs.

    Escaping prevents special characters in identifiers from
    being interpreted as regular-expression syntax.
    """

    return "|".join(
        re.escape(str(value))
        for value in values
    )


EVALUATION_MARKER_PATTERN = evaluation_wildcard_pattern(
    MARKERS
)

EVALUATION_DADA2_PATTERN = evaluation_wildcard_pattern(
    DADA2_IDS
)

EVALUATION_FILTERING_PATTERN = evaluation_wildcard_pattern(
    FILTERING_IDS
)


# ============================================================
# SHARED PATH HELPERS
# ============================================================

def evaluation_dada2_feature_table(marker, dada2_id):
    return (
        DADA2_EXPORTS_DIR
        / marker
        / dada2_id
        / "feature-table"
        / "feature-table.tsv"
    )


def evaluation_dada2_rep_seqs(marker, dada2_id):
    return (
        DADA2_EXPORTS_DIR
        / marker
        / dada2_id
        / "rep-seqs"
        / "dna-sequences.fasta"
    )


def evaluation_dada2_stats(marker, dada2_id):
    return (
        DADA2_EXPORTS_DIR
        / marker
        / dada2_id
        / "denoising-stats.tsv"
    )


def evaluation_unfiltered_blast_results(
    marker,
    retrieval_id,
):
    """
    Return unfiltered baseline-DADA2 BLAST results.

    The baseline retrieval output has no retrieval-ID
    subdirectory. Sensitivity outputs use their retrieval ID.
    """

    base_dir = (
        EVALUATION_RESULTS_ROOT
        / "blast"
        / marker
        / EVALUATION_BASELINE_ID
        / "unfiltered"
    )

    if retrieval_id == EVALUATION_BASELINE_ID:
        return base_dir / "blast_results.tsv"

    return (
        base_dir
        / retrieval_id
        / "blast_results.tsv"
    )


def evaluation_blast_retrieval_max_targets(retrieval_id):
    """
    Retrieve max_target_seqs from the experiment registry.
    """

    record = BLAST_RETRIEVAL_CONFIGS[retrieval_id]

    if not isinstance(record, dict):
        raise ValueError(
            "Unexpected BLAST retrieval configuration structure "
            f"for {retrieval_id!r}."
        )

    if "max_target_seqs" in record:
        value = record["max_target_seqs"]

    elif (
        "parameters" in record
        and isinstance(record["parameters"], dict)
        and "max_target_seqs" in record["parameters"]
    ):
        value = record["parameters"]["max_target_seqs"]

    else:
        raise ValueError(
            "Could not find max_target_seqs in the registered "
            f"BLAST retrieval configuration for {retrieval_id!r}."
        )

    if (
        isinstance(value, bool)
        or not isinstance(value, int)
        or value < 1
    ):
        raise ValueError(
            "Invalid max_target_seqs value for "
            f"{retrieval_id!r}: {value!r}"
        )

    return value


def evaluation_filtered_table(
    marker,
    dada2_id,
    filtering_id,
):
    return (
        FILTERING_RESULTS_DIR
        / marker
        / dada2_id
        / filtering_id
        / "filtered"
        / "feature-table.tsv"
    )


def evaluation_filtered_rep_seqs(
    marker,
    dada2_id,
    filtering_id,
):
    return (
        FILTERING_RESULTS_DIR
        / marker
        / dada2_id
        / filtering_id
        / "filtered"
        / "rep-seqs.fasta"
    )


def evaluation_filtering_summary(
    marker,
    dada2_id,
    filtering_id,
):
    return (
        FILTERING_RESULTS_DIR
        / marker
        / dada2_id
        / filtering_id
        / "treatment_summary.tsv"
    )


def evaluation_filtering_metrics(
    marker,
    dada2_id,
    filtering_id,
):
    return (
        FILTERING_RESULTS_DIR
        / marker
        / dada2_id
        / filtering_id
        / "asv_filter_metrics.tsv"
    )


def evaluation_contamination_screen(
    marker,
    dada2_id,
    filtering_id,
):
    return (
        FILTERING_RESULTS_DIR
        / marker
        / dada2_id
        / filtering_id
        / "contamination_screen.tsv"
    )


def evaluation_sample_classification(
    marker,
    dada2_id,
    filtering_id,
):
    return (
        FILTERING_RESULTS_DIR
        / marker
        / dada2_id
        / filtering_id
        / "sample_classification.tsv"
    )


def evaluation_removal_reasons(
    marker,
    dada2_id,
    filtering_id,
):
    return (
        FILTERING_RESULTS_DIR
        / marker
        / dada2_id
        / filtering_id
        / "asv_removal_reasons.tsv"
    )


def evaluation_taxonomy_assignments(
    marker,
    dada2_id,
    filtering_id,
    taxonomy_id,
):
    """
    Return filtered taxonomy assignments.

    Structure:
        taxonomy/{marker}/{dada2_id}/
            {filtering_id}/{taxonomy_id}/
                taxonomy_assignments.tsv
    """

    return (
        TAXONOMY_RESULTS_DIR
        / marker
        / dada2_id
        / filtering_id
        / taxonomy_id
        / "taxonomy_assignments.tsv"
    )


def evaluation_unfiltered_taxonomy_assignments(
    marker,
    dada2_id,
):
    """
    Return baseline-threshold taxonomy assignments from
    unfiltered representative sequences for the specified
    DADA2 configuration.

    Structure:
        taxonomy/{marker}/{dada2_id}/
            unfiltered/{baseline_id}/
                taxonomy_assignments.tsv
    """

    return (
        TAXONOMY_RESULTS_DIR
        / marker
        / dada2_id
        / "unfiltered"
        / EVALUATION_BASELINE_ID
        / "taxonomy_assignments.tsv"
    )


# ============================================================
# 1. DADA2 PARAMETER SENSITIVITY
# ============================================================

EVALUATE_DADA2_SCRIPT = (
    EVALUATION_SCRIPT_DIR / "evaluate_dada2.py"
)

EVALUATION_DADA2_RESULTS_DIR = (
    EVALUATION_RESULTS_DIR / "dada2"
)

EVALUATION_DADA2_LOG_DIR = (
    EVALUATION_LOG_DIR / "dada2"
)


# Expected DADA2 evaluation tables

DADA2_EVALUATION_TABLES = [
    "run_summary.tsv",
    "sample_metrics.tsv",
    "asv_prevalence.tsv",
    "input_validation.tsv",
    "pairwise_config_comparison.tsv",
    "sample_config_comparison.tsv",
    "taxonomy_run_summary.tsv",
    "taxonomy_assignment_comparison.tsv",
    "taxonomy_assignment_changes.tsv",
    "taxonomy_rank_comparison.tsv",
]


# Explicit DADA2 evaluation targets

EVALUATION_DADA2_TARGETS = [
    str(EVALUATION_DADA2_RESULTS_DIR / filename)
    for filename in DADA2_EVALUATION_TABLES
]


# ------------------------------------------------------------
# DADA2 feature-table dependencies
# ------------------------------------------------------------

EVALUATION_DADA2_FEATURE_TABLES = [
    str(evaluation_dada2_feature_table(marker, dada2_id))
    for marker in MARKERS
    for dada2_id in DADA2_IDS
]


# ------------------------------------------------------------
# DADA2 representative-sequence dependencies
# ------------------------------------------------------------

EVALUATION_DADA2_REP_SEQS = [
    str(evaluation_dada2_rep_seqs(marker, dada2_id))
    for marker in MARKERS
    for dada2_id in DADA2_IDS
]


# ------------------------------------------------------------
# DADA2 denoising-statistics dependencies
# ------------------------------------------------------------

EVALUATION_DADA2_STATS = [
    str(evaluation_dada2_stats(marker, dada2_id))
    for marker in MARKERS
    for dada2_id in DADA2_IDS
]


# ------------------------------------------------------------
# UNFILTERED BASELINE TAXONOMY DEPENDENCIES
# ------------------------------------------------------------
#
# These files are read internally by evaluate_dada2.py.
#
# They must therefore be declared as Snakemake inputs even
# though they are not passed as individual command-line
# arguments.
#
# This ensures that all marker × DADA2 combinations have
# their corresponding unfiltered baseline taxonomy
# assignments before DADA2 evaluation begins.
#
# Structure:
#   results/taxonomy/{marker}/{dada2_id}/
#       unfiltered/{baseline_id}/taxonomy_assignments.tsv
#
# ------------------------------------------------------------

EVALUATION_DADA2_TAXONOMY_ASSIGNMENTS = [
    str(
        evaluation_unfiltered_taxonomy_assignments(
            marker,
            dada2_id,
        )
    )
    for marker in MARKERS
    for dada2_id in DADA2_IDS
]


rule evaluate_dada2:
    input:
        config=str(EVALUATION_CONFIG_FILE),
        experiments=str(EVALUATION_EXPERIMENTS_FILE),
        script=str(EVALUATE_DADA2_SCRIPT),

        feature_tables=EVALUATION_DADA2_FEATURE_TABLES,
        rep_seqs=EVALUATION_DADA2_REP_SEQS,
        denoising_stats=EVALUATION_DADA2_STATS,

        taxonomy_assignments=(
            EVALUATION_DADA2_TAXONOMY_ASSIGNMENTS
        )

    output:
        run_summary=str(
            EVALUATION_DADA2_RESULTS_DIR
            / "run_summary.tsv"
        ),
        sample_metrics=str(
            EVALUATION_DADA2_RESULTS_DIR
            / "sample_metrics.tsv"
        ),
        asv_prevalence=str(
            EVALUATION_DADA2_RESULTS_DIR
            / "asv_prevalence.tsv"
        ),
        input_validation=str(
            EVALUATION_DADA2_RESULTS_DIR
            / "input_validation.tsv"
        ),
        pairwise_config_comparison=str(
            EVALUATION_DADA2_RESULTS_DIR
            / "pairwise_config_comparison.tsv"
        ),
        sample_config_comparison=str(
            EVALUATION_DADA2_RESULTS_DIR
            / "sample_config_comparison.tsv"
        ),
        taxonomy_run_summary=str(
            EVALUATION_DADA2_RESULTS_DIR
            / "taxonomy_run_summary.tsv"
        ),
        taxonomy_assignment_comparison=str(
            EVALUATION_DADA2_RESULTS_DIR
            / "taxonomy_assignment_comparison.tsv"
        ),
        taxonomy_assignment_changes=str(
            EVALUATION_DADA2_RESULTS_DIR
            / "taxonomy_assignment_changes.tsv"
        ),
        taxonomy_rank_comparison=str(
            EVALUATION_DADA2_RESULTS_DIR
            / "taxonomy_rank_comparison.tsv"
        )

    params:
        output_dir=str(EVALUATION_DADA2_RESULTS_DIR),
        results_dir=str(EVALUATION_RESULTS_ROOT),
        baseline_taxonomy_id=EVALUATION_BASELINE_ID

    threads: 1

    log:
        str(
            EVALUATION_DADA2_LOG_DIR
            / "evaluate_dada2.log"
        )

    shell:
        r"""
        set -euo pipefail

        mkdir -p "$(dirname {log:q})"

        python {input.script:q} \
            --config {input.config:q} \
            --experiments {input.experiments:q} \
            --results-dir {params.results_dir:q} \
            --baseline-taxonomy-id {params.baseline_taxonomy_id:q} \
            --output-dir {params.output_dir:q} \
            > {log:q} 2>&1
        """


# ============================================================
# 2. ASV FILTER SENSITIVITY
# ============================================================
#
# Evaluates the consequences of registered Phase 1 ASV
# filtering configurations across every DADA2 configuration.
#
# Experimental dimensions:
#
#   marker × DADA2 × filtering
#
# For each evaluation:
#
#   raw inputs:
#       matching marker and DADA2 configuration
#
#   filtered inputs:
#       matching marker, DADA2, and filtering configuration
#
#   baseline-filtered comparison:
#       matching marker and DADA2, baseline filtering
#
#   taxonomy references:
#       matching DADA2 configuration, baseline taxonomy
#
# This isolates ASV filtering effects while retaining
# configuration-matched upstream artifacts.
#
# ============================================================

EVALUATE_ASV_FILTERS_SCRIPT = (
    EVALUATION_SCRIPT_DIR / "evaluate_asv_filters.py"
)

EVALUATION_ASV_FILTERS_RESULTS_DIR = (
    EVALUATION_RESULTS_DIR / "asv_filters"
)

EVALUATION_ASV_FILTERS_LOG_DIR = (
    EVALUATION_LOG_DIR / "asv_filters"
)


# Expected ASV filtering evaluation tables

ASV_FILTERS_EVALUATION_TABLES = [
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


# Explicit ASV filtering evaluation targets

EVALUATION_ASV_FILTERS_TARGETS = expand(
    [
        str(
            EVALUATION_ASV_FILTERS_RESULTS_DIR
            / "{marker}"
            / "{dada2_id}"
            / "{filtering_id}"
            / "{table}"
        )
    ],
    marker=MARKERS,
    dada2_id=DADA2_IDS,
    filtering_id=FILTERING_IDS,
    table=ASV_FILTERS_EVALUATION_TABLES,
)


# ============================================================
# ASV FILTER SENSITIVITY
# ============================================================

rule evaluate_asv_filters:
    wildcard_constraints:
        marker=EVALUATION_MARKER_PATTERN,
        dada2_id=EVALUATION_DADA2_PATTERN,
        filtering_id=EVALUATION_FILTERING_PATTERN

    input:
        script=str(
            EVALUATE_ASV_FILTERS_SCRIPT
        ),

        metadata=str(
            EVALUATION_METADATA_FILE
        ),

        # ----------------------------------------------------
        # UNFILTERED DADA2 INPUTS
        # ----------------------------------------------------

        raw_table=lambda wildcards: str(
            evaluation_dada2_feature_table(
                wildcards.marker,
                wildcards.dada2_id,
            )
        ),

        raw_rep_seqs=lambda wildcards: str(
            evaluation_dada2_rep_seqs(
                wildcards.marker,
                wildcards.dada2_id,
            )
        ),

        # ----------------------------------------------------
        # SELECTED FILTERING TREATMENT
        # ----------------------------------------------------

        filtered_table=lambda wildcards: str(
            evaluation_filtered_table(
                wildcards.marker,
                wildcards.dada2_id,
                wildcards.filtering_id,
            )
        ),

        filtered_rep_seqs=lambda wildcards: str(
            evaluation_filtered_rep_seqs(
                wildcards.marker,
                wildcards.dada2_id,
                wildcards.filtering_id,
            )
        ),

        filtering_summary=lambda wildcards: str(
            evaluation_filtering_summary(
                wildcards.marker,
                wildcards.dada2_id,
                wildcards.filtering_id,
            )
        ),

        filtering_metrics=lambda wildcards: str(
            evaluation_filtering_metrics(
                wildcards.marker,
                wildcards.dada2_id,
                wildcards.filtering_id,
            )
        ),

        contamination_screen=lambda wildcards: str(
            evaluation_contamination_screen(
                wildcards.marker,
                wildcards.dada2_id,
                wildcards.filtering_id,
            )
        ),

        removal_reasons=lambda wildcards: str(
            evaluation_removal_reasons(
                wildcards.marker,
                wildcards.dada2_id,
                wildcards.filtering_id,
            )
        ),

        sample_classification=lambda wildcards: str(
            evaluation_sample_classification(
                wildcards.marker,
                wildcards.dada2_id,
                wildcards.filtering_id,
            )
        ),

        # ----------------------------------------------------
        # MATCHING DADA2 UNFILTERED TAXONOMY
        # ----------------------------------------------------

        unfiltered_taxonomy=lambda wildcards: str(
            evaluation_unfiltered_taxonomy_assignments(
                wildcards.marker,
                wildcards.dada2_id,
            )
        ),

        # ----------------------------------------------------
        # MATCHING DADA2 BASELINE-FILTERED COMPARISON
        # ----------------------------------------------------

        baseline_filtered_table=lambda wildcards: str(
            evaluation_filtered_table(
                wildcards.marker,
                wildcards.dada2_id,
                EVALUATION_BASELINE_ID,
            )
        ),

        baseline_filtered_taxonomy=lambda wildcards: str(
            evaluation_taxonomy_assignments(
                wildcards.marker,
                wildcards.dada2_id,
                EVALUATION_BASELINE_ID,
                EVALUATION_BASELINE_ID,
            )
        ),

        # ----------------------------------------------------
        # SELECTED TREATMENT TAXONOMY
        # ----------------------------------------------------

        filtered_taxonomy=lambda wildcards: str(
            evaluation_taxonomy_assignments(
                wildcards.marker,
                wildcards.dada2_id,
                wildcards.filtering_id,
                EVALUATION_BASELINE_ID,
            )
        )

    output:
        asv_metrics=str(
            EVALUATION_ASV_FILTERS_RESULTS_DIR
            / "{marker}"
            / "{dada2_id}"
            / "{filtering_id}"
            / "asv_metrics.tsv"
        ),

        filtering_summary=str(
            EVALUATION_ASV_FILTERS_RESULTS_DIR
            / "{marker}"
            / "{dada2_id}"
            / "{filtering_id}"
            / "filtering_summary.tsv"
        ),

        ntc_asv_metrics=str(
            EVALUATION_ASV_FILTERS_RESULTS_DIR
            / "{marker}"
            / "{dada2_id}"
            / "{filtering_id}"
            / "ntc_asv_metrics.tsv"
        ),

        ntc_summary=str(
            EVALUATION_ASV_FILTERS_RESULTS_DIR
            / "{marker}"
            / "{dada2_id}"
            / "{filtering_id}"
            / "ntc_summary.tsv"
        ),

        removal_reason_summary=str(
            EVALUATION_ASV_FILTERS_RESULTS_DIR
            / "{marker}"
            / "{dada2_id}"
            / "{filtering_id}"
            / "removal_reason_summary.tsv"
        ),

        sample_metrics=str(
            EVALUATION_ASV_FILTERS_RESULTS_DIR
            / "{marker}"
            / "{dada2_id}"
            / "{filtering_id}"
            / "sample_metrics.tsv"
        ),

        sequence_metrics=str(
            EVALUATION_ASV_FILTERS_RESULTS_DIR
            / "{marker}"
            / "{dada2_id}"
            / "{filtering_id}"
            / "sequence_metrics.tsv"
        ),

        taxonomy_assignment_changes=str(
            EVALUATION_ASV_FILTERS_RESULTS_DIR
            / "{marker}"
            / "{dada2_id}"
            / "{filtering_id}"
            / "taxonomy_assignment_changes.tsv"
        ),

        taxonomy_assignment_comparison=str(
            EVALUATION_ASV_FILTERS_RESULTS_DIR
            / "{marker}"
            / "{dada2_id}"
            / "{filtering_id}"
            / "taxonomy_assignment_comparison.tsv"
        ),

        taxonomy_retention_summary=str(
            EVALUATION_ASV_FILTERS_RESULTS_DIR
            / "{marker}"
            / "{dada2_id}"
            / "{filtering_id}"
            / "taxonomy_retention_summary.tsv"
        ),

        taxonomy_validation=str(
            EVALUATION_ASV_FILTERS_RESULTS_DIR
            / "{marker}"
            / "{dada2_id}"
            / "{filtering_id}"
            / "taxonomy_validation.tsv"
        )

    params:
        outdir=lambda wildcards, output: str(
            output.asv_metrics.rsplit("/", 1)[0]
        )

    threads: 1

    log:
        str(
            EVALUATION_ASV_FILTERS_LOG_DIR
            / "{marker}"
            / "{dada2_id}"
            / "{filtering_id}.log"
        )

    shell:
        r"""
        set -euo pipefail

        mkdir -p "$(dirname {log:q})"
        mkdir -p "$(dirname {output.asv_metrics:q})"

        python {input.script:q} \
            --raw-table {input.raw_table:q} \
            --filtered-table {input.filtered_table:q} \
            --raw-rep-seqs {input.raw_rep_seqs:q} \
            --filtered-rep-seqs {input.filtered_rep_seqs:q} \
            --filtering-summary {input.filtering_summary:q} \
            --filtering-metrics {input.filtering_metrics:q} \
            --contamination-screen {input.contamination_screen:q} \
            --removal-reasons {input.removal_reasons:q} \
            --sample-classification {input.sample_classification:q} \
            --metadata {input.metadata:q} \
            --unfiltered-taxonomy {input.unfiltered_taxonomy:q} \
            --baseline-filtered-table {input.baseline_filtered_table:q} \
            --baseline-filtered-taxonomy {input.baseline_filtered_taxonomy:q} \
            --filtered-taxonomy {input.filtered_taxonomy:q} \
            --marker {wildcards.marker:q} \
            --dada2-id {wildcards.dada2_id:q} \
            --filtering-id {wildcards.filtering_id:q} \
            --output-dir {params.outdir:q} \
            > {log:q} 2>&1
        """


# ============================================================
# 3. BLAST RETRIEVAL-DEPTH SENSITIVITY
# ============================================================

EVALUATE_BLAST_RETRIEVAL_SCRIPT = (
    EVALUATION_SCRIPT_DIR
    / "evaluate_blast_retrieval.py"
)

EVALUATION_BLAST_RETRIEVAL_RESULTS_DIR = (
    EVALUATION_RESULTS_DIR
    / "blast_retrieval"
)

EVALUATION_BLAST_RETRIEVAL_LOG_DIR = (
    EVALUATION_LOG_DIR
    / "blast_retrieval"
)


EVALUATION_BLAST_RETRIEVAL_TARGETS = expand(
    [
        str(
            EVALUATION_BLAST_RETRIEVAL_RESULTS_DIR
            / "{marker}"
            / "retrieval_summary.tsv"
        ),
        str(
            EVALUATION_BLAST_RETRIEVAL_RESULTS_DIR
            / "{marker}"
            / "asv_retrieval_comparison.tsv"
        ),
        str(
            EVALUATION_BLAST_RETRIEVAL_RESULTS_DIR
            / "{marker}"
            / "best_hit_stability.tsv"
        ),
        str(
            EVALUATION_BLAST_RETRIEVAL_RESULTS_DIR
            / "{marker}"
            / "reference_recovery.tsv"
        ),
    ],
    marker=MARKERS,
)


def evaluation_blast_retrieval_arguments(marker):
    """
    Construct individual CLI arguments for all registered
    retrieval-depth configurations.
    """

    arguments = []

    for retrieval_id in BLAST_RETRIEVAL_IDS:
        blast_path = evaluation_unfiltered_blast_results(
            marker,
            retrieval_id,
        )

        arguments.extend([
            "--blast-result",
            f"{retrieval_id}={blast_path}",
        ])

    for retrieval_id in BLAST_RETRIEVAL_IDS:
        max_targets = evaluation_blast_retrieval_max_targets(
            retrieval_id
        )

        arguments.extend([
            "--retrieval-config",
            f"{retrieval_id}={max_targets}",
        ])

    return arguments


rule evaluate_blast_retrieval:
    wildcard_constraints:
        marker=EVALUATION_MARKER_PATTERN

    input:
        script=str(
            EVALUATE_BLAST_RETRIEVAL_SCRIPT
        ),

        blast_results=lambda wildcards: [
            str(
                evaluation_unfiltered_blast_results(
                    wildcards.marker,
                    retrieval_id,
                )
            )
            for retrieval_id in BLAST_RETRIEVAL_IDS
        ]

    output:
        retrieval_summary=str(
            EVALUATION_BLAST_RETRIEVAL_RESULTS_DIR
            / "{marker}"
            / "retrieval_summary.tsv"
        ),

        asv_retrieval_comparison=str(
            EVALUATION_BLAST_RETRIEVAL_RESULTS_DIR
            / "{marker}"
            / "asv_retrieval_comparison.tsv"
        ),

        best_hit_stability=str(
            EVALUATION_BLAST_RETRIEVAL_RESULTS_DIR
            / "{marker}"
            / "best_hit_stability.tsv"
        ),

        reference_recovery=str(
            EVALUATION_BLAST_RETRIEVAL_RESULTS_DIR
            / "{marker}"
            / "reference_recovery.tsv"
        )

    params:
        outdir=lambda wildcards, output: str(
            output.retrieval_summary.rsplit("/", 1)[0]
        ),

        retrieval_arguments=lambda wildcards: (
            evaluation_blast_retrieval_arguments(
                wildcards.marker
            )
        )

    threads: 1

    log:
        str(
            EVALUATION_BLAST_RETRIEVAL_LOG_DIR
            / "{marker}.log"
        )

    shell:
        r"""
        set -euo pipefail

        mkdir -p "$(dirname {log:q})"
        mkdir -p "$(dirname {output.retrieval_summary:q})"

        python {input.script:q} \
            {params.retrieval_arguments:q} \
            --marker {wildcards.marker:q} \
            --output-dir {params.outdir:q} \
            > {log:q} 2>&1
        """


# ============================================================
# 4. TAXONOMY PARAMETER SENSITIVITY
# ============================================================
#
# Evaluates the effects of registered taxonomy assignment
# thresholds:
#
#   - min_identity
#   - min_query_coverage
#
# Holds constant:
#
#   - DADA2 configuration: baseline
#   - ASV filtering configuration: baseline
#   - BLAST retrieval configuration: baseline
#
# Compares taxonomy assignments generated under each
# registered taxonomy configuration.
#
# This module is distinct from ASV-filter sensitivity.
# It evaluates assignment-threshold effects, not the
# downstream taxonomic consequences of ASV removal.
#
# ============================================================

EVALUATE_TAXONOMY_SCRIPT = (
    EVALUATION_SCRIPT_DIR / "evaluate_taxonomic_filtering.py"
)

EVALUATION_TAXONOMY_RESULTS_DIR = (
    EVALUATION_RESULTS_DIR
    / "taxonomy"
)

EVALUATION_TAXONOMY_LOG_DIR = (
    EVALUATION_LOG_DIR
    / "taxonomy"
)


# Expected evaluation tables

TAXONOMY_EVALUATION_TABLES = [
    "taxonomy_run_summary.tsv",
    "taxonomic_rank_summary.tsv",
    "threshold_sensitivity.tsv",
    "asv_taxonomy_comparison.tsv",
    "assignment_changes.tsv",
]


# Explicit evaluation targets

EVALUATION_TAXONOMY_TARGETS = expand(
    str(
        EVALUATION_TAXONOMY_RESULTS_DIR
        / "{marker}"
        / "{table}"
    ),
    marker=MARKERS,
    table=TAXONOMY_EVALUATION_TABLES,
)


def evaluation_taxonomy_arguments(marker):
    """
    Construct individual taxonomy result and threshold
    arguments for every registered taxonomy configuration.

    These are the baseline-DADA2, baseline-filtered taxonomy
    assignments used to isolate taxonomy-threshold effects.
    """

    arguments = []

    for taxonomy_id in TAXONOMY_IDS:

        taxonomy_path = evaluation_taxonomy_assignments(
            marker,
            EVALUATION_BASELINE_ID,
            EVALUATION_BASELINE_ID,
            taxonomy_id,
        )

        taxonomy_config = TAXONOMY_CONFIGS[taxonomy_id]

        min_identity = taxonomy_config["min_identity"]
        min_query_coverage = taxonomy_config[
            "min_query_coverage"
        ]

        arguments.extend([
            "--taxonomy-result",
            f"{taxonomy_id}={taxonomy_path}",
            "--taxonomy-config",
            (
                f"{taxonomy_id}="
                f"{min_identity},{min_query_coverage}"
            ),
        ])

    return arguments


rule evaluate_taxonomic_filtering:
    wildcard_constraints:
        marker=EVALUATION_MARKER_PATTERN

    input:
        script=str(
            EVALUATE_TAXONOMY_SCRIPT
        ),

        taxonomy_results=lambda wildcards: [
            str(
                evaluation_taxonomy_assignments(
                    wildcards.marker,
                    EVALUATION_BASELINE_ID,
                    EVALUATION_BASELINE_ID,
                    taxonomy_id,
                )
            )
            for taxonomy_id in TAXONOMY_IDS
        ]

    output:
        taxonomy_run_summary=str(
            EVALUATION_TAXONOMY_RESULTS_DIR
            / "{marker}"
            / "taxonomy_run_summary.tsv"
        ),

        taxonomic_rank_summary=str(
            EVALUATION_TAXONOMY_RESULTS_DIR
            / "{marker}"
            / "taxonomic_rank_summary.tsv"
        ),

        threshold_sensitivity=str(
            EVALUATION_TAXONOMY_RESULTS_DIR
            / "{marker}"
            / "threshold_sensitivity.tsv"
        ),

        asv_taxonomy_comparison=str(
            EVALUATION_TAXONOMY_RESULTS_DIR
            / "{marker}"
            / "asv_taxonomy_comparison.tsv"
        ),

        assignment_changes=str(
            EVALUATION_TAXONOMY_RESULTS_DIR
            / "{marker}"
            / "assignment_changes.tsv"
        )

    params:
        outdir=lambda wildcards, output: (
            output.taxonomy_run_summary.rsplit("/", 1)[0]
        ),

        taxonomy_arguments=lambda wildcards: (
            evaluation_taxonomy_arguments(
                wildcards.marker
            )
        )

    threads: 1

    log:
        str(
            EVALUATION_TAXONOMY_LOG_DIR
            / "{marker}.log"
        )

    shell:
        r"""
        set -euo pipefail

        mkdir -p "$(dirname {log:q})"
        mkdir -p "$(dirname {output.taxonomy_run_summary:q})"

        python {input.script:q} \
            {params.taxonomy_arguments:q} \
            --baseline-id {EVALUATION_BASELINE_ID:q} \
            --marker {wildcards.marker:q} \
            --dada2-id {EVALUATION_BASELINE_ID:q} \
            --filtering-id {EVALUATION_BASELINE_ID:q} \
            --output-dir {params.outdir:q} \
            > {log:q} 2>&1
        """


# ============================================================
# EVALUATION MODULE TARGETS
# ============================================================

EVALUATION_MODULE_TARGETS = [

    # --------------------------------------------------------
    # DADA2 parameter sensitivity
    # --------------------------------------------------------

    *EVALUATION_DADA2_TARGETS,

    # --------------------------------------------------------
    # BLAST retrieval-depth sensitivity
    # --------------------------------------------------------

    *EVALUATION_BLAST_RETRIEVAL_TARGETS,

    # --------------------------------------------------------
    # ASV filtering sensitivity
    # --------------------------------------------------------

    *EVALUATION_ASV_FILTERS_TARGETS,

    # --------------------------------------------------------
    # Taxonomy assignment threshold sensitivity
    # --------------------------------------------------------

    *EVALUATION_TAXONOMY_TARGETS,

]


# ============================================================
# END EVALUATION WORKFLOW
# ============================================================
