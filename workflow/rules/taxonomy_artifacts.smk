# ============================================================
# TAXONOMY ARTIFACT GENERATION
#
# Generates taxonomic assignment artifacts for all registered
# DADA2, ASV filtering, taxonomy-threshold, and BLAST retrieval
# experiments.
#
# This module generates analytical artifacts only.
# Evaluation and comparison are handled by separate modules.
#
# BRANCH 1: FILTERED FACTORIAL TAXONOMY
#
#   marker
#   × DADA2 configuration
#   × Phase 1 filtering experiment
#   × taxonomy experiment
#
# BRANCH 2: UNFILTERED BASELINE TAXONOMY
#
#   marker
#   × DADA2 configuration
#   × baseline BLAST retrieval
#   × baseline taxonomy
#
# BRANCH 3: UNFILTERED RETRIEVAL-DEPTH × TAXONOMY FACTORIAL
#
#   marker
#   × baseline DADA2
#   × BLAST retrieval sensitivity
#   × taxonomy experiment
#
# STANDARDIZED OUTPUT STRUCTURE
#
# Filtered:
#   results/taxonomy/{marker}/{dada2_id}/{filtering_id}/{taxonomy_id}/
#
# Unfiltered baseline:
#   results/taxonomy/{marker}/{dada2_id}/unfiltered/{taxonomy_id}/
#
# Unfiltered retrieval sensitivity:
#   results/taxonomy/{marker}/baseline/unfiltered/{retrieval_id}/{taxonomy_id}/
# ============================================================

import re
from pathlib import Path


# ============================================================
# CONFIGURATION
# ============================================================

TAXONOMY_RESULTS_ROOT = Path(RESULTS_ROOT)
TAXONOMY_LOGS_ROOT = Path(LOGS_ROOT)

TAXONOMY_SCRIPT = (
    Path(BASE_DIR)
    / "workflow"
    / "scripts"
    / "apply_taxonomy_filters.py"
)


# ============================================================
# VALIDATE SHARED REGISTRY DEFINITIONS
# ============================================================

required_registry_names = [
    "DADA2_IDS",
    "FILTERING_IDS",
    "TAXONOMY_IDS",
    "TAXONOMY_CONFIGS",
    "MARKERS",
    "BLAST_RETRIEVAL_IDS",
    "BLAST_RETRIEVAL_CONFIGS",
    "BLAST_RETRIEVAL_SENSITIVITY_IDS",
]

missing_registry_names = [
    name
    for name in required_registry_names
    if name not in globals()
]

if missing_registry_names:
    raise ValueError(
        "Missing required experiment registry definitions: "
        + ", ".join(missing_registry_names)
    )

if not DADA2_IDS:
    raise ValueError("No DADA2 configurations are registered.")

if not FILTERING_IDS:
    raise ValueError("No filtering experiments are registered.")

if not TAXONOMY_IDS:
    raise ValueError("No taxonomy experiments are registered.")

if not MARKERS:
    raise ValueError("No markers are configured.")

if not BLAST_RETRIEVAL_SENSITIVITY_IDS:
    raise ValueError(
        "No BLAST retrieval sensitivity experiments are registered."
    )


# ============================================================
# VALIDATE TAXONOMY CONFIGURATIONS
# ============================================================

TAXONOMY_REQUIRED_PARAMETERS = {
    "min_identity",
    "min_query_coverage",
    "max_evalue",
}

if set(TAXONOMY_IDS) != set(TAXONOMY_CONFIGS):
    raise ValueError(
        "TAXONOMY_IDS and TAXONOMY_CONFIGS contain different "
        "experiment IDs. "
        f"IDs without configurations: "
        f"{sorted(set(TAXONOMY_IDS) - set(TAXONOMY_CONFIGS))}; "
        f"configurations without IDs: "
        f"{sorted(set(TAXONOMY_CONFIGS) - set(TAXONOMY_IDS))}"
    )

for taxonomy_id in TAXONOMY_IDS:

    parameters = TAXONOMY_CONFIGS[taxonomy_id]

    if not isinstance(parameters, dict):
        raise ValueError(
            f"{taxonomy_id}: taxonomy configuration must be a mapping."
        )

    missing_parameters = (
        TAXONOMY_REQUIRED_PARAMETERS
        - set(parameters)
    )

    if missing_parameters:
        raise ValueError(
            f"{taxonomy_id}: missing taxonomy parameters: "
            f"{sorted(missing_parameters)}"
        )

    identity = float(parameters["min_identity"])
    coverage = float(parameters["min_query_coverage"])
    evalue = float(parameters["max_evalue"])

    if not 0 <= identity <= 100:
        raise ValueError(
            f"{taxonomy_id}: min_identity must be between 0 and 100."
        )

    if not 0 <= coverage <= 100:
        raise ValueError(
            f"{taxonomy_id}: min_query_coverage must be between 0 and 100."
        )

    if evalue < 0:
        raise ValueError(
            f"{taxonomy_id}: max_evalue must be non-negative."
        )


# ============================================================
# VALIDATE BASELINE CONFIGURATIONS
# ============================================================

if BASELINE_ID not in DADA2_IDS:
    raise ValueError(
        f"Baseline ID {BASELINE_ID!r} is not registered "
        "as a DADA2 configuration."
    )

if BASELINE_ID not in TAXONOMY_IDS:
    raise ValueError(
        f"Baseline ID {BASELINE_ID!r} is not registered "
        "as a taxonomy configuration."
    )

if BASELINE_ID not in BLAST_RETRIEVAL_IDS:
    raise ValueError(
        f"Baseline ID {BASELINE_ID!r} is not registered "
        "as a BLAST retrieval configuration."
    )


# ============================================================
# VALIDATE BLAST RETRIEVAL CONFIGURATIONS
# ============================================================

if set(BLAST_RETRIEVAL_IDS) != set(BLAST_RETRIEVAL_CONFIGS):
    raise ValueError(
        "BLAST_RETRIEVAL_IDS and BLAST_RETRIEVAL_CONFIGS "
        "contain different experiment IDs."
    )

for retrieval_id in BLAST_RETRIEVAL_SENSITIVITY_IDS:

    if retrieval_id not in BLAST_RETRIEVAL_CONFIGS:
        raise ValueError(
            f"Missing BLAST retrieval configuration: {retrieval_id}"
        )

    if retrieval_id == BASELINE_ID:
        raise ValueError(
            "The BLAST retrieval sensitivity IDs must not include "
            "the baseline configuration."
        )

    parameters = BLAST_RETRIEVAL_CONFIGS[retrieval_id]

    if "max_target_seqs" not in parameters:
        raise ValueError(
            f"{retrieval_id}: missing max_target_seqs."
        )

    if int(parameters["max_target_seqs"]) <= 0:
        raise ValueError(
            f"{retrieval_id}: max_target_seqs must be positive."
        )


# ============================================================
# DEFINE FILTERED FACTORIAL TAXONOMY RUNS
# ============================================================

TAXONOMY_FILTER_RUNS = [
    (
        dada2_id,
        filtering_id,
        taxonomy_id
    )
    for dada2_id in DADA2_IDS
    for filtering_id in FILTERING_IDS
    for taxonomy_id in TAXONOMY_IDS
]

TAXONOMY_FILTER_VALID_RUNS = set(
    TAXONOMY_FILTER_RUNS
)

if len(TAXONOMY_FILTER_VALID_RUNS) != len(TAXONOMY_FILTER_RUNS):
    raise ValueError(
        "Duplicate DADA2/filtering/taxonomy combinations detected."
    )


# ============================================================
# OUTPUT PATH HELPERS
# ============================================================

def taxonomy_output_dir(
    marker,
    dada2_id,
    filtering_id,
    taxonomy_id
):
    return (
        TAXONOMY_RESULTS_ROOT
        / "taxonomy"
        / marker
        / dada2_id
        / filtering_id
        / taxonomy_id
    )


def taxonomy_assignments_path(
    marker,
    dada2_id,
    filtering_id,
    taxonomy_id
):
    return str(
        taxonomy_output_dir(
            marker,
            dada2_id,
            filtering_id,
            taxonomy_id
        )
        / "taxonomy_assignments.tsv"
    )


def taxonomy_hit_details_path(
    marker,
    dada2_id,
    filtering_id,
    taxonomy_id
):
    return str(
        taxonomy_output_dir(
            marker,
            dada2_id,
            filtering_id,
            taxonomy_id
        )
        / "taxonomy_hit_details.tsv"
    )


def taxonomy_summary_path(
    marker,
    dada2_id,
    filtering_id,
    taxonomy_id
):
    return str(
        taxonomy_output_dir(
            marker,
            dada2_id,
            filtering_id,
            taxonomy_id
        )
        / "taxonomy_summary.tsv"
    )


def taxonomy_rank_summary_path(
    marker,
    dada2_id,
    filtering_id,
    taxonomy_id
):
    return str(
        taxonomy_output_dir(
            marker,
            dada2_id,
            filtering_id,
            taxonomy_id
        )
        / "taxonomy_rank_summary.tsv"
    )


def taxonomy_unassigned_path(
    marker,
    dada2_id,
    filtering_id,
    taxonomy_id
):
    return str(
        taxonomy_output_dir(
            marker,
            dada2_id,
            filtering_id,
            taxonomy_id
        )
        / "taxonomy_unassigned.tsv"
    )


# ============================================================
# UNFILTERED BASELINE OUTPUT PATHS
#
# Standardized structure:
#
# results/taxonomy/{marker}/{dada2_id}/unfiltered/baseline/
# ============================================================

def taxonomy_unfiltered_baseline_output_dir(
    marker,
    dada2_id,
    taxonomy_id
):
    return (
        TAXONOMY_RESULTS_ROOT
        / "taxonomy"
        / marker
        / dada2_id
        / "unfiltered"
        / taxonomy_id
    )


def taxonomy_unfiltered_baseline_assignments_path(
    marker,
    dada2_id,
    taxonomy_id
):
    return str(
        taxonomy_unfiltered_baseline_output_dir(
            marker,
            dada2_id,
            taxonomy_id
        )
        / "taxonomy_assignments.tsv"
    )


def taxonomy_unfiltered_baseline_summary_path(
    marker,
    dada2_id,
    taxonomy_id
):
    return str(
        taxonomy_unfiltered_baseline_output_dir(
            marker,
            dada2_id,
            taxonomy_id
        )
        / "taxonomy_summary.tsv"
    )


# ============================================================
# UNFILTERED RETRIEVAL-DEPTH OUTPUT PATHS
#
# Standardized structure:
#
# results/taxonomy/{marker}/baseline/unfiltered/
#     {retrieval_id}/{taxonomy_id}/
# ============================================================

def taxonomy_unfiltered_retrieval_output_dir(
    marker,
    retrieval_id,
    taxonomy_id
):
    return (
        TAXONOMY_RESULTS_ROOT
        / "taxonomy"
        / marker
        / BASELINE_ID
        / "unfiltered"
        / retrieval_id
        / taxonomy_id
    )


def taxonomy_unfiltered_retrieval_assignments_path(
    marker,
    retrieval_id,
    taxonomy_id
):
    return str(
        taxonomy_unfiltered_retrieval_output_dir(
            marker,
            retrieval_id,
            taxonomy_id
        )
        / "taxonomy_assignments.tsv"
    )


def taxonomy_unfiltered_retrieval_summary_path(
    marker,
    retrieval_id,
    taxonomy_id
):
    return str(
        taxonomy_unfiltered_retrieval_output_dir(
            marker,
            retrieval_id,
            taxonomy_id
        )
        / "taxonomy_summary.tsv"
    )


# ============================================================
# FILTERED FACTORIAL INPUT PATHS
# ============================================================

def taxonomy_blast_input(wildcards):
    return str(
        TAXONOMY_RESULTS_ROOT
        / "blast"
        / wildcards.marker
        / wildcards.dada2_id
        / wildcards.filtering_id
        / "blast_results.tsv"
    )


def taxonomy_fasta_input(wildcards):
    return str(
        TAXONOMY_RESULTS_ROOT
        / "filtering"
        / wildcards.marker
        / wildcards.dada2_id
        / wildcards.filtering_id
        / "filtered"
        / "rep-seqs.fasta"
    )


# ============================================================
# UNFILTERED BASELINE INPUT PATHS
#
# One baseline BLAST result and representative-sequence
# FASTA for each DADA2 configuration.
# ============================================================

def taxonomy_unfiltered_baseline_blast_input(
    marker,
    dada2_id
):
    return str(
        TAXONOMY_RESULTS_ROOT
        / "blast"
        / marker
        / dada2_id
        / "unfiltered"
        / "blast_results.tsv"
    )


def taxonomy_unfiltered_baseline_fasta_input(
    marker,
    dada2_id
):
    return str(
        TAXONOMY_RESULTS_ROOT
        / "exports"
        / "dada2"
        / marker
        / dada2_id
        / "rep-seqs"
        / "dna-sequences.fasta"
    )


# ============================================================
# UNFILTERED RETRIEVAL-DEPTH INPUT PATHS
# ============================================================

def taxonomy_unfiltered_retrieval_blast_input(wildcards):
    return str(
        TAXONOMY_RESULTS_ROOT
        / "blast"
        / wildcards.marker
        / BASELINE_ID
        / "unfiltered"
        / wildcards.retrieval_id
        / "blast_results.tsv"
    )


def taxonomy_unfiltered_retrieval_fasta_input(wildcards):
    return taxonomy_unfiltered_baseline_fasta_input(
        wildcards.marker,
        BASELINE_ID
    )


# ============================================================
# TARGETS: FILTERED FACTORIAL TAXONOMY
# ============================================================

TAXONOMY_FILTERED_TARGETS = [
    taxonomy_assignments_path(
        marker,
        dada2_id,
        filtering_id,
        taxonomy_id
    )
    for marker in MARKERS
    for dada2_id, filtering_id, taxonomy_id
    in TAXONOMY_FILTER_RUNS
]

TAXONOMY_FILTERED_SUMMARY_TARGETS = [
    taxonomy_summary_path(
        marker,
        dada2_id,
        filtering_id,
        taxonomy_id
    )
    for marker in MARKERS
    for dada2_id, filtering_id, taxonomy_id
    in TAXONOMY_FILTER_RUNS
]


# ============================================================
# TARGETS: UNFILTERED BASELINE TAXONOMY
#
# One unfiltered taxonomy reference per:
#
#   marker × DADA2 configuration
#
# Uses baseline BLAST retrieval and baseline taxonomy
# thresholds.
# ============================================================

TAXONOMY_UNFILTERED_BASELINE_TARGETS = [
    taxonomy_unfiltered_baseline_assignments_path(
        marker,
        dada2_id,
        BASELINE_ID
    )
    for marker in MARKERS
    for dada2_id in DADA2_IDS
]

TAXONOMY_UNFILTERED_BASELINE_SUMMARY_TARGETS = [
    taxonomy_unfiltered_baseline_summary_path(
        marker,
        dada2_id,
        BASELINE_ID
    )
    for marker in MARKERS
    for dada2_id in DADA2_IDS
]


# ============================================================
# TARGETS: UNFILTERED RETRIEVAL-DEPTH TAXONOMY
# ============================================================

TAXONOMY_UNFILTERED_RETRIEVAL_TARGETS = [
    taxonomy_unfiltered_retrieval_assignments_path(
        marker,
        retrieval_id,
        taxonomy_id
    )
    for marker in MARKERS
    for retrieval_id in BLAST_RETRIEVAL_SENSITIVITY_IDS
    for taxonomy_id in TAXONOMY_IDS
]

TAXONOMY_UNFILTERED_RETRIEVAL_SUMMARY_TARGETS = [
    taxonomy_unfiltered_retrieval_summary_path(
        marker,
        retrieval_id,
        taxonomy_id
    )
    for marker in MARKERS
    for retrieval_id in BLAST_RETRIEVAL_SENSITIVITY_IDS
    for taxonomy_id in TAXONOMY_IDS
]


# ============================================================
# COMBINED TAXONOMY ARTIFACT TARGETS
# ============================================================

TAXONOMY_TARGETS = (
    TAXONOMY_FILTERED_TARGETS
    + TAXONOMY_UNFILTERED_BASELINE_TARGETS
    + TAXONOMY_UNFILTERED_RETRIEVAL_TARGETS
)

TAXONOMY_SUMMARY_TARGETS = (
    TAXONOMY_FILTERED_SUMMARY_TARGETS
    + TAXONOMY_UNFILTERED_BASELINE_SUMMARY_TARGETS
    + TAXONOMY_UNFILTERED_RETRIEVAL_SUMMARY_TARGETS
)


# ============================================================
# RULE: FILTERED FACTORIAL TAXONOMY ASSIGNMENT
# ============================================================

rule assign_taxonomy:
    input:
        blast=taxonomy_blast_input,
        fasta=taxonomy_fasta_input

    output:
        assignments=(
            str(TAXONOMY_RESULTS_ROOT)
            + "/taxonomy/{marker}/{dada2_id}/{filtering_id}/"
            + "{taxonomy_id}/taxonomy_assignments.tsv"
        ),
        hit_details=(
            str(TAXONOMY_RESULTS_ROOT)
            + "/taxonomy/{marker}/{dada2_id}/{filtering_id}/"
            + "{taxonomy_id}/taxonomy_hit_details.tsv"
        ),
        summary=(
            str(TAXONOMY_RESULTS_ROOT)
            + "/taxonomy/{marker}/{dada2_id}/{filtering_id}/"
            + "{taxonomy_id}/taxonomy_summary.tsv"
        ),
        rank_summary=(
            str(TAXONOMY_RESULTS_ROOT)
            + "/taxonomy/{marker}/{dada2_id}/{filtering_id}/"
            + "{taxonomy_id}/taxonomy_rank_summary.tsv"
        ),
        unassigned=(
            str(TAXONOMY_RESULTS_ROOT)
            + "/taxonomy/{marker}/{dada2_id}/{filtering_id}/"
            + "{taxonomy_id}/taxonomy_unassigned.tsv"
        )

    params:
        outdir=lambda wc: str(
            taxonomy_output_dir(
                wc.marker,
                wc.dada2_id,
                wc.filtering_id,
                wc.taxonomy_id
            )
        ),
        min_identity=lambda wc: (
            TAXONOMY_CONFIGS[
                wc.taxonomy_id
            ]["min_identity"]
        ),
        min_coverage=lambda wc: (
            TAXONOMY_CONFIGS[
                wc.taxonomy_id
            ]["min_query_coverage"]
        ),
        max_evalue=lambda wc: (
            TAXONOMY_CONFIGS[
                wc.taxonomy_id
            ]["max_evalue"]
        ),
        bitscore_tolerance=config.get(
            "taxonomy_bitscore_tolerance",
            0
        ),
        identity_tolerance=config.get(
            "taxonomy_identity_tolerance",
            0
        )

    threads: 1

    log:
        str(
            TAXONOMY_LOGS_ROOT
            / "taxonomy"
            / "{marker}"
            / "{dada2_id}"
            / "{filtering_id}"
            / "{taxonomy_id}.log"
        )

    message:
        (
            "Assigning filtered taxonomy: "
            "{wildcards.marker} / "
            "{wildcards.dada2_id} / "
            "{wildcards.filtering_id} / "
            "{wildcards.taxonomy_id}"
        )

    wildcard_constraints:
        marker="|".join(
            re.escape(x)
            for x in MARKERS
        ),
        dada2_id="|".join(
            re.escape(x)
            for x in DADA2_IDS
        ),
        filtering_id="|".join(
            re.escape(x)
            for x in FILTERING_IDS
        ),
        taxonomy_id="|".join(
            re.escape(x)
            for x in TAXONOMY_IDS
        )

    shell:
        r"""
        set -euo pipefail

        mkdir -p {params.outdir:q}
        mkdir -p "$(dirname {log:q})"

        if [[ ! -s {input.fasta:q} ]]; then
            echo "ERROR: Filtered representative-sequence FASTA is missing or empty."
            exit 1
        fi

        if [[ ! -f {input.blast:q} ]]; then
            echo "ERROR: BLAST results file is missing."
            exit 1
        fi

        python {TAXONOMY_SCRIPT:q} \
            --blast {input.blast:q} \
            --fasta {input.fasta:q} \
            --outdir {params.outdir:q} \
            --experiment-id {wildcards.taxonomy_id:q} \
            --marker {wildcards.marker:q} \
            --dada2-id {wildcards.dada2_id:q} \
            --min-identity {params.min_identity} \
            --min-coverage {params.min_coverage} \
            --max-evalue {params.max_evalue} \
            --bitscore-tolerance {params.bitscore_tolerance} \
            --identity-tolerance {params.identity_tolerance} \
            > {log:q} 2>&1
        """


# ============================================================
# RULE: UNFILTERED BASELINE TAXONOMY ASSIGNMENT
#
# Generates one unfiltered taxonomy reference per DADA2
# configuration.
#
# Uses:
#   - Corresponding DADA2 representative sequences
#   - Baseline BLAST retrieval
#   - Baseline taxonomy thresholds
#
# Output:
#   taxonomy/{marker}/{dada2_id}/unfiltered/baseline/
# ============================================================

rule assign_unfiltered_baseline_taxonomy:
    input:
        blast=lambda wc: taxonomy_unfiltered_baseline_blast_input(
            wc.marker,
            wc.dada2_id
        ),
        fasta=lambda wc: taxonomy_unfiltered_baseline_fasta_input(
            wc.marker,
            wc.dada2_id
        )

    output:
        assignments=(
            str(TAXONOMY_RESULTS_ROOT)
            + "/taxonomy/{marker}/{dada2_id}/"
            + "unfiltered/"
            + BASELINE_ID
            + "/taxonomy_assignments.tsv"
        ),
        hit_details=(
            str(TAXONOMY_RESULTS_ROOT)
            + "/taxonomy/{marker}/{dada2_id}/"
            + "unfiltered/"
            + BASELINE_ID
            + "/taxonomy_hit_details.tsv"
        ),
        summary=(
            str(TAXONOMY_RESULTS_ROOT)
            + "/taxonomy/{marker}/{dada2_id}/"
            + "unfiltered/"
            + BASELINE_ID
            + "/taxonomy_summary.tsv"
        ),
        rank_summary=(
            str(TAXONOMY_RESULTS_ROOT)
            + "/taxonomy/{marker}/{dada2_id}/"
            + "unfiltered/"
            + BASELINE_ID
            + "/taxonomy_rank_summary.tsv"
        ),
        unassigned=(
            str(TAXONOMY_RESULTS_ROOT)
            + "/taxonomy/{marker}/{dada2_id}/"
            + "unfiltered/"
            + BASELINE_ID
            + "/taxonomy_unassigned.tsv"
        )

    params:
        outdir=lambda wc: str(
            taxonomy_unfiltered_baseline_output_dir(
                wc.marker,
                wc.dada2_id,
                BASELINE_ID
            )
        ),
        min_identity=TAXONOMY_CONFIGS[
            BASELINE_ID
        ]["min_identity"],
        min_coverage=TAXONOMY_CONFIGS[
            BASELINE_ID
        ]["min_query_coverage"],
        max_evalue=TAXONOMY_CONFIGS[
            BASELINE_ID
        ]["max_evalue"],
        bitscore_tolerance=config.get(
            "taxonomy_bitscore_tolerance",
            0
        ),
        identity_tolerance=config.get(
            "taxonomy_identity_tolerance",
            0
        )

    threads: 1

    log:
        str(
            TAXONOMY_LOGS_ROOT
            / "taxonomy"
            / "{marker}"
            / "{dada2_id}"
            / "unfiltered"
            / f"{BASELINE_ID}.log"
        )

    message:
        (
            "Assigning unfiltered baseline taxonomy: "
            "{wildcards.marker} / "
            "{wildcards.dada2_id} / "
            + BASELINE_ID
        )

    wildcard_constraints:
        marker="|".join(
            re.escape(x)
            for x in MARKERS
        ),
        dada2_id="|".join(
            re.escape(x)
            for x in DADA2_IDS
        )

    shell:
        r"""
        set -euo pipefail

        mkdir -p {params.outdir:q}
        mkdir -p "$(dirname {log:q})"

        if [[ ! -s {input.fasta:q} ]]; then
            echo "ERROR: Unfiltered representative-sequence FASTA is missing or empty."
            exit 1
        fi

        if [[ ! -f {input.blast:q} ]]; then
            echo "ERROR: Unfiltered baseline BLAST results file is missing."
            exit 1
        fi

        python {TAXONOMY_SCRIPT:q} \
            --blast {input.blast:q} \
            --fasta {input.fasta:q} \
            --outdir {params.outdir:q} \
            --experiment-id {BASELINE_ID:q} \
            --marker {wildcards.marker:q} \
            --dada2-id {wildcards.dada2_id:q} \
            --min-identity {params.min_identity} \
            --min-coverage {params.min_coverage} \
            --max-evalue {params.max_evalue} \
            --bitscore-tolerance {params.bitscore_tolerance} \
            --identity-tolerance {params.identity_tolerance} \
            > {log:q} 2>&1
        """


# ============================================================
# RULE: UNFILTERED RETRIEVAL-DEPTH TAXONOMY ASSIGNMENT
#
# Uses the same baseline DADA2 representative sequences and
# crosses retrieval depth with every taxonomy configuration.
#
# Output:
#   taxonomy/{marker}/baseline/unfiltered/
#       {retrieval_id}/{taxonomy_id}/
# ============================================================

rule assign_unfiltered_retrieval_taxonomy:
    input:
        blast=taxonomy_unfiltered_retrieval_blast_input,
        fasta=taxonomy_unfiltered_retrieval_fasta_input

    output:
        assignments=(
            str(TAXONOMY_RESULTS_ROOT)
            + "/taxonomy/{marker}/"
            + BASELINE_ID
            + "/unfiltered/{retrieval_id}/{taxonomy_id}/"
            + "taxonomy_assignments.tsv"
        ),
        hit_details=(
            str(TAXONOMY_RESULTS_ROOT)
            + "/taxonomy/{marker}/"
            + BASELINE_ID
            + "/unfiltered/{retrieval_id}/{taxonomy_id}/"
            + "taxonomy_hit_details.tsv"
        ),
        summary=(
            str(TAXONOMY_RESULTS_ROOT)
            + "/taxonomy/{marker}/"
            + BASELINE_ID
            + "/unfiltered/{retrieval_id}/{taxonomy_id}/"
            + "taxonomy_summary.tsv"
        ),
        rank_summary=(
            str(TAXONOMY_RESULTS_ROOT)
            + "/taxonomy/{marker}/"
            + BASELINE_ID
            + "/unfiltered/{retrieval_id}/{taxonomy_id}/"
            + "taxonomy_rank_summary.tsv"
        ),
        unassigned=(
            str(TAXONOMY_RESULTS_ROOT)
            + "/taxonomy/{marker}/"
            + BASELINE_ID
            + "/unfiltered/{retrieval_id}/{taxonomy_id}/"
            + "taxonomy_unassigned.tsv"
        )

    params:
        outdir=lambda wc: str(
            taxonomy_unfiltered_retrieval_output_dir(
                wc.marker,
                wc.retrieval_id,
                wc.taxonomy_id
            )
        ),
        min_identity=lambda wc: (
            TAXONOMY_CONFIGS[
                wc.taxonomy_id
            ]["min_identity"]
        ),
        min_coverage=lambda wc: (
            TAXONOMY_CONFIGS[
                wc.taxonomy_id
            ]["min_query_coverage"]
        ),
        max_evalue=lambda wc: (
            TAXONOMY_CONFIGS[
                wc.taxonomy_id
            ]["max_evalue"]
        ),
        max_target_seqs=lambda wc: (
            BLAST_RETRIEVAL_CONFIGS[
                wc.retrieval_id
            ]["max_target_seqs"]
        ),
        bitscore_tolerance=config.get(
            "taxonomy_bitscore_tolerance",
            0
        ),
        identity_tolerance=config.get(
            "taxonomy_identity_tolerance",
            0
        )

    threads: 1

    log:
        str(
            TAXONOMY_LOGS_ROOT
            / "taxonomy"
            / "{marker}"
            / BASELINE_ID
            / "unfiltered"
            / "{retrieval_id}"
            / "{taxonomy_id}"
            / "assign_taxonomy.log"
        )

    message:
        (
            "Assigning unfiltered retrieval-depth taxonomy: "
            "{wildcards.marker} / "
            "{wildcards.retrieval_id} / "
            "{wildcards.taxonomy_id}"
        )

    wildcard_constraints:
        marker="|".join(
            re.escape(x)
            for x in MARKERS
        ),
        retrieval_id="|".join(
            re.escape(x)
            for x in BLAST_RETRIEVAL_SENSITIVITY_IDS
        ),
        taxonomy_id="|".join(
            re.escape(x)
            for x in TAXONOMY_IDS
        )

    shell:
        r"""
        set -euo pipefail

        mkdir -p {params.outdir:q}
        mkdir -p "$(dirname {log:q})"

        if [[ ! -s {input.fasta:q} ]]; then
            echo "ERROR: Unfiltered baseline representative-sequence FASTA is missing or empty."
            exit 1
        fi

        if [[ ! -f {input.blast:q} ]]; then
            echo "ERROR: Unfiltered retrieval-depth BLAST results file is missing."
            exit 1
        fi

        python {TAXONOMY_SCRIPT:q} \
            --blast {input.blast:q} \
            --fasta {input.fasta:q} \
            --outdir {params.outdir:q} \
            --experiment-id {wildcards.taxonomy_id:q} \
            --marker {wildcards.marker:q} \
            --dada2-id {BASELINE_ID:q} \
            --min-identity {params.min_identity} \
            --min-coverage {params.min_coverage} \
            --max-evalue {params.max_evalue} \
            --retrieval-id {wildcards.retrieval_id:q} \
            --max-target-seqs {params.max_target_seqs} \
            --bitscore-tolerance {params.bitscore_tolerance} \
            --identity-tolerance {params.identity_tolerance} \
            > {log:q} 2>&1
        """


# ============================================================
# REPORT ARTIFACT DESIGN
# ============================================================

TAXONOMY_FILTERED_ASSIGNMENT_COUNT = (
    len(MARKERS)
    * len(TAXONOMY_FILTER_RUNS)
)

TAXONOMY_UNFILTERED_BASELINE_COUNT = (
    len(MARKERS)
    * len(DADA2_IDS)
)

TAXONOMY_UNFILTERED_RETRIEVAL_COUNT = (
    len(MARKERS)
    * len(BLAST_RETRIEVAL_SENSITIVITY_IDS)
    * len(TAXONOMY_IDS)
)

TAXONOMY_TOTAL_ASSIGNMENT_COUNT = (
    TAXONOMY_FILTERED_ASSIGNMENT_COUNT
    + TAXONOMY_UNFILTERED_BASELINE_COUNT
    + TAXONOMY_UNFILTERED_RETRIEVAL_COUNT
)


print("Taxonomy artifact generation")
print("----------------------------------------")
print("Markers:", len(MARKERS))
print("DADA2 configurations:", len(DADA2_IDS))
print("Filtering experiments:", len(FILTERING_IDS))
print("Taxonomy configurations:", len(TAXONOMY_IDS))
print(
    "BLAST retrieval sensitivity experiments:",
    len(BLAST_RETRIEVAL_SENSITIVITY_IDS)
)
print(
    "Filtered factorial assignments:",
    TAXONOMY_FILTERED_ASSIGNMENT_COUNT
)
print(
    "Unfiltered baseline assignments:",
    TAXONOMY_UNFILTERED_BASELINE_COUNT
)
print(
    "Unfiltered retrieval-depth × taxonomy assignments:",
    TAXONOMY_UNFILTERED_RETRIEVAL_COUNT
)
print(
    "Total taxonomy assignments:",
    TAXONOMY_TOTAL_ASSIGNMENT_COUNT
)
print(
    "Baseline taxonomy parameters:",
    TAXONOMY_CONFIGS[BASELINE_ID]
)