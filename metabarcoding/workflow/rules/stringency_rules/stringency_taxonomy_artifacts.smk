
# ============================================================
# STRINGENCY TAXONOMY ARTIFACT GENERATION
#
# Generates taxonomic assignment artifacts for each complete
# stringency profile.
#
# Each profile supplies its own:
#   - DADA2 representative sequences
#   - ASV filtering thresholds
#   - taxonomy thresholds
#
# Two branches are generated:
#
# 1. FILTERED STRINGENCY TAXONOMY
#
#   marker × stringency profile
#
#   Uses the profile's filtered representative sequences and
#   corresponding filtered BLAST results.
#
# 2. UNFILTERED STRINGENCY TAXONOMY
#
#   marker × stringency profile
#
#   Uses the same profile's unfiltered DADA2 representative
#   sequences and corresponding unfiltered BLAST results.
#
# Both branches use the taxonomy thresholds belonging to
# that same stringency profile.
#
# This module generates analytical artifacts only.
# Evaluation and comparison are handled by separate modules.
#
# OUTPUT STRUCTURE:
#
# Filtered:
#   results/stringency/taxonomy/{marker}/{profile_id}/filtered/
#
# Unfiltered:
#   results/stringency/taxonomy/{marker}/{profile_id}/unfiltered/
#
# SCRIPT:
#   workflow/scripts/shared/apply_taxonomy_filters.py
# ============================================================

import re
from pathlib import Path


# ============================================================
# PATHS AND SCRIPT
# ============================================================

STRINGENCY_TAXONOMY_RESULTS_ROOT = Path(
    STRINGENCY_RESULTS_ROOT
)

STRINGENCY_TAXONOMY_LOGS_ROOT = (
    Path(LOGS_ROOT) / "taxonomy"
)

STRINGENCY_TAXONOMY_SCRIPT = (
    Path(SHARED_SCRIPTS_DIR)
    / "apply_taxonomy_filters.py"
)


# ============================================================
# VALIDATE STRINGENCY REGISTRY DEFINITIONS
# ============================================================

required_registry_names = [
    "STRINGENCY_DADA2_IDS",
    "STRINGENCY_FILTERING_IDS",
    "STRINGENCY_TAXONOMY_IDS",
    "STRINGENCY_TAXONOMY_CONFIGS",
    "STRINGENCY_RUNS",
    "MARKERS",
]

missing_registry_names = [
    name
    for name in required_registry_names
    if name not in globals()
]

if missing_registry_names:
    raise ValueError(
        "Missing required stringency taxonomy registry definitions: "
        + ", ".join(missing_registry_names)
    )


if not STRINGENCY_DADA2_IDS:
    raise ValueError(
        "No stringency DADA2 profiles are registered."
    )

if not STRINGENCY_FILTERING_IDS:
    raise ValueError(
        "No stringency filtering profiles are registered."
    )

if not STRINGENCY_TAXONOMY_IDS:
    raise ValueError(
        "No stringency taxonomy profiles are registered."
    )

if not MARKERS:
    raise ValueError(
        "No markers are configured."
    )


# ============================================================
# VALIDATE PROFILE IDENTIFIERS ACROSS STAGES
# ============================================================

# A complete stringency profile must use the same ID at
# every analytical stage.

STRINGENCY_PROFILE_ID_SETS = {
    "DADA2": set(STRINGENCY_DADA2_IDS),
    "filtering": set(STRINGENCY_FILTERING_IDS),
    "taxonomy": set(STRINGENCY_TAXONOMY_IDS),
}

STRINGENCY_EXPECTED_PROFILE_IDS = set(
    STRINGENCY_DADA2_IDS
)

for stage, profile_ids in STRINGENCY_PROFILE_ID_SETS.items():

    if profile_ids != STRINGENCY_EXPECTED_PROFILE_IDS:
        raise ValueError(
            "Stringency profile IDs must match across DADA2, "
            "filtering, and taxonomy. "
            f"Mismatch at {stage}. "
            f"Expected: {sorted(STRINGENCY_EXPECTED_PROFILE_IDS)}; "
            f"found: {sorted(profile_ids)}"
        )


# ============================================================
# VALIDATE TAXONOMY CONFIGURATIONS
# ============================================================

STRINGENCY_TAXONOMY_REQUIRED_PARAMETERS = {
    "min_identity",
    "min_query_coverage",
    "max_evalue",
}


if (
    set(STRINGENCY_TAXONOMY_IDS)
    != set(STRINGENCY_TAXONOMY_CONFIGS)
):
    raise ValueError(
        "STRINGENCY_TAXONOMY_IDS and "
        "STRINGENCY_TAXONOMY_CONFIGS contain different profile IDs. "
        f"IDs without configurations: "
        f"{sorted(set(STRINGENCY_TAXONOMY_IDS) - set(STRINGENCY_TAXONOMY_CONFIGS))}; "
        f"configurations without IDs: "
        f"{sorted(set(STRINGENCY_TAXONOMY_CONFIGS) - set(STRINGENCY_TAXONOMY_IDS))}"
    )


for profile_id in STRINGENCY_TAXONOMY_IDS:

    parameters = STRINGENCY_TAXONOMY_CONFIGS[profile_id]

    if not isinstance(parameters, dict):
        raise ValueError(
            f"{profile_id}: taxonomy configuration must be a mapping."
        )

    missing_parameters = (
        STRINGENCY_TAXONOMY_REQUIRED_PARAMETERS
        - set(parameters)
    )

    if missing_parameters:
        raise ValueError(
            f"{profile_id}: missing taxonomy parameters: "
            f"{sorted(missing_parameters)}"
        )

    for parameter in STRINGENCY_TAXONOMY_REQUIRED_PARAMETERS:

        value = parameters[parameter]

        if isinstance(value, bool):
            raise ValueError(
                f"{profile_id}: {parameter} cannot be a boolean."
            )

        try:
            numeric_value = float(value)
        except (TypeError, ValueError):
            raise ValueError(
                f"{profile_id}: {parameter} must be numeric."
            )

        if parameter == "max_evalue":

            if numeric_value <= 0:
                raise ValueError(
                    f"{profile_id}: max_evalue must be greater than zero."
                )

        elif numeric_value < 0:

            raise ValueError(
                f"{profile_id}: {parameter} must be non-negative."
            )

        if parameter in {
            "min_identity",
            "min_query_coverage",
        } and numeric_value > 100:

            raise ValueError(
                f"{profile_id}: {parameter} must be between 0 and 100."
            )


# ============================================================
# VALIDATE TAXONOMY TOLERANCES
# ============================================================

STRINGENCY_TAXONOMY_BITSCORE_TOLERANCE = config.get(
    "taxonomy_bitscore_tolerance",
    0
)

STRINGENCY_TAXONOMY_IDENTITY_TOLERANCE = config.get(
    "taxonomy_identity_tolerance",
    0
)


for parameter_name, value in {
    "taxonomy_bitscore_tolerance":
        STRINGENCY_TAXONOMY_BITSCORE_TOLERANCE,
    "taxonomy_identity_tolerance":
        STRINGENCY_TAXONOMY_IDENTITY_TOLERANCE,
}.items():

    if isinstance(value, bool):
        raise ValueError(
            f"{parameter_name} must be numeric."
        )

    try:
        numeric_value = float(value)
    except (TypeError, ValueError):
        raise ValueError(
            f"{parameter_name} must be numeric."
        )

    if numeric_value < 0:
        raise ValueError(
            f"{parameter_name} must be non-negative."
        )


# ============================================================
# VALIDATE STRINGENCY TAXONOMY RUNS
# ============================================================

# STRINGENCY_RUNS is supplied by stringency_workflow.smk:
#
#   {
#       "marker": marker,
#       "profile_id": profile_id,
#   }
#
# Each run generates both filtered and unfiltered taxonomy
# artifacts using the same profile-specific taxonomy settings.

STRINGENCY_TAXONOMY_VALID_RUNS = set()

for run in STRINGENCY_RUNS:

    if not isinstance(run, dict):
        raise ValueError(
            f"Invalid stringency taxonomy run record: {run}"
        )

    required_fields = {
        "marker",
        "profile_id",
    }

    missing_fields = required_fields - set(run)

    if missing_fields:
        raise ValueError(
            "Stringency taxonomy run is missing required fields: "
            f"{sorted(missing_fields)}"
        )

    marker = run["marker"]
    profile_id = run["profile_id"]

    if marker not in MARKERS:
        raise ValueError(
            f"Unknown marker in stringency taxonomy run: {marker}"
        )

    if profile_id not in STRINGENCY_TAXONOMY_IDS:
        raise ValueError(
            f"Unknown stringency taxonomy profile: {profile_id}"
        )

    combination = (
        marker,
        profile_id,
    )

    if combination in STRINGENCY_TAXONOMY_VALID_RUNS:
        raise ValueError(
            "Duplicate stringency taxonomy run detected: "
            f"{combination}"
        )

    STRINGENCY_TAXONOMY_VALID_RUNS.add(combination)


EXPECTED_STRINGENCY_TAXONOMY_RUNS = (
    len(MARKERS)
    * len(STRINGENCY_TAXONOMY_IDS)
)

if (
    len(STRINGENCY_TAXONOMY_VALID_RUNS)
    != EXPECTED_STRINGENCY_TAXONOMY_RUNS
):
    raise ValueError(
        "Incomplete marker × stringency profile taxonomy design. "
        f"Expected {EXPECTED_STRINGENCY_TAXONOMY_RUNS} runs; "
        f"found {len(STRINGENCY_TAXONOMY_VALID_RUNS)}."
    )


for marker in MARKERS:
    for profile_id in STRINGENCY_TAXONOMY_IDS:

        combination = (
            marker,
            profile_id,
        )

        if combination not in STRINGENCY_TAXONOMY_VALID_RUNS:
            raise ValueError(
                "Missing stringency taxonomy run: "
                f"{marker} / {profile_id}"
            )


# ============================================================
# OUTPUT PATH HELPERS
# ============================================================

def stringency_taxonomy_output_dir(
    marker,
    profile_id,
    branch,
):
    return (
        STRINGENCY_TAXONOMY_RESULTS_ROOT
        / "taxonomy"
        / marker
        / profile_id
        / branch
    )


def stringency_taxonomy_assignments_path(
    marker,
    profile_id,
    branch,
):
    return str(
        stringency_taxonomy_output_dir(
            marker,
            profile_id,
            branch,
        )
        / "taxonomy_assignments.tsv"
    )


def stringency_taxonomy_hit_details_path(
    marker,
    profile_id,
    branch,
):
    return str(
        stringency_taxonomy_output_dir(
            marker,
            profile_id,
            branch,
        )
        / "taxonomy_hit_details.tsv"
    )


def stringency_taxonomy_summary_path(
    marker,
    profile_id,
    branch,
):
    return str(
        stringency_taxonomy_output_dir(
            marker,
            profile_id,
            branch,
        )
        / "taxonomy_summary.tsv"
    )


def stringency_taxonomy_rank_summary_path(
    marker,
    profile_id,
    branch,
):
    return str(
        stringency_taxonomy_output_dir(
            marker,
            profile_id,
            branch,
        )
        / "taxonomy_rank_summary.tsv"
    )


def stringency_taxonomy_unassigned_path(
    marker,
    profile_id,
    branch,
):
    return str(
        stringency_taxonomy_output_dir(
            marker,
            profile_id,
            branch,
        )
        / "taxonomy_unassigned.tsv"
    )


# ============================================================
# INPUT PATH HELPERS
# ============================================================

def validate_stringency_taxonomy_wildcards(wildcards):

    combination = (
        wildcards.marker,
        wildcards.profile_id,
    )

    if combination not in STRINGENCY_TAXONOMY_VALID_RUNS:
        raise ValueError(
            "Invalid marker/stringency taxonomy combination: "
            f"{combination}"
        )

    if wildcards.branch not in STRINGENCY_TAXONOMY_BRANCHES:
        raise ValueError(
            f"Unknown stringency taxonomy branch: {wildcards.branch}"
        )


def stringency_taxonomy_blast_input(wildcards):

    validate_stringency_taxonomy_wildcards(wildcards)

    return str(
        STRINGENCY_TAXONOMY_RESULTS_ROOT
        / "blast"
        / wildcards.marker
        / wildcards.profile_id
        / wildcards.branch
        / "blast_results.tsv"
    )


def stringency_taxonomy_fasta_input(wildcards):

    validate_stringency_taxonomy_wildcards(wildcards)

    if wildcards.branch == "filtered":

        return str(
            STRINGENCY_TAXONOMY_RESULTS_ROOT
            / "filtering"
            / wildcards.marker
            / wildcards.profile_id
            / "filtered"
            / "rep-seqs.fasta"
        )

    if wildcards.branch == "unfiltered":

        return str(
            STRINGENCY_TAXONOMY_RESULTS_ROOT
            / "exports"
            / "dada2"
            / wildcards.marker
            / wildcards.profile_id
            / "rep-seqs"
            / "dna-sequences.fasta"
        )

    raise ValueError(
        f"Unknown stringency taxonomy branch: {wildcards.branch}"
    )


# ============================================================
# TAXONOMY BRANCHES AND TARGETS
# ============================================================

STRINGENCY_TAXONOMY_BRANCHES = [
    "filtered",
    "unfiltered",
]


STRINGENCY_TAXONOMY_ASSIGNMENT_TARGETS = [
    stringency_taxonomy_assignments_path(
        marker,
        profile_id,
        branch,
    )
    for marker, profile_id in sorted(
        STRINGENCY_TAXONOMY_VALID_RUNS
    )
    for branch in STRINGENCY_TAXONOMY_BRANCHES
]


STRINGENCY_TAXONOMY_SUMMARY_TARGETS = [
    stringency_taxonomy_summary_path(
        marker,
        profile_id,
        branch,
    )
    for marker, profile_id in sorted(
        STRINGENCY_TAXONOMY_VALID_RUNS
    )
    for branch in STRINGENCY_TAXONOMY_BRANCHES
]


STRINGENCY_TAXONOMY_RANK_SUMMARY_TARGETS = [
    stringency_taxonomy_rank_summary_path(
        marker,
        profile_id,
        branch,
    )
    for marker, profile_id in sorted(
        STRINGENCY_TAXONOMY_VALID_RUNS
    )
    for branch in STRINGENCY_TAXONOMY_BRANCHES
]


STRINGENCY_TAXONOMY_TARGETS = [
    *STRINGENCY_TAXONOMY_ASSIGNMENT_TARGETS,
    *STRINGENCY_TAXONOMY_SUMMARY_TARGETS,
    *STRINGENCY_TAXONOMY_RANK_SUMMARY_TARGETS,
]


# ============================================================
# RULE: STRINGENCY TAXONOMY ASSIGNMENT
#
# One rule handles both branches:
#
#   filtered
#   unfiltered
#
# The branch wildcard determines which matching BLAST results
# and representative-sequence FASTA are supplied.
#
# Both branches use the taxonomy thresholds associated with
# the same stringency profile.
# ============================================================

rule assign_stringency_taxonomy:
    input:
        blast=stringency_taxonomy_blast_input,
        fasta=stringency_taxonomy_fasta_input,
        script=str(STRINGENCY_TAXONOMY_SCRIPT)

    output:
        assignments=(
            str(STRINGENCY_TAXONOMY_RESULTS_ROOT)
            + "/taxonomy/{marker}/{profile_id}/{branch}/"
            + "taxonomy_assignments.tsv"
        ),

        hit_details=(
            str(STRINGENCY_TAXONOMY_RESULTS_ROOT)
            + "/taxonomy/{marker}/{profile_id}/{branch}/"
            + "taxonomy_hit_details.tsv"
        ),

        summary=(
            str(STRINGENCY_TAXONOMY_RESULTS_ROOT)
            + "/taxonomy/{marker}/{profile_id}/{branch}/"
            + "taxonomy_summary.tsv"
        ),

        rank_summary=(
            str(STRINGENCY_TAXONOMY_RESULTS_ROOT)
            + "/taxonomy/{marker}/{profile_id}/{branch}/"
            + "taxonomy_rank_summary.tsv"
        ),

        unassigned=(
            str(STRINGENCY_TAXONOMY_RESULTS_ROOT)
            + "/taxonomy/{marker}/{profile_id}/{branch}/"
            + "taxonomy_unassigned.tsv"
        )

    params:
        outdir=lambda wc: str(
            stringency_taxonomy_output_dir(
                wc.marker,
                wc.profile_id,
                wc.branch,
            )
        ),

        min_identity=lambda wc: (
            STRINGENCY_TAXONOMY_CONFIGS[
                wc.profile_id
            ]["min_identity"]
        ),

        min_coverage=lambda wc: (
            STRINGENCY_TAXONOMY_CONFIGS[
                wc.profile_id
            ]["min_query_coverage"]
        ),

        max_evalue=lambda wc: (
            STRINGENCY_TAXONOMY_CONFIGS[
                wc.profile_id
            ]["max_evalue"]
        ),

        bitscore_tolerance=(
            STRINGENCY_TAXONOMY_BITSCORE_TOLERANCE
        ),

        identity_tolerance=(
            STRINGENCY_TAXONOMY_IDENTITY_TOLERANCE
        )

    threads: 1

    log:
        str(
            STRINGENCY_TAXONOMY_LOGS_ROOT
            / "{marker}"
            / "{profile_id}"
            / "{branch}.log"
        )

    message:
        (
            "Assigning {wildcards.branch} stringency taxonomy: "
            "{wildcards.marker} / {wildcards.profile_id}"
        )

    wildcard_constraints:
        marker="|".join(
            re.escape(x)
            for x in MARKERS
        ),

        profile_id="|".join(
            re.escape(x)
            for x in STRINGENCY_TAXONOMY_IDS
        ),

        branch="filtered|unfiltered"

    shell:
        r"""
        set -euo pipefail

        mkdir -p {params.outdir:q}

        # ----------------------------------------------------
        # VALIDATE INPUTS
        # ----------------------------------------------------

        if [[ ! -s {input.fasta:q} ]]; then
            echo "ERROR: Representative-sequence FASTA is missing or empty."
            exit 1
        fi

        if [[ ! -f {input.blast:q} ]]; then
            echo "ERROR: BLAST results file is missing."
            exit 1
        fi

        query_count=$(grep -c '^>' {input.fasta:q} || true)

        if [[ "$query_count" -eq 0 ]]; then
            echo "ERROR: No FASTA sequences found in input."
            exit 1
        fi

        # ----------------------------------------------------
        # RECORD RUN CONFIGURATION
        # ----------------------------------------------------

        echo "Branch: {wildcards.branch}" > {log:q}
        echo "Marker: {wildcards.marker}" >> {log:q}
        echo "Stringency profile: {wildcards.profile_id}" >> {log:q}
        echo "Query sequences: $query_count" >> {log:q}
        echo "BLAST results: {input.blast:q}" >> {log:q}
        echo "Representative sequences: {input.fasta:q}" >> {log:q}
        echo "Minimum identity: {params.min_identity}" >> {log:q}
        echo "Minimum query coverage: {params.min_coverage}" >> {log:q}
        echo "Maximum E-value: {params.max_evalue}" >> {log:q}
        echo "Bitscore tolerance: {params.bitscore_tolerance}" >> {log:q}
        echo "Identity tolerance: {params.identity_tolerance}" >> {log:q}

        # ----------------------------------------------------
        # TAXONOMY ASSIGNMENT AND FILTERING
        # ----------------------------------------------------

        python {input.script:q} \
            --blast {input.blast:q} \
            --fasta {input.fasta:q} \
            --outdir {params.outdir:q} \
            --experiment-id {wildcards.profile_id:q} \
            --marker {wildcards.marker:q} \
            --dada2-id {wildcards.profile_id:q} \
            --min-identity {params.min_identity} \
            --min-coverage {params.min_coverage} \
            --max-evalue {params.max_evalue} \
            --bitscore-tolerance {params.bitscore_tolerance} \
            --identity-tolerance {params.identity_tolerance} \
            >> {log:q} 2>&1

        echo "Stringency taxonomy assignment completed." >> {log:q}
        echo "Output directory: {params.outdir:q}" >> {log:q}
        """


# ============================================================
# REPORT STRINGENCY TAXONOMY DESIGN
# ============================================================

STRINGENCY_TAXONOMY_RUNS_PER_BRANCH = (
    len(MARKERS)
    * len(STRINGENCY_TAXONOMY_IDS)
)

STRINGENCY_TAXONOMY_TOTAL_RUNS = (
    STRINGENCY_TAXONOMY_RUNS_PER_BRANCH
    * len(STRINGENCY_TAXONOMY_BRANCHES)
)


print("Stringency taxonomy artifact generation")
print("----------------------------------------")
print("Markers:", len(MARKERS))
print(
    "Stringency profiles:",
    len(STRINGENCY_TAXONOMY_IDS)
)
print(
    "Taxonomy branches:",
    STRINGENCY_TAXONOMY_BRANCHES
)
print(
    "Runs per branch:",
    STRINGENCY_TAXONOMY_RUNS_PER_BRANCH
)
print(
    "Total taxonomy assignment runs:",
    STRINGENCY_TAXONOMY_TOTAL_RUNS
)
print(
    "Taxonomy configurations:",
    STRINGENCY_TAXONOMY_CONFIGS
)
