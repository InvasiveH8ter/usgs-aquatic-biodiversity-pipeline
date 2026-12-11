
# ============================================================
# STRINGENCY EVALUATION RULES
# ============================================================
#
# Purpose:
#   Evaluate the three complete stringency profiles:
#       permissive
#       medium
#       strict
#
# Evaluation modules:
#   1. DADA2 denoising
#   2. ASV filtering
#   3. Taxonomic assignment
#
# Each evaluation runs once per marker and compares all
# stringency profiles together.
#
# IMPORTANT:
#   These rules and outputs are independent of the OFAT
#   evaluation workflow.
#
# Expected scripts:
#   workflow/scripts/stringency/evaluate_stringency_dada2.py
#   workflow/scripts/stringency/evaluate_stringency_filtering.py
#   workflow/scripts/stringency/evaluate_stringency_taxonomy.py
#
# OUTPUT STRUCTURE:
#
#   results/stringency/evaluation/
#       dada2/{marker}/
#       filtering/{marker}/
#       taxonomy/{marker}/
#
# Logs:
#   logs/stringency/evaluation/
#
# ============================================================

from pathlib import Path


# ============================================================
# VALIDATION
# ============================================================

required_registry_names = [
    "STRINGENCY_DADA2_IDS",
    "STRINGENCY_FILTERING_IDS",
    "STRINGENCY_TAXONOMY_IDS",
    "EXPERIMENTS_FILE",
    "MARKERS",
]

required_path_names = [
    "STRINGENCY_RESULTS_ROOT",
    "LOGS_ROOT",
    "STRINGENCY_SCRIPTS_DIR",
    "CONFIG_FILE",
    "RESULTS_ROOT",
]

missing_names = [
    name
    for name in (
        required_registry_names
        + required_path_names
    )
    if name not in globals()
]

if missing_names:
    raise ValueError(
        "Missing required stringency evaluation definitions: "
        + ", ".join(missing_names)
    )


if not STRINGENCY_DADA2_IDS:
    raise ValueError(
        "No stringency DADA2 profiles are configured."
    )

if not STRINGENCY_FILTERING_IDS:
    raise ValueError(
        "No stringency filtering profiles are configured."
    )

if not STRINGENCY_TAXONOMY_IDS:
    raise ValueError(
        "No stringency taxonomy profiles are configured."
    )

if not MARKERS:
    raise ValueError(
        "No markers are configured."
    )


if not (
    set(STRINGENCY_DADA2_IDS)
    == set(STRINGENCY_FILTERING_IDS)
    == set(STRINGENCY_TAXONOMY_IDS)
):
    raise ValueError(
        "Stringency DADA2, filtering, and taxonomy profile IDs "
        "must match exactly."
    )


if len(STRINGENCY_DADA2_IDS) != len(set(STRINGENCY_DADA2_IDS)):
    raise ValueError(
        "Duplicate stringency DADA2 profile IDs detected."
    )

if len(STRINGENCY_FILTERING_IDS) != len(set(STRINGENCY_FILTERING_IDS)):
    raise ValueError(
        "Duplicate stringency filtering profile IDs detected."
    )

if len(STRINGENCY_TAXONOMY_IDS) != len(set(STRINGENCY_TAXONOMY_IDS)):
    raise ValueError(
        "Duplicate stringency taxonomy profile IDs detected."
    )


# ============================================================
# PATHS
# ============================================================

STRINGENCY_EVALUATION_RESULTS_ROOT = (
    Path(STRINGENCY_RESULTS_ROOT)
    / "evaluation"
)

STRINGENCY_EVALUATION_LOG_ROOT = (
    Path(LOGS_ROOT)
    / "evaluation"
)

STRINGENCY_EVALUATION_SCRIPT_DIR = (
    Path(STRINGENCY_SCRIPTS_DIR)
)

STRINGENCY_EVALUATION_CONFIG_FILE = (
    Path(CONFIG_FILE)
)

STRINGENCY_EVALUATION_EXPERIMENTS_FILE = (
    Path(EXPERIMENTS_FILE)
)


# Evaluation scripts.
STRINGENCY_DADA2_EVALUATION_SCRIPT = (
    STRINGENCY_EVALUATION_SCRIPT_DIR
    / "evaluate_stringency_dada2.py"
)

STRINGENCY_FILTERING_EVALUATION_SCRIPT = (
    STRINGENCY_EVALUATION_SCRIPT_DIR
    / "evaluate_stringency_filtering.py"
)

STRINGENCY_TAXONOMY_EVALUATION_SCRIPT = (
    STRINGENCY_EVALUATION_SCRIPT_DIR
    / "evaluate_stringency_taxonomy.py"
)


# ============================================================
# DADA2 EVALUATION TARGETS
# ============================================================
#
# One evaluation per marker.
#
# Each evaluation compares all configured stringency profiles.
#
# Inputs:
#   - Exported feature tables
#   - Exported representative sequences
#   - Exported denoising statistics
#   - Configuration and experiment registry
#
# Output:
#   results/stringency/evaluation/dada2/{marker}/
#
# ============================================================

STRINGENCY_DADA2_EVALUATION_TARGETS = expand(
    str(
        STRINGENCY_EVALUATION_RESULTS_ROOT
        / "dada2"
        / "{marker}"
    ),
    marker=MARKERS,
)


rule evaluate_stringency_dada2:
    input:
        feature_tables=expand(
            str(
                STRINGENCY_RESULTS_ROOT
                / "exports"
                / "dada2"
                / "{marker}"
                / "{profile_id}"
                / "feature-table"
                / "feature-table.tsv"
            ),
            marker="{marker}",
            profile_id=STRINGENCY_DADA2_IDS,
        ),

        rep_seqs=expand(
            str(
                STRINGENCY_RESULTS_ROOT
                / "exports"
                / "dada2"
                / "{marker}"
                / "{profile_id}"
                / "rep-seqs"
                / "dna-sequences.fasta"
            ),
            marker="{marker}",
            profile_id=STRINGENCY_DADA2_IDS,
        ),

        denoising_stats=expand(
            str(
                STRINGENCY_RESULTS_ROOT
                / "exports"
                / "dada2"
                / "{marker}"
                / "{profile_id}"
                / "denoising-stats.tsv"
            ),
            marker="{marker}",
            profile_id=STRINGENCY_DADA2_IDS,
        ),

        config_file=str(
            STRINGENCY_EVALUATION_CONFIG_FILE
        ),

        experiments_file=str(
            STRINGENCY_EVALUATION_EXPERIMENTS_FILE
        ),

        script=str(
            STRINGENCY_DADA2_EVALUATION_SCRIPT
        ),

    output:
        evaluation_dir=directory(
            str(
                STRINGENCY_EVALUATION_RESULTS_ROOT
                / "dada2"
                / "{marker}"
            )
        ),

    params:
        results_root=str(
            RESULTS_ROOT
        ),

    threads: 1

    log:
        str(
            STRINGENCY_EVALUATION_LOG_ROOT
            / "dada2"
            / "{marker}.log"
        )

    shell:
        r"""
        set -euo pipefail

        mkdir -p "$(dirname {output.evaluation_dir:q})"
        mkdir -p "$(dirname {log:q})"

        python {input.script:q} \
            --marker {wildcards.marker:q} \
            --config {input.config_file:q} \
            --experiments {input.experiments_file:q} \
            --results-root {params.results_root:q} \
            --outdir {output.evaluation_dir:q} \
            > {log:q} 2>&1
        """


# ============================================================
# ASV FILTERING EVALUATION TARGETS
# ============================================================
#
# One evaluation per marker.
#
# Each evaluation compares:
#   - The unfiltered DADA2 feature table for each profile
#   - The corresponding filtered feature table
#   - The corresponding unfiltered and filtered sequences
#   - Configuration and experiment registry
#
# This evaluates filtering consequences within each complete
# stringency profile and compares those consequences across
# profiles.
#
# Output:
#   results/stringency/evaluation/filtering/{marker}/
#
# ============================================================

STRINGENCY_FILTERING_EVALUATION_TARGETS = expand(
    str(
        STRINGENCY_EVALUATION_RESULTS_ROOT
        / "filtering"
        / "{marker}"
    ),
    marker=MARKERS,
)


rule evaluate_stringency_filtering:
    input:
        unfiltered_tables=expand(
            str(
                STRINGENCY_RESULTS_ROOT
                / "exports"
                / "dada2"
                / "{marker}"
                / "{profile_id}"
                / "feature-table"
                / "feature-table.tsv"
            ),
            marker="{marker}",
            profile_id=STRINGENCY_FILTERING_IDS,
        ),

        unfiltered_rep_seqs=expand(
            str(
                STRINGENCY_RESULTS_ROOT
                / "exports"
                / "dada2"
                / "{marker}"
                / "{profile_id}"
                / "rep-seqs"
                / "dna-sequences.fasta"
            ),
            marker="{marker}",
            profile_id=STRINGENCY_FILTERING_IDS,
        ),

        filtered_tables=expand(
            str(
                STRINGENCY_RESULTS_ROOT
                / "filtering"
                / "{marker}"
                / "{profile_id}"
                / "filtered"
                / "feature-table.tsv"
            ),
            marker="{marker}",
            profile_id=STRINGENCY_FILTERING_IDS,
        ),

        filtered_rep_seqs=expand(
            str(
                STRINGENCY_RESULTS_ROOT
                / "filtering"
                / "{marker}"
                / "{profile_id}"
                / "filtered"
                / "rep-seqs.fasta"
            ),
            marker="{marker}",
            profile_id=STRINGENCY_FILTERING_IDS,
        ),

        config_file=str(
            STRINGENCY_EVALUATION_CONFIG_FILE
        ),

        experiments_file=str(
            STRINGENCY_EVALUATION_EXPERIMENTS_FILE
        ),

        script=str(
            STRINGENCY_FILTERING_EVALUATION_SCRIPT
        ),

    output:
        evaluation_dir=directory(
            str(
                STRINGENCY_EVALUATION_RESULTS_ROOT
                / "filtering"
                / "{marker}"
            )
        ),

    params:
        results_root=str(
            RESULTS_ROOT
        ),

    threads: 1

    log:
        str(
            STRINGENCY_EVALUATION_LOG_ROOT
            / "filtering"
            / "{marker}.log"
        )

    shell:
        r"""
        set -euo pipefail

        mkdir -p "$(dirname {output.evaluation_dir:q})"
        mkdir -p "$(dirname {log:q})"

        python {input.script:q} \
            --marker {wildcards.marker:q} \
            --config {input.config_file:q} \
            --experiments {input.experiments_file:q} \
            --results-root {params.results_root:q} \
            --outdir {output.evaluation_dir:q} \
            > {log:q} 2>&1
        """


# ============================================================
# TAXONOMY EVALUATION TARGETS
# ============================================================
#
# One evaluation per marker.
#
# Each evaluation compares:
#   - Filtered taxonomy assignments for each profile
#   - Unfiltered taxonomy assignments for each profile
#   - Taxonomic assignment rates and resolution
#   - Agreement and differences across complete profiles
#   - Configuration and experiment registry
#
# Taxonomy thresholds are profile-specific and are not
# interpreted as isolated parameter effects.
#
# Output:
#   results/stringency/evaluation/taxonomy/{marker}/
#
# ============================================================

STRINGENCY_TAXONOMY_EVALUATION_TARGETS = expand(
    str(
        STRINGENCY_EVALUATION_RESULTS_ROOT
        / "taxonomy"
        / "{marker}"
    ),
    marker=MARKERS,
)


rule evaluate_stringency_taxonomy:
    input:
        filtered_assignments=expand(
            str(
                STRINGENCY_RESULTS_ROOT
                / "taxonomy"
                / "{marker}"
                / "{profile_id}"
                / "filtered"
                / "taxonomy_assignments.tsv"
            ),
            marker="{marker}",
            profile_id=STRINGENCY_TAXONOMY_IDS,
        ),

        filtered_summaries=expand(
            str(
                STRINGENCY_RESULTS_ROOT
                / "taxonomy"
                / "{marker}"
                / "{profile_id}"
                / "filtered"
                / "taxonomy_summary.tsv"
            ),
            marker="{marker}",
            profile_id=STRINGENCY_TAXONOMY_IDS,
        ),

        unfiltered_assignments=expand(
            str(
                STRINGENCY_RESULTS_ROOT
                / "taxonomy"
                / "{marker}"
                / "{profile_id}"
                / "unfiltered"
                / "taxonomy_assignments.tsv"
            ),
            marker="{marker}",
            profile_id=STRINGENCY_TAXONOMY_IDS,
        ),

        unfiltered_summaries=expand(
            str(
                STRINGENCY_RESULTS_ROOT
                / "taxonomy"
                / "{marker}"
                / "{profile_id}"
                / "unfiltered"
                / "taxonomy_summary.tsv"
            ),
            marker="{marker}",
            profile_id=STRINGENCY_TAXONOMY_IDS,
        ),

        config_file=str(
            STRINGENCY_EVALUATION_CONFIG_FILE
        ),

        experiments_file=str(
            STRINGENCY_EVALUATION_EXPERIMENTS_FILE
        ),

        script=str(
            STRINGENCY_TAXONOMY_EVALUATION_SCRIPT
        ),

    output:
        evaluation_dir=directory(
            str(
                STRINGENCY_EVALUATION_RESULTS_ROOT
                / "taxonomy"
                / "{marker}"
            )
        ),

    params:
        results_root=str(
            RESULTS_ROOT
        ),

    threads: 1

    log:
        str(
            STRINGENCY_EVALUATION_LOG_ROOT
            / "taxonomy"
            / "{marker}.log"
        )

    shell:
        r"""
        set -euo pipefail

        mkdir -p "$(dirname {output.evaluation_dir:q})"
        mkdir -p "$(dirname {log:q})"

        python {input.script:q} \
            --marker {wildcards.marker:q} \
            --config {input.config_file:q} \
            --experiments {input.experiments_file:q} \
            --results-root {params.results_root:q} \
            --outdir {output.evaluation_dir:q} \
            > {log:q} 2>&1
        """


# ============================================================
# AGGREGATE STRINGENCY EVALUATION TARGETS
# ============================================================

STRINGENCY_EVALUATION_TARGETS = [
    *STRINGENCY_DADA2_EVALUATION_TARGETS,
    *STRINGENCY_FILTERING_EVALUATION_TARGETS,
    *STRINGENCY_TAXONOMY_EVALUATION_TARGETS,
]
