
# ============================================================
# STRINGENCY VISUALIZATION
#
# Purpose:
#   Generate marker-specific visualizations from the completed
#   DADA2, filtering, and taxonomy evaluation outputs.
#
# Inputs:
#   results/stringency/evaluation/dada2/{marker}/
#   results/stringency/evaluation/filtering/{marker}/
#   results/stringency/evaluation/taxonomy/{marker}/
#
# Outputs:
#   results/stringency/visualization/{marker}/
#
# Logs:
#   logs/stringency/visualization/{marker}.log
#
# One visualization job is generated per marker.
# ============================================================


# ============================================================
# VALIDATE REQUIRED GLOBALS
# ============================================================

required_globals = [
    "MARKERS",
    "STRINGENCY_RESULTS_ROOT",
    "LOGS_ROOT",
    "STRINGENCY_SCRIPTS_DIR",
]

missing_globals = [
    name
    for name in required_globals
    if name not in globals()
]

if missing_globals:
    raise ValueError(
        "Missing required Snakefile globals for "
        "stringency visualization: "
        f"{missing_globals}"
    )

if not MARKERS:
    raise ValueError(
        "MARKERS must contain at least one marker."
    )


# ============================================================
# PATHS
# ============================================================

STRINGENCY_VISUALIZATION_SCRIPT = (
    STRINGENCY_SCRIPTS_DIR
    / "visualize_stringency.py"
)

STRINGENCY_VISUALIZATION_ROOT = (
    STRINGENCY_RESULTS_ROOT
    / "visualization"
)

STRINGENCY_VISUALIZATION_LOG_ROOT = (
    LOGS_ROOT
    / "stringency"
    / "visualization"
)


# ============================================================
# RULE: VISUALIZE STRINGENCY EVALUATIONS
# ============================================================

rule visualize_stringency:
    input:
        dada2=(
            STRINGENCY_RESULTS_ROOT
            / "evaluation"
            / "dada2"
            / "{marker}"
        ),

        filtering=(
            STRINGENCY_RESULTS_ROOT
            / "evaluation"
            / "filtering"
            / "{marker}"
        ),

        taxonomy=(
            STRINGENCY_RESULTS_ROOT
            / "evaluation"
            / "taxonomy"
            / "{marker}"
        ),

        script=STRINGENCY_VISUALIZATION_SCRIPT,

    output:
        visualization=directory(
            STRINGENCY_VISUALIZATION_ROOT
            / "{marker}"
        ),

    log:
        str(
            STRINGENCY_VISUALIZATION_LOG_ROOT
            / "{marker}.log"
        ),

    params:
        marker="{marker}",

    threads: 1

    shell:
        r"""
        set -euo pipefail

        mkdir -p "$(dirname {output.visualization:q})"
        mkdir -p "$(dirname {log:q})"

        python {input.script:q} \
            --marker {params.marker:q} \
            --dada2-dir {input.dada2:q} \
            --filtering-dir {input.filtering:q} \
            --taxonomy-dir {input.taxonomy:q} \
            --outdir {output.visualization:q} \
            > {log:q} 2>&1
        """


# ============================================================
# STRINGENCY VISUALIZATION TARGETS
# ============================================================

STRINGENCY_VISUALIZATION_TARGETS = expand(
    str(
        STRINGENCY_VISUALIZATION_ROOT
        / "{marker}"
    ),
    marker=MARKERS,
)
