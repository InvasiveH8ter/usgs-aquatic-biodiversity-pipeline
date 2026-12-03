
# ============================================================
# PHASE 1 ASV FILTERING
#
# Applies registered schema-v3 filtering configurations to
# every registered DADA2 configuration.
#
# Experimental design:
#
#   marker × DADA2 configuration × filtering configuration
#
# Inputs:
#   results/exports/dada2/{marker}/{dada2_id}/
#       feature-table/feature-table.tsv
#       rep-seqs/dna-sequences.fasta
#
# Outputs:
#   results/filtering/{marker}/{dada2_id}/{filtering_id}/
#       filtered/
#           feature-table.tsv
#           rep-seqs.fasta
#       raw_feature_table.tsv
#       sample_classification.tsv
#       asv_filter_metrics.tsv
#       contamination_screen.tsv
#       asv_removal_reasons.tsv
#       treatment_summary.tsv
#
# Filtering configurations are supplied by the shared
# schema-v3 registry in the main Snakefile.
# ============================================================

import re
from pathlib import Path


# ============================================================
# PATHS AND SCRIPT
# ============================================================

FILTERING_RESULTS_ROOT = Path(RESULTS_ROOT)
FILTERING_LOGS_ROOT = Path(LOGS_ROOT)
FILTERING_METADATA = Path(METADATA_FILE)

FILTERING_SCRIPT = (
    Path(BASE_DIR)
    / "workflow"
    / "scripts"
    / "filter_asvs.py"
)


# ============================================================
# VALIDATE SHARED REGISTRY
# ============================================================

required_registry_names = [
    "FILTERING_CONFIGS",
    "FILTERING_IDS",
    "DADA2_IDS",
    "FILTERING_RUNS",
    "MARKERS",
]

missing_registry_names = [
    name
    for name in required_registry_names
    if name not in globals()
]

if missing_registry_names:
    raise ValueError(
        "Missing required filtering registry definitions: "
        + ", ".join(missing_registry_names)
    )


FILTERING_REQUIRED_PARAMETERS = {
    "min_reads",
    "min_samples",
    "sample_min_reads",
    "ntc_multiplier",
}


if not FILTERING_IDS:
    raise ValueError(
        "No Phase 1 filtering configurations are registered."
    )

if not DADA2_IDS:
    raise ValueError(
        "No DADA2 configurations are registered."
    )

if not MARKERS:
    raise ValueError(
        "No markers are configured."
    )


if set(FILTERING_IDS) != set(FILTERING_CONFIGS):
    raise ValueError(
        "FILTERING_IDS and FILTERING_CONFIGS contain different "
        "experiment IDs. "
        f"IDs without configurations: "
        f"{sorted(set(FILTERING_IDS) - set(FILTERING_CONFIGS))}; "
        f"configurations without IDs: "
        f"{sorted(set(FILTERING_CONFIGS) - set(FILTERING_IDS))}"
    )


# Validate every registered filtering configuration.
for filtering_id in FILTERING_IDS:

    parameters = FILTERING_CONFIGS[filtering_id]

    if not isinstance(parameters, dict):
        raise ValueError(
            f"{filtering_id}: filtering configuration must be a mapping."
        )

    missing_parameters = (
        FILTERING_REQUIRED_PARAMETERS
        - set(parameters)
    )

    if missing_parameters:
        raise ValueError(
            f"{filtering_id}: missing filtering parameters: "
            f"{sorted(missing_parameters)}"
        )

    for parameter in FILTERING_REQUIRED_PARAMETERS:

        value = parameters[parameter]

        if isinstance(value, bool) or not isinstance(value, int):
            raise ValueError(
                f"{filtering_id}: {parameter} must be an integer."
            )

        if value < 1:
            raise ValueError(
                f"{filtering_id}: {parameter} must be >= 1."
            )


# ============================================================
# VALIDATE FILTERING RUNS
# ============================================================

# The main Snakefile supplies FILTERING_RUNS as a list of
# dictionaries:
#
#   {
#       "marker": marker,
#       "dada2_id": dada2_id,
#       "filtering_id": filtering_id,
#   }
#
# Do not reconstruct or overwrite this shared registry here.

FILTERING_VALID_RUNS = set()

for run in FILTERING_RUNS:

    if not isinstance(run, dict):
        raise ValueError(
            f"Invalid filtering run record: {run}"
        )

    required_fields = {
        "marker",
        "dada2_id",
        "filtering_id",
    }

    missing_fields = required_fields - set(run)

    if missing_fields:
        raise ValueError(
            "Filtering run is missing required fields: "
            f"{sorted(missing_fields)}"
        )

    marker = run["marker"]
    dada2_id = run["dada2_id"]
    filtering_id = run["filtering_id"]

    if marker not in MARKERS:
        raise ValueError(
            f"Unknown marker in filtering run: {marker}"
        )

    if dada2_id not in DADA2_IDS:
        raise ValueError(
            f"Unknown DADA2 configuration in filtering run: {dada2_id}"
        )

    if filtering_id not in FILTERING_IDS:
        raise ValueError(
            f"Unknown filtering configuration in filtering run: "
            f"{filtering_id}"
        )

    combination = (
        marker,
        dada2_id,
        filtering_id,
    )

    if combination in FILTERING_VALID_RUNS:
        raise ValueError(
            "Duplicate filtering run detected: "
            f"{combination}"
        )

    FILTERING_VALID_RUNS.add(combination)


EXPECTED_FILTERING_RUNS = (
    len(MARKERS)
    * len(DADA2_IDS)
    * len(FILTERING_IDS)
)

if len(FILTERING_VALID_RUNS) != EXPECTED_FILTERING_RUNS:
    raise ValueError(
        "Incomplete marker × DADA2 × filtering design. "
        f"Expected {EXPECTED_FILTERING_RUNS} runs; "
        f"found {len(FILTERING_VALID_RUNS)}."
    )


for marker in MARKERS:
    for dada2_id in DADA2_IDS:
        for filtering_id in FILTERING_IDS:

            combination = (
                marker,
                dada2_id,
                filtering_id,
            )

            if combination not in FILTERING_VALID_RUNS:
                raise ValueError(
                    "Missing filtering run: "
                    f"{marker} / {dada2_id} / {filtering_id}"
                )


# ============================================================
# OUTPUT PATHS
# ============================================================

def filtering_output_dir(
    marker,
    dada2_id,
    filtering_id,
):
    return (
        FILTERING_RESULTS_ROOT
        / "filtering"
        / marker
        / dada2_id
        / filtering_id
    )


def filtering_feature_table_path(
    marker,
    dada2_id,
    filtering_id,
):
    return str(
        filtering_output_dir(
            marker,
            dada2_id,
            filtering_id,
        )
        / "filtered"
        / "feature-table.tsv"
    )


def filtering_rep_seqs_path(
    marker,
    dada2_id,
    filtering_id,
):
    return str(
        filtering_output_dir(
            marker,
            dada2_id,
            filtering_id,
        )
        / "filtered"
        / "rep-seqs.fasta"
    )


def filtering_summary_path(
    marker,
    dada2_id,
    filtering_id,
):
    return str(
        filtering_output_dir(
            marker,
            dada2_id,
            filtering_id,
        )
        / "treatment_summary.tsv"
    )


# ============================================================
# INPUT PATHS
# ============================================================

def validate_filtering_wildcards(wildcards):

    combination = (
        wildcards.marker,
        wildcards.dada2_id,
        wildcards.filtering_id,
    )

    if combination not in FILTERING_VALID_RUNS:
        raise ValueError(
            "Invalid marker/DADA2/filtering combination: "
            f"{combination}"
        )


def filtering_table_input(wildcards):

    validate_filtering_wildcards(wildcards)

    return str(
        FILTERING_RESULTS_ROOT
        / "exports"
        / "dada2"
        / wildcards.marker
        / wildcards.dada2_id
        / "feature-table"
        / "feature-table.tsv"
    )


def filtering_rep_seqs_input(wildcards):

    validate_filtering_wildcards(wildcards)

    return str(
        FILTERING_RESULTS_ROOT
        / "exports"
        / "dada2"
        / wildcards.marker
        / wildcards.dada2_id
        / "rep-seqs"
        / "dna-sequences.fasta"
    )


# ============================================================
# FILTERING TARGETS
# ============================================================

FILTERING_TARGETS = [
    filtering_feature_table_path(
        run["marker"],
        run["dada2_id"],
        run["filtering_id"],
    )
    for run in FILTERING_RUNS
]


FILTERING_REP_SEQS_TARGETS = [
    filtering_rep_seqs_path(
        run["marker"],
        run["dada2_id"],
        run["filtering_id"],
    )
    for run in FILTERING_RUNS
]


FILTERING_SUMMARY_TARGETS = [
    filtering_summary_path(
        run["marker"],
        run["dada2_id"],
        run["filtering_id"],
    )
    for run in FILTERING_RUNS
]


# ============================================================
# FILTER ASVs
# ============================================================

rule filter_asvs:
    input:
        table=filtering_table_input,

        rep_seqs=filtering_rep_seqs_input,

        metadata=str(FILTERING_METADATA),

        script=str(FILTERING_SCRIPT)


    output:
        feature_table=(
            str(FILTERING_RESULTS_ROOT)
            + "/filtering/{marker}/{dada2_id}/{filtering_id}/"
            + "filtered/feature-table.tsv"
        ),

        rep_seqs=(
            str(FILTERING_RESULTS_ROOT)
            + "/filtering/{marker}/{dada2_id}/{filtering_id}/"
            + "filtered/rep-seqs.fasta"
        ),

        raw_table=(
            str(FILTERING_RESULTS_ROOT)
            + "/filtering/{marker}/{dada2_id}/{filtering_id}/"
            + "raw_feature_table.tsv"
        ),

        sample_classification=(
            str(FILTERING_RESULTS_ROOT)
            + "/filtering/{marker}/{dada2_id}/{filtering_id}/"
            + "sample_classification.tsv"
        ),

        metrics=(
            str(FILTERING_RESULTS_ROOT)
            + "/filtering/{marker}/{dada2_id}/{filtering_id}/"
            + "asv_filter_metrics.tsv"
        ),

        contamination=(
            str(FILTERING_RESULTS_ROOT)
            + "/filtering/{marker}/{dada2_id}/{filtering_id}/"
            + "contamination_screen.tsv"
        ),

        removal_reasons=(
            str(FILTERING_RESULTS_ROOT)
            + "/filtering/{marker}/{dada2_id}/{filtering_id}/"
            + "asv_removal_reasons.tsv"
        ),

        summary=(
            str(FILTERING_RESULTS_ROOT)
            + "/filtering/{marker}/{dada2_id}/{filtering_id}/"
            + "treatment_summary.tsv"
        )


    params:
        outdir=lambda wc: str(
            filtering_output_dir(
                wc.marker,
                wc.dada2_id,
                wc.filtering_id,
            )
        ),

        logdir=lambda wc: str(
            FILTERING_LOGS_ROOT
            / "filtering"
            / wc.marker
            / wc.dada2_id
        ),

        min_reads=lambda wc: FILTERING_CONFIGS[
            wc.filtering_id
        ]["min_reads"],

        min_samples=lambda wc: FILTERING_CONFIGS[
            wc.filtering_id
        ]["min_samples"],

        sample_min_reads=lambda wc: FILTERING_CONFIGS[
            wc.filtering_id
        ]["sample_min_reads"],

        ntc_multiplier=lambda wc: FILTERING_CONFIGS[
            wc.filtering_id
        ]["ntc_multiplier"],

        ntc_samples=NTC_SAMPLES,

        mock_samples=MOCK_SAMPLES


    log:
        str(
            FILTERING_LOGS_ROOT
            / "filtering"
            / "{marker}"
            / "{dada2_id}"
            / "{filtering_id}.log"
        )


    threads: 1


    wildcard_constraints:
        marker="|".join(
            re.escape(x) for x in MARKERS
        ),

        dada2_id="|".join(
            re.escape(x) for x in DADA2_IDS
        ),

        filtering_id="|".join(
            re.escape(x) for x in FILTERING_IDS
        )


    shell:
        r"""
        set -euo pipefail

        python {input.script:q} \
            --table {input.table:q} \
            --rep-seqs {input.rep_seqs:q} \
            --metadata {input.metadata:q} \
            --outdir {params.outdir:q} \
            --marker {wildcards.marker:q} \
            --dada2-id {wildcards.dada2_id:q} \
            --experiment-id {wildcards.filtering_id:q} \
            --min-reads {params.min_reads} \
            --min-samples {params.min_samples} \
            --sample-min-reads {params.sample_min_reads} \
            --ntc-multiplier {params.ntc_multiplier} \
            --ntc-samples {params.ntc_samples:q} \
            --mock-samples {params.mock_samples:q} \
            > {log:q} 2>&1
        """


# ============================================================
# REGISTRY SUMMARY
# ============================================================

print(
    f"Phase 1 filtering configurations: "
    f"{len(FILTERING_IDS)}"
)

print(
    f"DADA2 configurations: "
    f"{len(DADA2_IDS)}"
)

print(
    f"Markers: "
    f"{len(MARKERS)}"
)

print(
    f"Filtering runs per marker: "
    f"{len(DADA2_IDS) * len(FILTERING_IDS)}"
)

print(
    f"Total Phase 1 filtering runs: "
    f"{len(FILTERING_RUNS)}"
)
