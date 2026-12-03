
#!/usr/bin/env python3

"""
DADA2 parameter sensitivity synthesis.

Integrates existing DADA2 evaluation outputs across markers and
registered DADA2 configurations.

This script:
    1. Integrates evaluation metrics into a standardized long table.
    2. Joins registered experiment metadata to DADA2 configurations.
    3. Calculates treatment-versus-baseline effects.
    4. Validates evaluation inputs and synthesis outputs.

The script does not:
    - Rerun DADA2.
    - Recalculate evaluation metrics.
    - Modify evaluation outputs.
    - Treat ASVs as independent experimental replicates.

Outputs:
    configuration_metadata.tsv
    integrated_metrics.tsv
    baseline_effects.tsv
    synthesis_validation.tsv
"""

from __future__ import annotations

import argparse
import json
import math
import sys

from pathlib import Path

import pandas as pd
import yaml


# ============================================================
# CONSTANTS
# ============================================================

STAGE_NAME = "dada2"

REQUIRED_REGISTRY_COLUMNS = {
    "stage",
    "experiment_id",
    "experiment_type",
    "baseline_id",
    "parameter",
    "value",
    "is_baseline",
    "description",
    "parameters_json",
    "source_section",
}

REQUIRED_COLUMNS = {
    "run_summary.tsv": {
        "marker",
        "dada2_id",
        "n_asvs",
        "total_table_reads",
    },
    "sample_metrics.tsv": {
        "SampleID",
        "marker",
        "dada2_id",
    },
    "asv_prevalence.tsv": {
        "ASV_ID",
        "marker",
        "dada2_id",
        "total_reads",
        "n_samples",
        "sample_prevalence",
        "in_ntc",
        "in_mock",
    },
    "input_validation.tsv": {
        "marker",
        "dada2_id",
        "check",
        "status",
        "detail",
    },
    "pairwise_config_comparison.tsv": {
        "marker",
        "dada2_id_a",
        "dada2_id_b",
        "jaccard_similarity",
        "sorensen_dice",
    },
    "sample_config_comparison.tsv": {
        "marker",
        "dada2_id_a",
        "dada2_id_b",
        "SampleID",
        "jaccard_similarity",
    },
    "taxonomy_run_summary.tsv": {
        "marker",
        "baseline_dada2_id",
        "treatment_dada2_id",
        "asv_jaccard_similarity",
    },
    "taxonomy_assignment_comparison.tsv": {
        "marker",
        "baseline_dada2_id",
        "treatment_dada2_id",
        "exact_agreement_fraction_all_shared",
        "exact_agreement_fraction_assigned_both",
    },
    "taxonomy_assignment_changes.tsv": {
        "marker",
        "baseline_dada2_id",
        "treatment_dada2_id",
        "ASV",
        "comparison_category",
    },
    "taxonomy_rank_comparison.tsv": {
        "marker",
        "baseline_dada2_id",
        "treatment_dada2_id",
        "rank",
        "agreement_fraction_assigned_both",
        "agreement_fraction_all_shared",
    },
}

EVALUATION_FILES = list(REQUIRED_COLUMNS)

INTEGRATED_COLUMNS = [
    "source_table",
    "metric_level",
    "marker",
    "dada2_id",
    "baseline_id",
    "sample_id",
    "comparison_id",
    "dada2_id_a",
    "dada2_id_b",
    "rank",
    "entity",
    "metric",
    "metric_value",
    "metric_unit",
    "status",
]


# ============================================================
# ARGUMENTS
# ============================================================

def parse_args():

    parser = argparse.ArgumentParser(
        description=(
            "Integrate and synthesize DADA2 evaluation outputs."
        )
    )

    parser.add_argument(
        "--registry",
        required=True,
        type=Path,
        help="Experiment registry TSV.",
    )

    parser.add_argument(
        "--experiments",
        required=True,
        type=Path,
        help="Experiment configuration YAML.",
    )

    parser.add_argument(
        "--evaluation-dir",
        required=True,
        type=Path,
        help="Directory containing DADA2 evaluation outputs.",
    )

    parser.add_argument(
        "--baseline-id",
        required=True,
        help="Registered baseline experiment ID.",
    )

    parser.add_argument(
        "--markers",
        required=True,
        help="Comma-separated marker identifiers.",
    )

    parser.add_argument(
        "--output-dir",
        required=True,
        type=Path,
        help="Output directory.",
    )

    return parser.parse_args()


# ============================================================
# GENERAL HELPERS
# ============================================================

def add_validation(
    records,
    check,
    status,
    expected=None,
    observed=None,
    detail="",
):
    """Append one synthesis validation record."""

    records.append({
        "check": check,
        "status": status,
        "expected": expected,
        "observed": observed,
        "detail": detail,
    })


def read_tsv(path, required_columns=None):
    """Read a TSV and validate its required columns."""

    if not path.exists():
        raise FileNotFoundError(
            f"Required input file does not exist: {path}"
        )

    if path.stat().st_size == 0:
        raise ValueError(
            f"Required input file is empty: {path}"
        )

    dataframe = pd.read_csv(
        path,
        sep="\t",
        low_memory=False,
    )

    if required_columns:
        missing = (
            set(required_columns)
            - set(dataframe.columns)
        )

        if missing:
            raise ValueError(
                f"{path.name} is missing required columns: "
                f"{sorted(missing)}"
            )

    return dataframe


def is_true(value):
    """Interpret common TSV/YAML boolean representations."""

    if isinstance(value, bool):
        return value

    if pd.isna(value):
        return False

    return str(value).strip().lower() in {
        "true",
        "1",
        "yes",
        "y",
    }


def is_numeric_metric(series):
    """Determine whether a column contains numeric measurements."""

    return pd.api.types.is_numeric_dtype(series)


def metric_unit(metric):
    """
    Assign descriptive units to DADA2 evaluation metrics.

    Percentage metrics are stored on a 0-100 scale.
    Proportions are stored on a 0-1 scale.

    Explicit classifications take precedence over
    general naming conventions.
    """

    name = str(metric).strip().lower()

    # --------------------------------------------------------
    # Percentages: values already expressed on a 0-100 scale
    # --------------------------------------------------------

    percent_metrics = {
        "mean_pct_input_non_chimeric",
        "pct_input_merged",
        "pct_input_non_chimeric",
        "pct_input_passed_filter",
        "pct_non_chimeric_recovered",
        "pct_table_reads_of_input",
    }

    if name in percent_metrics:
        return "percent"

    # --------------------------------------------------------
    # Proportions: values expressed on a 0-1 scale
    # --------------------------------------------------------

    proportion_metrics = {
        "mean_asv_sample_prevalence",
        "median_asv_sample_prevalence",
        "jaccard_similarity",
        "sorensen_dice",
        "exact_agreement_fraction_all_shared",
        "exact_agreement_fraction_assigned_both",
        "agreement_fraction_all_shared",
        "agreement_fraction_assigned_both",
        "sample_prevalence",
    }

    if name in proportion_metrics:
        return "proportion"

    # --------------------------------------------------------
    # Counts
    # --------------------------------------------------------

    count_metrics = {
        "asvs_detected_in_mock",
        "asvs_detected_in_ntc",
        "n_asvs",
        "n_asvs_in_prevalence_table",
        "n_biological_samples",
        "n_fasta_sequences",
        "n_fasta_sequences_missing_from_table",
        "n_mock_samples",
        "n_ntc_samples",
        "n_samples_in_stats",
        "n_samples_in_table",
        "n_table_asvs_missing_from_fasta",
        "asvs_in_biological_samples",
        "asvs_in_mock",
        "asvs_in_ntc",
        "asvs_a",
        "asvs_b",
        "shared_asvs",
        "unique_to_a",
        "unique_to_b",
        "baseline_asvs",
        "treatment_asvs",
        "baseline_only_asvs_lost",
        "treatment_only_asvs_new",
        "shared_asvs_assigned_baseline",
        "shared_asvs_assigned_treatment",
        "shared_asvs_assigned_both",
        "shared_asvs_unassigned_both",
        "shared_asvs_assignment_lost",
        "shared_asvs_assignment_gained",
        "shared_asvs_same_taxonomy",
        "shared_asvs_different_taxonomy",
        "baseline_total_assigned_asvs",
        "treatment_total_assigned_asvs",
        "assigned_both",
        "assignment_gained",
        "assignment_lost",
        "different_taxonomy",
        "same_taxonomy",
        "unassigned_both",
        "baseline_asvs_assigned",
        "treatment_asvs_assigned",
        "different_taxon",
        "same_taxon",
        "assigned_in_both",
        "unassigned_in_both",
        "table_asvs",
        "mean_asvs_per_table_sample",
        "median_asvs_per_table_sample",
    }

    if name in count_metrics:
        return "count"

    # --------------------------------------------------------
    # Read counts
    # --------------------------------------------------------

    read_metrics = {
        "input",
        "filtered",
        "denoised",
        "merged",
        "non_chimeric",
        "table_reads",
        "total_table_reads",
        "mean_reads_per_table_sample",
        "median_reads_per_table_sample",
        "biological_table_reads",
        "mock_table_reads",
        "ntc_table_reads",
        "mean_asv_total_reads",
        "median_asv_total_reads",
    }

    if name in read_metrics or name.endswith("_reads"):
        return "reads"

    # --------------------------------------------------------
    # Other numeric metrics
    # --------------------------------------------------------

    return "numeric"


def safe_numeric(value):
    """Convert a value to a finite float, otherwise return NaN."""

    try:
        result = float(value)

        if not math.isfinite(result):
            return float("nan")

        return result

    except (TypeError, ValueError):
        return float("nan")


# ============================================================
# CONFIGURATION AND REGISTRY
# ============================================================

def read_experiment_configuration(path):
    """Load and validate the experiment configuration YAML."""

    if not path.exists():
        raise FileNotFoundError(
            f"Experiment configuration not found: {path}"
        )

    with path.open("r", encoding="utf-8") as handle:
        configuration = yaml.safe_load(handle)

    if not isinstance(configuration, dict):
        raise ValueError(
            "Experiment configuration must contain a YAML mapping."
        )

    if "baseline" not in configuration:
        raise ValueError(
            "Experiment configuration is missing 'baseline'."
        )

    if not isinstance(configuration["baseline"], dict):
        raise ValueError(
            "Experiment configuration baseline must be a mapping."
        )

    if STAGE_NAME not in configuration["baseline"]:
        raise ValueError(
            "Experiment configuration is missing baseline.dada2."
        )

    return configuration


def load_registry(
    registry_path,
    baseline_id,
    markers,
    validation,
):
    """
    Load the experiment registry and retain DADA2 configurations.

    The registry's experiment_id is the authoritative configuration
    identifier used by the DADA2 evaluation outputs.
    """

    registry = read_tsv(
        registry_path,
        REQUIRED_REGISTRY_COLUMNS,
    )

    registry = registry.loc[
        registry["stage"].astype(str).str.lower()
        == STAGE_NAME
    ].copy()

    if registry.empty:
        raise ValueError(
            "No DADA2 records were found in the experiment registry."
        )

    registry["is_baseline"] = (
        registry["is_baseline"].apply(is_true)
    )

    if registry["experiment_id"].duplicated().any():
        duplicates = registry.loc[
            registry["experiment_id"].duplicated(
                keep=False
            ),
            "experiment_id",
        ].tolist()

        raise ValueError(
            "Duplicate DADA2 registry identifiers: "
            f"{duplicates}"
        )

    baseline_rows = registry.loc[
        registry["is_baseline"]
    ]

    if len(baseline_rows) != 1:
        raise ValueError(
            "Expected exactly one registered DADA2 baseline; "
            f"found {len(baseline_rows)}."
        )

    registered_baseline = str(
        baseline_rows.iloc[0]["experiment_id"]
    )

    if registered_baseline != baseline_id:
        raise ValueError(
            "Baseline mismatch between workflow and registry: "
            f"{baseline_id!r} versus {registered_baseline!r}."
        )

    if not baseline_rows.iloc[0]["experiment_type"] == "baseline":
        raise ValueError(
            "The registered DADA2 baseline has an unexpected "
            "experiment_type."
        )

    if not registry["baseline_id"].astype(str).eq(
        baseline_id
    ).all():
        raise ValueError(
            "DADA2 registry records do not share the expected "
            "baseline_id."
        )

    registry["experiment_id"] = (
        registry["experiment_id"].astype(str)
    )

    registry["baseline_id"] = (
        registry["baseline_id"].astype(str)
    )

    registered_ids = set(registry["experiment_id"])

    add_validation(
        validation,
        "registry_unique_configuration_ids",
        "PASS",
        expected=len(registry),
        observed=len(registered_ids),
        detail="DADA2 registry identifiers are unique.",
    )

    add_validation(
        validation,
        "registry_single_baseline",
        "PASS",
        expected=1,
        observed=len(baseline_rows),
        detail=f"Registered baseline: {baseline_id}",
    )

    # Expand configuration metadata across markers.
    metadata = pd.concat(
        [
            registry.assign(marker=marker)
            for marker in markers
        ],
        ignore_index=True,
    )

    # Keep the original JSON and provide parsed parameter metadata.
    metadata["parameters_json"] = (
        metadata["parameters_json"].fillna("{}")
    )

    parsed_parameters = []

    for _, row in metadata.iterrows():

        try:
            parameters = json.loads(
                row["parameters_json"]
            )

            if not isinstance(parameters, dict):
                raise ValueError(
                    "parameters_json must decode to a JSON object."
                )

        except (json.JSONDecodeError, ValueError) as error:
            raise ValueError(
                "Invalid parameters_json for "
                f"{row['experiment_id']!r}: {error}"
            ) from error

        parsed_parameters.append(
            json.dumps(
                parameters,
                sort_keys=True,
            )
        )

    metadata["parameters_json"] = parsed_parameters

    metadata = metadata.rename(
        columns={
            "experiment_id": "dada2_id",
            "experiment_type": "configuration_type",
            "parameter": "parameter_name",
            "value": "parameter_value",
        }
    )

    metadata = metadata[
        [
            "marker",
            "stage",
            "dada2_id",
            "configuration_type",
            "baseline_id",
            "parameter_name",
            "parameter_value",
            "is_baseline",
            "description",
            "parameters_json",
            "source_section",
        ]
    ]

    return registry, metadata


def validate_baseline_configuration(
    configuration,
    registry,
    baseline_id,
    validation,
):
    """Compare baseline parameters in YAML and registry."""

    yaml_baseline = configuration["baseline"]["dada2"]

    if not isinstance(yaml_baseline, dict):
        raise ValueError(
            "baseline.dada2 must be a parameter mapping."
        )

    registry_baseline = registry.loc[
        registry["experiment_id"].astype(str)
        == baseline_id
    ].iloc[0]

    registry_parameters = json.loads(
        registry_baseline["parameters_json"]
    )

    if yaml_baseline != registry_parameters:
        raise ValueError(
            "Baseline DADA2 parameters in experiments.yml "
            "do not match the experiment registry.\n"
            f"YAML: {yaml_baseline}\n"
            f"Registry: {registry_parameters}"
        )

    add_validation(
        validation,
        "baseline_parameter_consistency",
        "PASS",
        expected=json.dumps(
            yaml_baseline,
            sort_keys=True,
        ),
        observed=json.dumps(
            registry_parameters,
            sort_keys=True,
        ),
        detail=(
            "Baseline DADA2 parameters agree between "
            "experiments.yml and registry.tsv."
        ),
    )


# ============================================================
# EVALUATION INPUTS
# ============================================================

def load_evaluation_tables(evaluation_dir):
    """Load and validate all required DADA2 evaluation tables."""

    tables = {}

    for filename in EVALUATION_FILES:

        path = evaluation_dir / filename

        tables[filename.removesuffix(".tsv")] = read_tsv(
            path,
            REQUIRED_COLUMNS[filename],
        )

    return tables


# ============================================================
# INTEGRATED METRICS
# ============================================================

def empty_metric_record():
    """Return a record with the standardized output schema."""

    return {
        column: None
        for column in INTEGRATED_COLUMNS
    }


def append_numeric_metrics(
    records,
    dataframe,
    source_table,
    metric_level,
    key_mapping,
    excluded_columns=None,
):
    """
    Convert numeric columns into standardized long-format records.

    key_mapping maps standardized output fields to source columns.
    """

    excluded_columns = set(excluded_columns or [])

    numeric_columns = [
        column
        for column in dataframe.columns
        if (
            column not in excluded_columns
            and column not in key_mapping.values()
            and is_numeric_metric(dataframe[column])
        )
    ]

    for _, row in dataframe.iterrows():

        base = empty_metric_record()

        base["source_table"] = source_table
        base["metric_level"] = metric_level

        for output_column, source_column in (
            key_mapping.items()
        ):

            if source_column in dataframe.columns:
                value = row[source_column]

                if pd.notna(value):
                    base[output_column] = value

        for metric in numeric_columns:

            value = safe_numeric(row[metric])

            if math.isnan(value):
                continue

            record = base.copy()

            record["metric"] = metric
            record["metric_value"] = value
            record["metric_unit"] = metric_unit(metric)

            records.append(record)


def build_prevalence_metrics(
    dataframe,
    records,
):
    """Summarize ASV prevalence observations by marker/configuration."""

    grouped = dataframe.groupby(
        ["marker", "dada2_id"],
        dropna=False,
    )

    summaries = []

    for (marker, dada2_id), group in grouped:

        prevalence = pd.to_numeric(
            group["sample_prevalence"],
            errors="coerce",
        )

        total_reads = pd.to_numeric(
            group["total_reads"],
            errors="coerce",
        )

        summaries.append({
            "marker": marker,
            "dada2_id": dada2_id,
            "n_asvs_in_prevalence_table": len(group),
            "mean_asv_sample_prevalence": prevalence.mean(),
            "median_asv_sample_prevalence": prevalence.median(),
            "mean_asv_total_reads": total_reads.mean(),
            "median_asv_total_reads": total_reads.median(),
            "asvs_detected_in_ntc": (
                group["in_ntc"].apply(is_true).sum()
            ),
            "asvs_detected_in_mock": (
                group["in_mock"].apply(is_true).sum()
            ),
        })

    summary = pd.DataFrame(summaries)

    append_numeric_metrics(
        records,
        summary,
        source_table="asv_prevalence",
        metric_level="configuration",
        key_mapping={
            "marker": "marker",
            "dada2_id": "dada2_id",
        },
    )


def build_taxonomy_change_metrics(
    dataframe,
    records,
):
    """Summarize ASV-level taxonomy assignment changes."""

    if dataframe.empty:
        return

    grouping_columns = [
        "marker",
        "baseline_dada2_id",
        "treatment_dada2_id",
        "comparison_category",
    ]

    summary = (
        dataframe
        .groupby(
            grouping_columns,
            dropna=False,
        )
        .size()
        .reset_index(name="n_asvs")
    )

    append_numeric_metrics(
        records,
        summary,
        source_table="taxonomy_assignment_changes",
        metric_level="taxonomy_change_category",
        key_mapping={
            "marker": "marker",
            "dada2_id": "treatment_dada2_id",
            "baseline_id": "baseline_dada2_id",
            "entity": "comparison_category",
        },
    )


def build_validation_metrics(
    dataframe,
    records,
):
    """Integrate the original evaluation validation observations."""

    for _, row in dataframe.iterrows():

        record = empty_metric_record()

        record.update({
            "source_table": "input_validation",
            "metric_level": "validation",
            "marker": row["marker"],
            "dada2_id": row["dada2_id"],
            "entity": row["check"],
            "metric": "validation_check",
            "metric_value": 1,
            "metric_unit": "observation",
            "status": row["status"],
        })

        records.append(record)


def build_integrated_metrics(tables, baseline_id):
    """Create the standardized long-format metrics table."""

    records = []

    baseline_id = str(baseline_id)

    def classify_configuration_comparison(row):
        """Classify a pairwise comparison relative to the baseline."""

        dada2_id_a = str(row["dada2_id_a"])
        dada2_id_b = str(row["dada2_id_b"])

        if dada2_id_a == baseline_id and dada2_id_b == baseline_id:
            return "baseline_vs_baseline"

        if dada2_id_a == baseline_id or dada2_id_b == baseline_id:
            return "baseline_vs_treatment"

        return "treatment_vs_treatment"

    # --------------------------------------------------------
    # Run-level configuration metrics
    # --------------------------------------------------------

    append_numeric_metrics(
        records,
        tables["run_summary"],
        source_table="run_summary",
        metric_level="configuration",
        key_mapping={
            "marker": "marker",
            "dada2_id": "dada2_id",
        },
    )

    # --------------------------------------------------------
    # Sample-level metrics
    # --------------------------------------------------------

    append_numeric_metrics(
        records,
        tables["sample_metrics"],
        source_table="sample_metrics",
        metric_level="sample",
        key_mapping={
            "marker": "marker",
            "dada2_id": "dada2_id",
            "sample_id": "SampleID",
            "entity": "sample_group",
        },
    )

    # --------------------------------------------------------
    # ASV prevalence summaries
    # --------------------------------------------------------

    build_prevalence_metrics(
        tables["asv_prevalence"],
        records,
    )

    # --------------------------------------------------------
    # Pairwise configuration comparisons
    # --------------------------------------------------------

    pairwise = tables["pairwise_config_comparison"].copy()

    pairwise["comparison_id"] = (
        pairwise["dada2_id_a"].astype(str)
        + "_vs_"
        + pairwise["dada2_id_b"].astype(str)
    )

    pairwise["comparison_type"] = pairwise.apply(
        classify_configuration_comparison,
        axis=1,
    )

    append_numeric_metrics(
        records,
        pairwise,
        source_table="pairwise_config_comparison",
        metric_level="configuration_comparison",
        key_mapping={
            "marker": "marker",
            "comparison_id": "comparison_id",
            "dada2_id_a": "dada2_id_a",
            "dada2_id_b": "dada2_id_b",
            "entity": "comparison_type",
        },
    )

    # --------------------------------------------------------
    # Sample-level pairwise configuration comparisons
    # --------------------------------------------------------

    sample_pairwise = tables[
        "sample_config_comparison"
    ].copy()

    sample_pairwise["comparison_id"] = (
        sample_pairwise["dada2_id_a"].astype(str)
        + "_vs_"
        + sample_pairwise["dada2_id_b"].astype(str)
    )

    sample_pairwise["comparison_type"] = sample_pairwise.apply(
        classify_configuration_comparison,
        axis=1,
    )

    append_numeric_metrics(
        records,
        sample_pairwise,
        source_table="sample_config_comparison",
        metric_level="sample_comparison",
        key_mapping={
            "marker": "marker",
            "sample_id": "SampleID",
            "comparison_id": "comparison_id",
            "dada2_id_a": "dada2_id_a",
            "dada2_id_b": "dada2_id_b",
            "entity": "comparison_type",
        },
    )

    # --------------------------------------------------------
    # Baseline-focused taxonomy run summary
    # --------------------------------------------------------

    append_numeric_metrics(
        records,
        tables["taxonomy_run_summary"],
        source_table="taxonomy_run_summary",
        metric_level="taxonomy_comparison",
        key_mapping={
            "marker": "marker",
            "dada2_id": "treatment_dada2_id",
            "baseline_id": "baseline_dada2_id",
            "comparison_id": "treatment_dada2_id",
        },
    )

    # --------------------------------------------------------
    # Taxonomy assignment agreement
    # --------------------------------------------------------

    append_numeric_metrics(
        records,
        tables["taxonomy_assignment_comparison"],
        source_table="taxonomy_assignment_comparison",
        metric_level="taxonomy_comparison",
        key_mapping={
            "marker": "marker",
            "dada2_id": "treatment_dada2_id",
            "baseline_id": "baseline_dada2_id",
            "comparison_id": "treatment_dada2_id",
        },
    )

    # --------------------------------------------------------
    # Taxonomy agreement by rank
    # --------------------------------------------------------

    append_numeric_metrics(
        records,
        tables["taxonomy_rank_comparison"],
        source_table="taxonomy_rank_comparison",
        metric_level="taxonomy_rank",
        key_mapping={
            "marker": "marker",
            "dada2_id": "treatment_dada2_id",
            "baseline_id": "baseline_dada2_id",
            "comparison_id": "treatment_dada2_id",
            "rank": "rank",
        },
    )

    # --------------------------------------------------------
    # ASV-level taxonomy assignment change summaries
    # --------------------------------------------------------

    build_taxonomy_change_metrics(
        tables["taxonomy_assignment_changes"],
        records,
    )

    # --------------------------------------------------------
    # Original evaluation validation observations
    # --------------------------------------------------------

    build_validation_metrics(
        tables["input_validation"],
        records,
    )

    # --------------------------------------------------------
    # Assemble standardized long-format output
    # --------------------------------------------------------

    result = pd.DataFrame(
        records,
        columns=INTEGRATED_COLUMNS,
    )

    return result


# ============================================================
# BASELINE EFFECTS
# ============================================================

def build_baseline_effects(
    integrated_metrics,
    baseline_id,
):
    """
    Calculate treatment-minus-baseline effects.

    Baseline effects are calculated only for configuration-level
    and sample-level measurements that represent direct metrics.

    Pairwise and taxonomy comparison statistics remain in
    integrated_metrics because those are already comparison
    outcomes rather than independent configuration measurements.
    """

    eligible_sources = {
        "run_summary",
        "sample_metrics",
        "asv_prevalence",
    }

    data = integrated_metrics.loc[
        integrated_metrics["source_table"].isin(
            eligible_sources
        )
        & integrated_metrics["dada2_id"].notna()
    ].copy()

    data["dada2_id"] = data["dada2_id"].astype(str)

    baseline = data.loc[
        data["dada2_id"] == baseline_id
    ].copy()

    treatments = data.loc[
        data["dada2_id"] != baseline_id
    ].copy()

    match_columns = [
        "source_table",
        "metric_level",
        "marker",
        "sample_id",
        "entity",
        "metric",
        "rank",
    ]

    baseline = baseline[
        match_columns + ["metric_value"]
    ].rename(
        columns={
            "metric_value": "baseline_value"
        }
    )

    effects = treatments.merge(
        baseline,
        on=match_columns,
        how="left",
        validate="many_to_one",
    )

    effects = effects.rename(
        columns={
            "dada2_id": "treatment_dada2_id",
        }
    )

    effects["baseline_id"] = baseline_id

    effects["difference"] = (
        effects["metric_value"]
        - effects["baseline_value"]
    )

    effects["relative_change_pct"] = float("nan")

    valid_baseline = (
        effects["baseline_value"].notna()
        & effects["baseline_value"].ne(0)
    )

    effects.loc[
        valid_baseline,
        "relative_change_pct",
    ] = (
        effects.loc[valid_baseline, "difference"]
        / effects.loc[valid_baseline, "baseline_value"]
        * 100
    )

    effects["difference_percentage_points"] = (
        float("nan")
    )

    proportion_mask = effects["metric_unit"].eq(
        "proportion"
    )

    percent_mask = effects["metric_unit"].eq(
        "percent"
    )

    effects.loc[
        proportion_mask,
        "difference_percentage_points",
    ] = (
        effects.loc[
            proportion_mask,
            "difference",
        ] * 100
    )

    effects.loc[
        percent_mask,
        "difference_percentage_points",
    ] = effects.loc[
        percent_mask,
        "difference",
    ]

    output_columns = [
        "source_table",
        "metric_level",
        "marker",
        "baseline_id",
        "treatment_dada2_id",
        "sample_id",
        "entity",
        "metric",
        "metric_unit",
        "baseline_value",
        "metric_value",
        "difference",
        "difference_percentage_points",
        "relative_change_pct",
    ]

    effects = effects[output_columns].rename(
        columns={
            "metric_value": "treatment_value",
        }
    )

    return effects


# ============================================================
# SYNTHESIS VALIDATION
# ============================================================

def validate_synthesis(
    registry,
    metadata,
    tables,
    integrated,
    baseline_id,
    markers,
    validation,
):
    """Run structural and cross-table synthesis checks."""

    expected_ids = set(
        registry["experiment_id"].astype(str)
    )

    expected_markers = set(markers)

    run_summary = tables["run_summary"].copy()

    run_summary["dada2_id"] = (
        run_summary["dada2_id"].astype(str)
    )

    run_keys = run_summary[
        ["marker", "dada2_id"]
    ]

    duplicate_runs = run_keys.duplicated().sum()

    add_validation(
        validation,
        "unique_marker_configuration_runs",
        "PASS" if duplicate_runs == 0 else "FAIL",
        expected=0,
        observed=int(duplicate_runs),
        detail=(
            "Each marker/configuration combination should "
            "have exactly one run-summary record."
        ),
    )

    observed_ids = set(
        run_summary["dada2_id"]
    )

    missing_ids = expected_ids - observed_ids
    unexpected_ids = observed_ids - expected_ids

    add_validation(
        validation,
        "registered_configurations_present",
        "PASS" if not missing_ids else "FAIL",
        expected=len(expected_ids),
        observed=len(observed_ids),
        detail=(
            f"Missing: {sorted(missing_ids)}; "
            f"unexpected: {sorted(unexpected_ids)}."
        ),
    )

    observed_markers = set(
        run_summary["marker"].astype(str)
    )

    missing_markers = expected_markers - observed_markers
    unexpected_markers = observed_markers - expected_markers

    add_validation(
        validation,
        "expected_markers_present",
        "PASS" if not missing_markers else "FAIL",
        expected=sorted(expected_markers),
        observed=sorted(observed_markers),
        detail=(
            f"Missing: {sorted(missing_markers)}; "
            f"unexpected: {sorted(unexpected_markers)}."
        ),
    )

    missing_combinations = []

    for marker in markers:

        marker_ids = set(
            run_summary.loc[
                run_summary["marker"].astype(str) == marker,
                "dada2_id",
            ]
        )

        for experiment_id in expected_ids - marker_ids:
            missing_combinations.append(
                f"{marker}/{experiment_id}"
            )

    add_validation(
        validation,
        "complete_marker_configuration_matrix",
        "PASS" if not missing_combinations else "FAIL",
        expected=len(markers) * len(expected_ids),
        observed=(
            len(markers) * len(expected_ids)
            - len(missing_combinations)
        ),
        detail=(
            "Missing marker/configuration combinations: "
            f"{missing_combinations[:20]}"
        ),
    )

    # Confirm baseline is represented for every marker.
    baseline_markers = set(
        run_summary.loc[
            run_summary["dada2_id"] == baseline_id,
            "marker",
        ].astype(str)
    )

    missing_baseline_markers = (
        expected_markers - baseline_markers
    )

    add_validation(
        validation,
        "baseline_present_for_each_marker",
        "PASS" if not missing_baseline_markers else "FAIL",
        expected=len(expected_markers),
        observed=len(baseline_markers),
        detail=(
            "Missing baseline markers: "
            f"{sorted(missing_baseline_markers)}"
        ),
    )

    # Confirm sample-level records use registered configurations.
    sample_metrics = tables["sample_metrics"]

    sample_ids = set(
        sample_metrics["dada2_id"].astype(str)
    )

    unknown_sample_ids = sample_ids - expected_ids

    add_validation(
        validation,
        "sample_metrics_configuration_ids",
        "PASS" if not unknown_sample_ids else "FAIL",
        expected=0,
        observed=len(unknown_sample_ids),
        detail=(
            "Unexpected configuration IDs in sample metrics: "
            f"{sorted(unknown_sample_ids)}"
        ),
    )

    # Taxonomy comparisons should all use the registered baseline.
    for table_name in [
        "taxonomy_run_summary",
        "taxonomy_assignment_comparison",
        "taxonomy_rank_comparison",
        "taxonomy_assignment_changes",
    ]:

        dataframe = tables[table_name]

        if dataframe.empty:
            continue

        baseline_column = "baseline_dada2_id"

        observed_baselines = set(
            dataframe[baseline_column].dropna().astype(str)
        )

        unexpected_baselines = (
            observed_baselines - {baseline_id}
        )

        add_validation(
            validation,
            f"{table_name}_baseline_consistency",
            "PASS" if not unexpected_baselines else "FAIL",
            expected=baseline_id,
            observed=sorted(observed_baselines),
            detail=(
                "Unexpected baseline IDs: "
                f"{sorted(unexpected_baselines)}"
            ),
        )

    # Report original evaluation validation outcomes.
    input_validation = tables["input_validation"]

    failed_statuses = {
        "fail",
        "failed",
        "error",
    }

    original_failures = input_validation.loc[
        input_validation["status"]
        .astype(str)
        .str.lower()
        .isin(failed_statuses)
    ]

    add_validation(
        validation,
        "original_evaluation_validation",
        "FAIL" if not original_failures.empty else "PASS",
        expected="No failed evaluation checks",
        observed=len(original_failures),
        detail=(
            "Original evaluation validation failures: "
            f"{len(original_failures)}."
        ),
    )

    # Report synthesis row counts.
    add_validation(
        validation,
        "integrated_metrics_generated",
        "PASS" if not integrated.empty else "FAIL",
        expected="At least one metric record",
        observed=len(integrated),
        detail="Long-format integrated metrics were generated.",
    )

    add_validation(
        validation,
        "configuration_metadata_generated",
        "PASS" if not metadata.empty else "FAIL",
        expected=len(markers) * len(expected_ids),
        observed=len(metadata),
        detail=(
            "Configuration metadata expanded across markers."
        ),
    )


# ============================================================
# OUTPUT
# ============================================================

def write_outputs(
    output_dir,
    metadata,
    integrated,
    effects,
    validation,
):
    """Write synthesis tables."""

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    metadata.to_csv(
        output_dir / "configuration_metadata.tsv",
        sep="\t",
        index=False,
    )

    integrated.to_csv(
        output_dir / "integrated_metrics.tsv",
        sep="\t",
        index=False,
    )

    effects.to_csv(
        output_dir / "baseline_effects.tsv",
        sep="\t",
        index=False,
    )

    validation_df = pd.DataFrame(
        validation,
        columns=[
            "check",
            "status",
            "expected",
            "observed",
            "detail",
        ],
    )

    validation_df.to_csv(
        output_dir / "synthesis_validation.tsv",
        sep="\t",
        index=False,
    )

    return validation_df


# ============================================================
# MAIN
# ============================================================

def main():

    args = parse_args()

    markers = [
        marker.strip()
        for marker in args.markers.split(",")
        if marker.strip()
    ]

    if not markers:
        raise ValueError(
            "At least one marker must be provided."
        )

    validation = []

    print("Loading experiment configuration...")

    configuration = read_experiment_configuration(
        args.experiments
    )

    print("Loading DADA2 experiment registry...")

    registry, metadata = load_registry(
        registry_path=args.registry,
        baseline_id=args.baseline_id,
        markers=markers,
        validation=validation,
    )

    validate_baseline_configuration(
        configuration=configuration,
        registry=registry,
        baseline_id=args.baseline_id,
        validation=validation,
    )

    print("Loading DADA2 evaluation tables...")

    tables = load_evaluation_tables(
        args.evaluation_dir
    )

    print("Integrating DADA2 evaluation metrics...")

    integrated = build_integrated_metrics(
        tables,
        baseline_id=args.baseline_id,
    )

    print("Calculating baseline effects...")

    effects = build_baseline_effects(
        integrated_metrics=integrated,
        baseline_id=args.baseline_id,
    )

    print("Validating synthesis outputs...")

    validate_synthesis(
        registry=registry,
        metadata=metadata,
        tables=tables,
        integrated=integrated,
        baseline_id=args.baseline_id,
        markers=markers,
        validation=validation,
    )

    validation_df = write_outputs(
        output_dir=args.output_dir,
        metadata=metadata,
        integrated=integrated,
        effects=effects,
        validation=validation,
    )

    failures = validation_df.loc[
        validation_df["status"] == "FAIL"
    ]

    print()
    print("DADA2 synthesis summary")
    print("----------------------")
    print(f"Markers: {len(markers)}")
    print(f"Registered configurations: {len(registry)}")
    print(f"Configuration metadata rows: {len(metadata)}")
    print(f"Integrated metric rows: {len(integrated)}")
    print(f"Baseline effect rows: {len(effects)}")
    print(f"Validation checks: {len(validation_df)}")
    print(f"Validation failures: {len(failures)}")
    print()
    print(f"Output directory: {args.output_dir}")

    if not failures.empty:

        print()
        print("Synthesis validation failures:")

        for _, row in failures.iterrows():
            print(
                f"  - {row['check']}: {row['detail']}"
            )

        raise RuntimeError(
            "DADA2 synthesis failed validation. "
            "Review synthesis_validation.tsv."
        )

    print()
    print("DADA2 synthesis completed successfully.")


if __name__ == "__main__":

    try:
        main()

    except Exception as error:

        print(
            f"ERROR: {error}",
            file=sys.stderr,
        )

        sys.exit(1)
