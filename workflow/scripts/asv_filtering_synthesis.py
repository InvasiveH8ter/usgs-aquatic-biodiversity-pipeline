
#!/usr/bin/env python3
"""
ASV filtering synthesis
=======================

Integrates existing ASV-filtering evaluation outputs across:

    marker × DADA2 configuration × filtering configuration

The script does not rerun filtering or modify evaluation outputs.

Experimental comparisons
------------------------
1. Filtering effects:
   Each filtering treatment is compared with filtering_id == "baseline"
   within the SAME marker and dada2_id.

2. DADA2 configuration effects:
   Each DADA2 treatment is compared with dada2_id == "baseline"
   within the SAME marker and filtering_id.

3. Filtering × DADA2 interactions:
   Difference-in-differences comparing filtering effects under treatment
   DADA2 configurations against filtering effects under baseline DADA2.

Taxonomy diagnostics
--------------------
Taxonomy assignment comparisons, assignment changes, and taxonomy
validation outputs are preserved separately.

Taxonomy retention metrics are integrated because they quantify
the retention of taxa and reads relative to the unfiltered baseline
taxonomy assignments.

Metric integration
------------------
Only explicitly approved outcome metrics are integrated.

Numeric configuration parameters, identifiers, coordinates, and
other numeric metadata are deliberately excluded.

Baseline matching
-----------------
Missing baseline matches are retained as explicit unmatched records.

A narrowly defined exception handles the confirmed absence of
COI species-level Elliptio jayensis in the baseline DADA2
configuration.

For this taxon, missing baseline values are interpreted as zero
for taxonomic count metrics only. Retention ratios remain undefined.

Zero substitutions are explicitly flagged and do not change
the baseline matching status.

A separate baseline_match_coverage.tsv output reports matching
coverage for filtering effects, DADA2 comparisons, and interactions.

Expected directory structure
-----------------------------
results/evaluation/asv_filters/
    COI/
        baseline/
            baseline/
            global_reads_002/
            ...
        max_ee_f_001/
            baseline/
            global_reads_002/
            ...
    ND1/
        ...

Expected registry
-----------------
results/experiments/registry.tsv

Usage
-----
python workflow/scripts/asv_filtering_synthesis.py \
    --registry results/experiments/registry.tsv \
    --evaluation-dir results/evaluation/asv_filters \
    --outdir results/synthesis/asv_filtering \
    --verbose
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import pandas as pd


LOGGER = logging.getLogger("asv_filtering_synthesis")


# ============================================================
# EXPECTED INPUT TABLES
# ============================================================

EXPECTED_TABLES = [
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


# ============================================================
# TABLE CLASSIFICATION
# ============================================================

CONFIGURATION_TABLES = {
    "filtering_summary.tsv",
    "ntc_summary.tsv",
}

SAMPLE_TABLES = {
    "sample_metrics.tsv",
}

REMOVAL_REASON_TABLES = {
    "removal_reason_summary.tsv",
}

TAXONOMIC_TABLES = {
    "taxonomy_retention_summary.tsv",
}

ASV_LEVEL_TABLES = {
    "asv_metrics.tsv",
    "ntc_asv_metrics.tsv",
    "sequence_metrics.tsv",
}

TAXONOMY_DIAGNOSTIC_TABLES = {
    "taxonomy_assignment_changes.tsv",
    "taxonomy_assignment_comparison.tsv",
    "taxonomy_validation.tsv",
}


# ============================================================
# EXPLICIT OUTCOME METRIC DEFINITIONS
# ============================================================

METRIC_COLUMNS_BY_TABLE = {

    "filtering_summary.tsv": {
        "asvs_input",
        "asvs_retained",
        "asvs_removed",
        "asv_retention",
        "reads_input_all_samples",
        "reads_retained_all_samples",
        "read_retention_all_samples",
        "environmental_samples",
        "negative_control_samples",
        "mock_samples",
        "environmental_reads_input",
        "environmental_reads_retained",
        "environmental_reads_removed",
        "environmental_read_retention",
        "environmental_asv_observations_input",
        "environmental_asv_observations_retained",
        "environmental_asv_observation_retention",
        "mean_sample_read_retention",
        "median_sample_read_retention",
        "mean_sample_asv_richness_retention",
        "median_sample_asv_richness_retention",
        "samples_with_zero_filtered_asvs",
        "retained_control_counts_unchanged",
        "asvs_flagged_as_contaminants",
        "asvs_removed_by_contamination",
    },

    "ntc_summary.tsv": {
        "asvs_input",
        "asvs_flagged_as_contaminants",
        "asvs_removed_by_contamination",
        "asvs_removed_with_negative_control_multiplier_reason",
        "asvs_retained",
        "asvs_removed",
        "proportion_flagged_as_contaminants",
        "proportion_removed_by_contamination",
    },

    "removal_reason_summary.tsv": {
        "asvs_removed_with_reason",
        "proportion_of_removed_asvs",
    },

    "sample_metrics.tsv": {
        "raw_reads",
        "filtered_reads",
        "reads_removed",
        "read_retention",
        "raw_asv_richness",
        "filtered_asv_richness",
        "asvs_lost",
        "asv_richness_retention",
    },

    "taxonomy_retention_summary.tsv": {
        "asvs_input",
        "asvs_retained",
        "asvs_removed",
        "asv_retention",
        "reads_input",
        "reads_retained",
        "reads_removed",
        "read_retention",
    },
}


# ============================================================
# METRIC UNIT CLASSIFICATION
# ============================================================

PROPORTION_METRICS = {
    "asv_retention",
    "read_retention_all_samples",
    "environmental_read_retention",
    "environmental_asv_observation_retention",
    "mean_sample_read_retention",
    "median_sample_read_retention",
    "mean_sample_asv_richness_retention",
    "median_sample_asv_richness_retention",
    "read_retention",
    "asv_richness_retention",
    "proportion_flagged_as_contaminants",
    "proportion_removed_by_contamination",
    "proportion_of_removed_asvs",
}

BOOLEAN_METRICS = {
    "retained_control_counts_unchanged",
}

READ_METRICS = {
    "reads_input_all_samples",
    "reads_retained_all_samples",
    "environmental_reads_input",
    "environmental_reads_retained",
    "environmental_reads_removed",
    "raw_reads",
    "filtered_reads",
    "reads_removed",
    "reads_input",
    "reads_retained",
}

COUNT_METRICS = {
    "asvs_input",
    "asvs_retained",
    "asvs_removed",
    "environmental_samples",
    "negative_control_samples",
    "mock_samples",
    "environmental_asv_observations_input",
    "environmental_asv_observations_retained",
    "samples_with_zero_filtered_asvs",
    "asvs_flagged_as_contaminants",
    "asvs_removed_by_contamination",
    "asvs_removed_with_negative_control_multiplier_reason",
    "asvs_removed_with_reason",
    "raw_asv_richness",
    "filtered_asv_richness",
    "asvs_lost",
}

COUNT_METRIC_PREFIXES = (
    "n_",
)


def classify_metric_unit(metric: str) -> str:
    """Assign a unit classification to an approved outcome metric."""

    if metric in BOOLEAN_METRICS:
        return "boolean"

    if metric in PROPORTION_METRICS or metric.startswith("pct_"):
        return "proportion"

    if metric in READ_METRICS:
        return "reads"

    if metric in COUNT_METRICS:
        return "count"

    if metric.startswith(COUNT_METRIC_PREFIXES):
        return "count"

    return "numeric"


def metric_columns(
    filename: str,
    frame: pd.DataFrame,
) -> list[str]:
    """Return explicitly approved outcome metrics in source order."""

    approved = METRIC_COLUMNS_BY_TABLE.get(filename, set())

    return [
        column
        for column in frame.columns
        if column in approved
    ]


# ============================================================
# GENERAL UTILITIES
# ============================================================

def configure_logging(verbose: bool = False) -> None:

    level = logging.DEBUG if verbose else logging.INFO

    logging.basicConfig(
        level=level,
        format="%(levelname)s: %(message)s",
    )


def read_tsv(path: Path) -> pd.DataFrame:
    """Read a TSV and check for duplicate column names."""

    try:
        frame = pd.read_csv(
            path,
            sep="\t",
            dtype_backend="numpy_nullable",
        )

    except TypeError:
        frame = pd.read_csv(
            path,
            sep="\t",
        )

    if frame.columns.duplicated().any():

        duplicates = frame.columns[
            frame.columns.duplicated()
        ].tolist()

        raise ValueError(
            f"Duplicate columns in {path}: {duplicates}"
        )

    return frame


def normalize_stage(value: str) -> str:

    return "".join(
        character
        for character in str(value).strip().lower()
        if character.isalnum()
    )


def write_tsv(
    frame: pd.DataFrame,
    path: Path,
) -> None:

    path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    frame.to_csv(
        path,
        sep="\t",
        index=False,
        na_rep="",
    )


# ============================================================
# EXPERIMENT REGISTRY
# ============================================================

def load_registry(
    registry_path: Path,
) -> tuple[pd.DataFrame, pd.DataFrame]:

    registry = pd.read_csv(
        registry_path,
        sep="\t",
        dtype=str,
    ).fillna("")

    required_columns = {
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

    missing = required_columns - set(registry.columns)

    if missing:
        raise ValueError(
            f"Registry is missing columns: {sorted(missing)}"
        )

    normalized_stages = registry["stage"].map(normalize_stage)

    dada2_rows = registry[
        normalized_stages.str.contains(
            "dada2",
            regex=False,
        )
    ].copy()

    filtering_rows = registry[
        normalized_stages.str.contains(
            "filter",
            regex=False,
        )
    ].copy()

    if dada2_rows.empty:
        raise ValueError(
            "No DADA2 configurations found in registry."
        )

    if filtering_rows.empty:
        raise ValueError(
            "No filtering configurations found in registry."
        )

    for label, rows in [
        ("DADA2", dada2_rows),
        ("filtering", filtering_rows),
    ]:

        if rows["experiment_id"].duplicated().any():

            raise ValueError(
                f"Duplicate {label} experiment IDs in registry."
            )

        baseline_count = (
            rows["experiment_id"].str.lower() == "baseline"
        ).sum()

        if baseline_count != 1:

            raise ValueError(
                f"Expected one {label} baseline; "
                f"found {baseline_count}."
            )

    return dada2_rows, filtering_rows


# ============================================================
# CONFIGURATION GRID
# ============================================================

def build_configuration_grid(
    evaluation_dir: Path,
    dada2_rows: pd.DataFrame,
    filtering_rows: pd.DataFrame,
) -> tuple[list, list]:

    markers = sorted(
        path.name
        for path in evaluation_dir.iterdir()
        if path.is_dir()
        and not path.name.startswith(".")
    )

    if not markers:

        raise ValueError(
            f"No marker directories found in {evaluation_dir}"
        )

    dada2_ids = (
        dada2_rows["experiment_id"]
        .astype(str)
        .tolist()
    )

    filtering_ids = (
        filtering_rows["experiment_id"]
        .astype(str)
        .tolist()
    )

    configurations = [
        (marker, dada2_id, filtering_id)
        for marker in markers
        for dada2_id in dada2_ids
        for filtering_id in filtering_ids
    ]

    return configurations, markers


def build_configuration_metadata(
    configurations: list,
    dada2_rows: pd.DataFrame,
    filtering_rows: pd.DataFrame,
    evaluation_dir: Path,
) -> pd.DataFrame:

    dada2_lookup = (
        dada2_rows
        .set_index("experiment_id")
        .to_dict("index")
    )

    filtering_lookup = (
        filtering_rows
        .set_index("experiment_id")
        .to_dict("index")
    )

    records = []

    for marker, dada2_id, filtering_id in configurations:

        dada2 = dada2_lookup[dada2_id]
        filtering = filtering_lookup[filtering_id]

        run_dir = (
            evaluation_dir
            / marker
            / dada2_id
            / filtering_id
        )

        records.append({

            "marker": marker,
            "dada2_id": dada2_id,
            "filtering_id": filtering_id,

            "dada2_experiment_type":
                dada2.get("experiment_type", ""),

            "dada2_parameter":
                dada2.get("parameter", ""),

            "dada2_value":
                dada2.get("value", ""),

            "dada2_description":
                dada2.get("description", ""),

            "dada2_parameters_json":
                dada2.get("parameters_json", ""),

            "filtering_experiment_type":
                filtering.get("experiment_type", ""),

            "filtering_parameter":
                filtering.get("parameter", ""),

            "filtering_value":
                filtering.get("value", ""),

            "filtering_description":
                filtering.get("description", ""),

            "filtering_parameters_json":
                filtering.get("parameters_json", ""),

            "evaluation_directory": str(run_dir),

            "evaluation_directory_exists": run_dir.is_dir(),
        })

    return pd.DataFrame(records)


# ============================================================
# METRIC TABLE INTEGRATION
# ============================================================

def metric_level(filename: str) -> str:

    if filename in CONFIGURATION_TABLES:
        return "configuration"

    if filename in SAMPLE_TABLES:
        return "sample"

    if filename in REMOVAL_REASON_TABLES:
        return "removal_reason"

    if filename in TAXONOMIC_TABLES:
        return "taxonomic"

    return "other"


def get_entity(
    filename: str,
    row: pd.Series,
) -> str:

    if filename == "sample_metrics.tsv":
        return str(row.get("sample_id", ""))

    if filename == "removal_reason_summary.tsv":
        return str(row.get("removal_reason", ""))

    if filename == "taxonomy_retention_summary.tsv":

        return (
            f"{row.get('rank', '')}|"
            f"{row.get('taxon', '')}"
        )

    return "configuration"


def load_evaluation_tables(
    evaluation_dir: Path,
    configurations: list,
) -> tuple[pd.DataFrame, pd.DataFrame, list]:

    integrated_records = []
    taxonomy_diagnostics = []
    issues = []

    for marker, dada2_id, filtering_id in configurations:

        run_dir = (
            evaluation_dir
            / marker
            / dada2_id
            / filtering_id
        )

        if not run_dir.is_dir():

            issues.append({
                "check": "evaluation_directory_exists",
                "marker": marker,
                "dada2_id": dada2_id,
                "filtering_id": filtering_id,
                "status": "FAIL",
                "detail": str(run_dir),
            })

            continue

        missing_files = [
            filename
            for filename in EXPECTED_TABLES
            if not (run_dir / filename).is_file()
        ]

        if missing_files:

            issues.append({
                "check": "all_expected_tables_present",
                "marker": marker,
                "dada2_id": dada2_id,
                "filtering_id": filtering_id,
                "status": "FAIL",
                "detail": ";".join(missing_files),
            })

        for filename in EXPECTED_TABLES:

            path = run_dir / filename

            if not path.is_file():
                continue

            try:
                frame = read_tsv(path)

            except Exception as exc:

                issues.append({
                    "check": "table_readable",
                    "marker": marker,
                    "dada2_id": dada2_id,
                    "filtering_id": filtering_id,
                    "status": "FAIL",
                    "detail": f"{filename}: {exc}",
                })

                continue

            # ------------------------------------------------
            # TAXONOMY DIAGNOSTICS
            # ------------------------------------------------

            if filename in TAXONOMY_DIAGNOSTIC_TABLES:

                for record in frame.to_dict(orient="records"):

                    taxonomy_diagnostics.append({

                        "marker": marker,
                        "dada2_id": dada2_id,
                        "filtering_id": filtering_id,

                        "source_table": filename,

                        "comparison_basis":
                            "evaluation_defined_taxonomy_comparison",

                        **record,
                    })

                continue

            # ------------------------------------------------
            # ASV-LEVEL TABLES
            # ------------------------------------------------

            if filename in ASV_LEVEL_TABLES:
                continue

            # ------------------------------------------------
            # EXPLICIT METRIC SELECTION
            # ------------------------------------------------

            approved_metrics = METRIC_COLUMNS_BY_TABLE.get(
                filename,
                set(),
            )

            missing_metrics = (
                approved_metrics - set(frame.columns)
            )

            if missing_metrics:

                issues.append({
                    "check": "approved_metric_columns_present",
                    "marker": marker,
                    "dada2_id": dada2_id,
                    "filtering_id": filtering_id,
                    "status": "FAIL",
                    "detail": (
                        f"{filename}: "
                        f"missing={','.join(sorted(missing_metrics))}"
                    ),
                })

            metrics = metric_columns(
                filename,
                frame,
            )

            if not metrics:

                issues.append({
                    "check": "approved_metrics_available",
                    "marker": marker,
                    "dada2_id": dada2_id,
                    "filtering_id": filtering_id,
                    "status": "FAIL",
                    "detail": filename,
                })

                continue

            level = metric_level(filename)

            # ------------------------------------------------
            # INTEGRATE APPROVED OUTCOME METRICS
            # ------------------------------------------------

            for _, row in frame.iterrows():

                entity = get_entity(
                    filename,
                    row,
                )

                for metric in metrics:

                    value = pd.to_numeric(
                        row[metric],
                        errors="coerce",
                    )

                    if pd.isna(value):
                        continue

                    integrated_records.append({

                        "source_table": filename,

                        "metric_level": level,

                        "marker": marker,

                        "dada2_id": dada2_id,

                        "filtering_id": filtering_id,

                        "entity": entity,

                        "rank": row.get("rank", ""),

                        "taxon": row.get("taxon", ""),

                        "sample_id": row.get("sample_id", ""),

                        "metric": metric,

                        "metric_value": float(value),

                        "metric_unit": classify_metric_unit(metric),
                    })

            # ------------------------------------------------
            # FILTERING SUMMARY CONFIGURATION VALIDATION
            # ------------------------------------------------

            if filename == "filtering_summary.tsv":

                if len(frame) != 1:

                    issues.append({
                        "check": "filtering_summary_single_row",
                        "marker": marker,
                        "dada2_id": dada2_id,
                        "filtering_id": filtering_id,
                        "status": "FAIL",
                        "detail": f"observed_rows={len(frame)}",
                    })

                else:

                    row = frame.iloc[0]

                    for field, expected in [
                        ("marker", marker),
                        ("dada2_id", dada2_id),
                        ("filtering_id", filtering_id),
                    ]:

                        observed = str(row.get(field, ""))

                        if observed != expected:

                            issues.append({
                                "check":
                                    f"filtering_summary_{field}_matches_path",

                                "marker": marker,

                                "dada2_id": dada2_id,

                                "filtering_id": filtering_id,

                                "status": "FAIL",

                                "detail":
                                    f"observed={observed}; "
                                    f"expected={expected}",
                            })

    integrated = pd.DataFrame(integrated_records)

    diagnostics = pd.DataFrame(taxonomy_diagnostics)

    return integrated, diagnostics, issues


# ============================================================
# CONFIRMED ABSENT TAXON HANDLING
# ============================================================

CONFIRMED_ABSENT_TAXON = {
    "marker": "COI",
    "rank": "species",
    "taxon": "Elliptio jayensis",
}

TAXONOMIC_COUNT_METRICS = {
    "asvs_input",
    "asvs_retained",
    "asvs_removed",
    "reads_input",
    "reads_retained",
    "reads_removed",
}


def confirmed_absent_taxon_mask(
    frame: pd.DataFrame,
) -> pd.Series:
    """
    Identify the confirmed COI species-level taxon absent
    from the baseline DADA2 configuration.

    This is intentionally narrow. Other unmatched taxa must
    be investigated before zero substitution is considered.
    """

    required = {
        "marker",
        "rank",
        "taxon",
        "metric_level",
        "metric",
    }

    if not required.issubset(frame.columns):
        return pd.Series(False, index=frame.index)

    mask = (
        frame["marker"].eq(CONFIRMED_ABSENT_TAXON["marker"])
        & frame["rank"].eq(CONFIRMED_ABSENT_TAXON["rank"])
        & frame["taxon"].eq(CONFIRMED_ABSENT_TAXON["taxon"])
        & frame["metric_level"].eq("taxonomic")
        & frame["metric"].isin(TAXONOMIC_COUNT_METRICS)
    )

    return mask.fillna(False)


# ============================================================
# BASELINE EFFECT CALCULATIONS
# ============================================================

def calculate_effects(
    integrated: pd.DataFrame,
    configuration_column: str,
    grouping_columns: list,
    baseline_value: str,
    effect_name: str,
) -> pd.DataFrame:
    """
    Calculate treatment-minus-baseline effects.

    Baseline observations are matched using grouping_columns
    and metric/entity identity.

    Unmatched observations normally remain NA.

    Exception:
        Confirmed absence of COI species-level Elliptio jayensis
        in the baseline DADA2 configuration is interpreted as
        zero for taxonomic count metrics only.

    Retention ratios remain undefined when the taxon is absent.

    baseline_match remains False for zero-imputed observations.
    """

    if integrated.empty:
        return pd.DataFrame()

    keys = grouping_columns + [
        "source_table",
        "metric_level",
        "entity",
        "rank",
        "taxon",
        "sample_id",
        "metric",
        "metric_unit",
    ]

    keys = list(dict.fromkeys(keys))

    baseline = integrated[
        integrated[configuration_column].astype(str)
        == baseline_value
    ][keys + ["metric_value"]].copy()

    baseline = baseline.rename(
        columns={
            "metric_value": "baseline_value",
        }
    )

    treatment = integrated[
        integrated[configuration_column].astype(str)
        != baseline_value
    ][keys + [
        configuration_column,
        "metric_value",
    ]].copy()

    treatment = treatment.rename(
        columns={
            configuration_column: "treatment_configuration",
            "metric_value": "treatment_value",
        }
    )

    if treatment.empty:
        return pd.DataFrame()

    if baseline.empty:

        treatment["baseline_value"] = pd.NA
        treatment["baseline_match"] = False

        result = treatment

    else:

        result = treatment.merge(
            baseline,
            on=keys,
            how="left",
            validate="many_to_one",
            indicator="_baseline_merge",
        )

        result["baseline_match"] = (
            result["_baseline_merge"] == "both"
        )

        result = result.drop(
            columns=["_baseline_merge"]
        )

    # --------------------------------------------------------
    # CONFIRMED ABSENT-TAXON ZERO IMPUTATION
    # --------------------------------------------------------

    result["baseline_absence_zero_imputed"] = False

    absent_count_mask = (
        ~result["baseline_match"]
        & confirmed_absent_taxon_mask(result)
    )

    result.loc[
        absent_count_mask,
        "baseline_value",
    ] = 0.0

    result.loc[
        absent_count_mask,
        "baseline_absence_zero_imputed",
    ] = True

    # --------------------------------------------------------
    # EFFECT CALCULATION
    # --------------------------------------------------------

    result["difference"] = (
        result["treatment_value"]
        - result["baseline_value"]
    )

    result["relative_change_pct"] = pd.NA

    nonzero = (
        result["baseline_value"].notna()
        & (result["baseline_value"] != 0)
    )

    result.loc[nonzero, "relative_change_pct"] = (
        result.loc[nonzero, "difference"]
        / result.loc[nonzero, "baseline_value"]
        * 100
    )

    result["effect_type"] = effect_name

    result["baseline_configuration"] = baseline_value

    return result


# ============================================================
# FILTERING EFFECTS
# ============================================================

def build_filtering_effects(
    integrated: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:

    effects = calculate_effects(
        integrated=integrated,
        configuration_column="filtering_id",
        grouping_columns=[
            "marker",
            "dada2_id",
        ],
        baseline_value="baseline",
        effect_name=(
            "filtering_treatment_vs_within_dada2_baseline"
        ),
    )

    if effects.empty:

        return (
            effects,
            pd.DataFrame(),
            pd.DataFrame(),
        )

    effects = effects.rename(
        columns={
            "treatment_configuration": "filtering_id",
        }
    )

    sample_effects = effects[
        effects["metric_level"] == "sample"
    ].copy()

    taxonomy_effects = effects[
        effects["metric_level"] == "taxonomic"
    ].copy()

    return (
        effects,
        sample_effects,
        taxonomy_effects,
    )


# ============================================================
# DADA2 CONFIGURATION COMPARISONS
# ============================================================

def build_dada2_comparisons(
    integrated: pd.DataFrame,
) -> pd.DataFrame:

    comparisons = calculate_effects(
        integrated=integrated,
        configuration_column="dada2_id",
        grouping_columns=[
            "marker",
            "filtering_id",
        ],
        baseline_value="baseline",
        effect_name=(
            "dada2_treatment_vs_baseline_at_fixed_filtering"
        ),
    )

    if not comparisons.empty:

        comparisons = comparisons.rename(
            columns={
                "treatment_configuration":
                    "treatment_dada2_id",
            }
        )

    return comparisons


# ============================================================
# FILTERING × DADA2 INTERACTION
# ============================================================

def build_interaction_details(
    filtering_effects: pd.DataFrame,
) -> pd.DataFrame:
    """
    Calculate difference-in-differences:

        Filtering effect under treatment DADA2
        minus
        Filtering effect under baseline DADA2.

    Missing reference effects normally remain NA.

    Exception:
        For the confirmed COI species-level Elliptio jayensis
        absence under baseline DADA2, the reference filtering
        effect is zero for count metrics.

    Retention ratios remain undefined.

    interaction_reference_match remains False for zero-imputed
    reference effects.
    """

    if filtering_effects.empty:
        return pd.DataFrame()

    keys = [
        "marker",
        "filtering_id",
        "source_table",
        "metric_level",
        "entity",
        "rank",
        "taxon",
        "sample_id",
        "metric",
        "metric_unit",
    ]

    reference = filtering_effects[
        filtering_effects["dada2_id"] == "baseline"
    ][keys + [
        "difference",
    ]].rename(
        columns={
            "difference":
                "filtering_effect_under_baseline_dada2",
        }
    )

    treatment = filtering_effects[
        filtering_effects["dada2_id"] != "baseline"
    ][keys + [
        "dada2_id",
        "difference",
    ]].rename(
        columns={
            "dada2_id": "treatment_dada2_id",
            "difference":
                "filtering_effect_under_treatment_dada2",
        }
    )

    if treatment.empty:
        return pd.DataFrame()

    if reference.empty:

        treatment[
            "filtering_effect_under_baseline_dada2"
        ] = pd.NA

        treatment["interaction_reference_match"] = False

        result = treatment

    else:

        result = treatment.merge(
            reference,
            on=keys,
            how="left",
            validate="many_to_one",
            indicator="_reference_merge",
        )

        result["interaction_reference_match"] = (
            result["_reference_merge"] == "both"
        )

        result = result.drop(
            columns=["_reference_merge"]
        )

    # --------------------------------------------------------
    # CONFIRMED ABSENT-TAXON REFERENCE ZERO IMPUTATION
    # --------------------------------------------------------

    result["interaction_reference_zero_imputed"] = False

    absent_count_mask = (
        ~result["interaction_reference_match"]
        & confirmed_absent_taxon_mask(result)
    )

    result.loc[
        absent_count_mask,
        "filtering_effect_under_baseline_dada2",
    ] = 0.0

    result.loc[
        absent_count_mask,
        "interaction_reference_zero_imputed",
    ] = True

    # --------------------------------------------------------
    # DIFFERENCE-IN-DIFFERENCES
    # --------------------------------------------------------

    result["difference_in_differences"] = (
        result["filtering_effect_under_treatment_dada2"]
        - result["filtering_effect_under_baseline_dada2"]
    )

    result["interaction_definition"] = (
        "filtering_effect_under_treatment_dada2_minus_"
        "filtering_effect_under_baseline_dada2"
    )

    return result


# ============================================================
# BASELINE MATCH COVERAGE
# ============================================================

def build_match_coverage(
    filtering_effects: pd.DataFrame,
    dada2_comparisons: pd.DataFrame,
    interaction_details: pd.DataFrame,
) -> pd.DataFrame:
    """
    Summarize baseline matching coverage.

    Counts refer to treatment observations, not necessarily unique
    biological entities.

    Zero-imputed observations remain unmatched for coverage purposes.
    """

    records = []

    def append_coverage(
        frame: pd.DataFrame,
        effect_type: str,
        configuration_columns: list[str],
        match_column: str,
        zero_imputation_column: str,
    ) -> None:

        if frame.empty:
            return

        group_columns = configuration_columns + [
            "source_table",
            "metric_level",
            "metric",
            "metric_unit",
        ]

        for group_values, subset in frame.groupby(
            group_columns,
            dropna=False,
        ):

            if not isinstance(group_values, tuple):
                group_values = (group_values,)

            group_info = dict(
                zip(group_columns, group_values)
            )

            matched = int(
                subset[match_column].fillna(False).sum()
            )

            zero_imputed = int(
                subset[zero_imputation_column].fillna(False).sum()
            )

            total = len(subset)

            records.append({

                "effect_type": effect_type,

                **group_info,

                "n_treatment_observations": total,

                "n_baseline_matches": matched,

                "n_unmatched_baseline": total - matched,

                "n_zero_imputed": zero_imputed,

                "baseline_match_rate": (
                    matched / total if total else pd.NA
                ),
            })

    append_coverage(
        filtering_effects,
        "filtering_treatment_vs_baseline",
        [
            "marker",
            "dada2_id",
            "filtering_id",
        ],
        "baseline_match",
        "baseline_absence_zero_imputed",
    )

    append_coverage(
        dada2_comparisons,
        "dada2_treatment_vs_baseline",
        [
            "marker",
            "filtering_id",
            "treatment_dada2_id",
        ],
        "baseline_match",
        "baseline_absence_zero_imputed",
    )

    append_coverage(
        interaction_details,
        "filtering_x_dada2_interaction",
        [
            "marker",
            "treatment_dada2_id",
            "filtering_id",
        ],
        "interaction_reference_match",
        "interaction_reference_zero_imputed",
    )

    return pd.DataFrame(records)


# ============================================================
# SUMMARY TABLES
# ============================================================

def build_summaries(
    integrated: pd.DataFrame,
    filtering_effects: pd.DataFrame,
    interaction_details: pd.DataFrame,
) -> dict:

    summaries = {}

    if not integrated.empty:

        summaries["marker_summary.tsv"] = (
            integrated.groupby(
                [
                    "marker",
                    "source_table",
                    "metric_level",
                    "metric",
                    "metric_unit",
                ],
                dropna=False,
            )
            .agg(
                n_metric_observations=(
                    "metric_value",
                    "size",
                ),
                mean_value=(
                    "metric_value",
                    "mean",
                ),
                median_value=(
                    "metric_value",
                    "median",
                ),
                min_value=(
                    "metric_value",
                    "min",
                ),
                max_value=(
                    "metric_value",
                    "max",
                ),
            )
            .reset_index()
        )

    if not filtering_effects.empty:

        summaries["filtering_strategy_summary.tsv"] = (
            filtering_effects.groupby(
                [
                    "marker",
                    "filtering_id",
                    "source_table",
                    "metric_level",
                    "metric",
                    "metric_unit",
                ],
                dropna=False,
            )
            .agg(
                n_effect_observations=(
                    "difference",
                    "count",
                ),
                mean_difference=(
                    "difference",
                    "mean",
                ),
                median_difference=(
                    "difference",
                    "median",
                ),
                min_difference=(
                    "difference",
                    "min",
                ),
                max_difference=(
                    "difference",
                    "max",
                ),
            )
            .reset_index()
        )

        summaries["filtering_by_dada2_summary.tsv"] = (
            filtering_effects.groupby(
                [
                    "marker",
                    "dada2_id",
                    "filtering_id",
                    "source_table",
                    "metric_level",
                    "metric",
                    "metric_unit",
                ],
                dropna=False,
            )
            .agg(
                n_effect_observations=(
                    "difference",
                    "count",
                ),
                mean_filtering_effect=(
                    "difference",
                    "mean",
                ),
                median_filtering_effect=(
                    "difference",
                    "median",
                ),
            )
            .reset_index()
        )

    if not interaction_details.empty:

        summaries["filtering_interaction_summary.tsv"] = (
            interaction_details.groupby(
                [
                    "marker",
                    "treatment_dada2_id",
                    "filtering_id",
                    "source_table",
                    "metric_level",
                    "metric",
                    "metric_unit",
                ],
                dropna=False,
            )
            .agg(
                n_effect_observations=(
                    "difference_in_differences",
                    "count",
                ),
                mean_difference_in_differences=(
                    "difference_in_differences",
                    "mean",
                ),
                median_difference_in_differences=(
                    "difference_in_differences",
                    "median",
                ),
                min_difference_in_differences=(
                    "difference_in_differences",
                    "min",
                ),
                max_difference_in_differences=(
                    "difference_in_differences",
                    "max",
                ),
            )
            .reset_index()
        )

    return summaries


# ============================================================
# VALIDATION
# ============================================================

def validation_record(
    check: str,
    status: str,
    detail: str = "",
    marker: str = "",
    dada2_id: str = "",
    filtering_id: str = "",
) -> dict:

    return {
        "check": check,
        "status": status,
        "marker": marker,
        "dada2_id": dada2_id,
        "filtering_id": filtering_id,
        "detail": detail,
    }


def build_validation(
    configurations: list,
    markers: list,
    dada2_rows: pd.DataFrame,
    filtering_rows: pd.DataFrame,
    metadata: pd.DataFrame,
    integrated: pd.DataFrame,
    issues: list,
    filtering_effects: pd.DataFrame,
    dada2_comparisons: pd.DataFrame,
    interaction_details: pd.DataFrame,
) -> pd.DataFrame:

    records = []

    expected = (
        len(markers)
        * len(dada2_rows)
        * len(filtering_rows)
    )

    records.append(validation_record(
        "expected_configuration_grid_size",
        "PASS" if len(configurations) == expected else "FAIL",
        f"expected={expected}; observed={len(configurations)}",
    ))

    records.append(validation_record(
        "one_dada2_baseline",
        "PASS" if (
            dada2_rows["experiment_id"] == "baseline"
        ).sum() == 1 else "FAIL",
    ))

    records.append(validation_record(
        "one_filtering_baseline",
        "PASS" if (
            filtering_rows["experiment_id"] == "baseline"
        ).sum() == 1 else "FAIL",
    ))

    expected_per_marker = (
        len(dada2_rows)
        * len(filtering_rows)
    )

    for marker in markers:

        subset = metadata[
            metadata["marker"] == marker
        ]

        records.append(validation_record(
            "complete_marker_configuration_grid",
            "PASS" if len(subset) == expected_per_marker else "FAIL",
            f"expected={expected_per_marker}; observed={len(subset)}",
            marker=marker,
        ))

        for dada2_id in dada2_rows["experiment_id"].astype(str):

            dada2_subset = subset[
                subset["dada2_id"] == dada2_id
            ]

            baseline_count = (
                dada2_subset["filtering_id"] == "baseline"
            ).sum()

            records.append(validation_record(
                "one_filtering_baseline_per_marker_dada2",
                "PASS" if baseline_count == 1 else "FAIL",
                f"baseline_rows={baseline_count}",
                marker=marker,
                dada2_id=dada2_id,
            ))

    for issue in issues:

        records.append(validation_record(
            issue["check"],
            issue["status"],
            issue["detail"],
            issue.get("marker", ""),
            issue.get("dada2_id", ""),
            issue.get("filtering_id", ""),
        ))

    if not integrated.empty:

        duplicate_count = integrated.duplicated(
            subset=[
                "source_table",
                "marker",
                "dada2_id",
                "filtering_id",
                "entity",
                "metric",
                "rank",
                "taxon",
                "sample_id",
            ],
            keep=False,
        ).sum()

        records.append(validation_record(
            "integrated_metric_keys_unique",
            "PASS" if duplicate_count == 0 else "FAIL",
            f"duplicate_rows={duplicate_count}",
        ))

        valid_dada2 = set(
            dada2_rows["experiment_id"].astype(str)
        )

        valid_filtering = set(
            filtering_rows["experiment_id"].astype(str)
        )

        invalid = integrated[
            ~integrated["dada2_id"].isin(valid_dada2)
            | ~integrated["filtering_id"].isin(valid_filtering)
        ]

        records.append(validation_record(
            "integrated_metrics_use_registry_configurations",
            "PASS" if invalid.empty else "FAIL",
            f"invalid_rows={len(invalid)}",
        ))

        approved_metrics = {
            metric
            for metrics in METRIC_COLUMNS_BY_TABLE.values()
            for metric in metrics
        }

        unexpected = integrated[
            ~integrated["metric"].isin(approved_metrics)
        ]

        records.append(validation_record(
            "integrated_metrics_use_approved_outcomes",
            "PASS" if unexpected.empty else "FAIL",
            f"unexpected_rows={len(unexpected)}",
        ))

    else:

        records.append(validation_record(
            "integrated_metrics_nonempty",
            "FAIL",
            "No integrated metric records were generated.",
        ))

    # --------------------------------------------------------
    # ZERO-IMPUTATION FLAG VALIDATION
    # --------------------------------------------------------

    flag_checks = [
        (
            "filtering_effects_zero_imputation_flag",
            filtering_effects,
            "baseline_absence_zero_imputed",
        ),
        (
            "dada2_comparisons_zero_imputation_flag",
            dada2_comparisons,
            "baseline_absence_zero_imputed",
        ),
        (
            "interaction_details_zero_imputation_flag",
            interaction_details,
            "interaction_reference_zero_imputed",
        ),
    ]

    for check_name, frame, flag_column in flag_checks:

        flag_present = flag_column in frame.columns

        records.append(validation_record(
            check_name,
            "PASS" if flag_present else "FAIL",
            (
                f"flag={flag_column}; "
                f"zero_imputed_rows="
                f"{int(frame[flag_column].fillna(False).sum())}"
                if flag_present
                else f"Missing flag column: {flag_column}"
            ),
        ))

        if flag_present:

            imputed = frame[
                frame[flag_column].fillna(False)
            ]

            unexpected = imputed[
                ~confirmed_absent_taxon_mask(imputed)
            ]

            records.append(validation_record(
                f"{check_name}_restricted_to_confirmed_taxon",
                "PASS" if unexpected.empty else "FAIL",
                f"unexpected_imputed_rows={len(unexpected)}",
            ))

            # Every imputed record must remain unmatched.
            if "baseline_match" in imputed.columns:

                invalid_matches = imputed[
                    imputed["baseline_match"].fillna(False)
                ]

            elif "interaction_reference_match" in imputed.columns:

                invalid_matches = imputed[
                    imputed["interaction_reference_match"].fillna(False)
                ]

            else:

                invalid_matches = imputed

            records.append(validation_record(
                f"{check_name}_preserves_unmatched_status",
                "PASS" if invalid_matches.empty else "FAIL",
                f"incorrectly_matched_imputed_rows={len(invalid_matches)}",
            ))

            # Verify that the reference value is actually zero.
            reference_column = (
                "filtering_effect_under_baseline_dada2"
                if flag_column == "interaction_reference_zero_imputed"
                else "baseline_value"
            )

            if reference_column in imputed.columns:

                nonzero = imputed[
                    imputed[reference_column].isna()
                    | (imputed[reference_column] != 0)
                ]

            else:

                nonzero = imputed

            records.append(validation_record(
                f"{check_name}_reference_values_are_zero",
                "PASS" if nonzero.empty else "FAIL",
                f"nonzero_or_missing_reference_rows={len(nonzero)}",
            ))

    return pd.DataFrame(records)


# ============================================================
# COMMAND-LINE ARGUMENTS
# ============================================================

def parse_args():

    parser = argparse.ArgumentParser(
        description=(
            "Synthesize ASV-filtering evaluation outputs."
        )
    )

    parser.add_argument(
        "--registry",
        type=Path,
        default=Path("results/experiments/registry.tsv"),
    )

    parser.add_argument(
        "--evaluation-dir",
        type=Path,
        default=Path("results/evaluation/asv_filters"),
    )

    parser.add_argument(
        "--outdir",
        type=Path,
        default=Path("results/synthesis/asv_filtering"),
    )

    parser.add_argument(
        "--verbose",
        action="store_true",
    )

    return parser.parse_args()


# ============================================================
# MAIN
# ============================================================

def main():

    args = parse_args()

    configure_logging(args.verbose)

    registry_path = args.registry.resolve()
    evaluation_dir = args.evaluation_dir.resolve()
    outdir = args.outdir.resolve()

    if not registry_path.is_file():

        LOGGER.error(
            "Registry not found: %s",
            registry_path,
        )

        return 1

    if not evaluation_dir.is_dir():

        LOGGER.error(
            "Evaluation directory not found: %s",
            evaluation_dir,
        )

        return 1

    try:

        # ----------------------------------------------------
        # LOAD REGISTRY
        # ----------------------------------------------------

        dada2_rows, filtering_rows = load_registry(
            registry_path
        )

        configurations, markers = build_configuration_grid(
            evaluation_dir,
            dada2_rows,
            filtering_rows,
        )

        LOGGER.info(
            "Expected configuration grid: "
            "%d markers × %d DADA2 × %d filtering = %d",
            len(markers),
            len(dada2_rows),
            len(filtering_rows),
            len(configurations),
        )

        # ----------------------------------------------------
        # CONFIGURATION METADATA
        # ----------------------------------------------------

        metadata = build_configuration_metadata(
            configurations,
            dada2_rows,
            filtering_rows,
            evaluation_dir,
        )

        # ----------------------------------------------------
        # INTEGRATE EVALUATION TABLES
        # ----------------------------------------------------

        integrated, taxonomy_diagnostics, issues = (
            load_evaluation_tables(
                evaluation_dir,
                configurations,
            )
        )

        # ----------------------------------------------------
        # FILTERING EFFECTS
        # ----------------------------------------------------

        (
            filtering_effects,
            sample_effects,
            taxonomy_effects,
        ) = build_filtering_effects(
            integrated
        )

        # ----------------------------------------------------
        # DADA2 COMPARISONS
        # ----------------------------------------------------

        dada2_comparisons = build_dada2_comparisons(
            integrated
        )

        # ----------------------------------------------------
        # FILTERING × DADA2 INTERACTIONS
        # ----------------------------------------------------

        interaction_details = build_interaction_details(
            filtering_effects
        )

        # ----------------------------------------------------
        # BASELINE MATCH COVERAGE
        # ----------------------------------------------------

        match_coverage = build_match_coverage(
            filtering_effects,
            dada2_comparisons,
            interaction_details,
        )

        # ----------------------------------------------------
        # VALIDATION
        # ----------------------------------------------------

        validation = build_validation(
            configurations,
            markers,
            dada2_rows,
            filtering_rows,
            metadata,
            integrated,
            issues,
            filtering_effects,
            dada2_comparisons,
            interaction_details,
        )

        # ----------------------------------------------------
        # SUMMARIES
        # ----------------------------------------------------

        summaries = build_summaries(
            integrated,
            filtering_effects,
            interaction_details,
        )

        # ----------------------------------------------------
        # PRIMARY OUTPUTS
        # ----------------------------------------------------

        write_tsv(
            metadata,
            outdir / "configuration_metadata.tsv",
        )

        write_tsv(
            integrated,
            outdir / "integrated_metrics.tsv",
        )

        write_tsv(
            filtering_effects,
            outdir / "filtering_baseline_effects.tsv",
        )

        write_tsv(
            sample_effects,
            outdir / "sample_baseline_effects.tsv",
        )

        write_tsv(
            taxonomy_effects,
            outdir / "taxonomy_baseline_effects.tsv",
        )

        write_tsv(
            dada2_comparisons,
            outdir / "dada2_configuration_comparisons.tsv",
        )

        write_tsv(
            interaction_details,
            outdir / "filtering_interaction_details.tsv",
        )

        write_tsv(
            taxonomy_diagnostics,
            outdir / "taxonomy_comparison_diagnostics.tsv",
        )

        write_tsv(
            match_coverage,
            outdir / "baseline_match_coverage.tsv",
        )

        write_tsv(
            validation,
            outdir / "synthesis_validation.tsv",
        )

        # ----------------------------------------------------
        # SUMMARY OUTPUTS
        # ----------------------------------------------------

        for filename, frame in summaries.items():

            write_tsv(
                frame,
                outdir / "summaries" / filename,
            )

        # ----------------------------------------------------
        # FINAL REPORT
        # ----------------------------------------------------

        pass_count = (
            validation["status"] == "PASS"
        ).sum()

        fail_count = (
            validation["status"] == "FAIL"
        ).sum()

        LOGGER.info(
            "Configurations represented: %d",
            len(metadata),
        )

        LOGGER.info(
            "Integrated metric rows: %d",
            len(integrated),
        )

        LOGGER.info(
            "Filtering baseline-effect rows: %d",
            len(filtering_effects),
        )

        LOGGER.info(
            "Filtering zero-imputed rows: %d",
            filtering_effects[
                "baseline_absence_zero_imputed"
            ].sum()
            if "baseline_absence_zero_imputed"
            in filtering_effects.columns
            else 0,
        )

        LOGGER.info(
            "DADA2 comparison rows: %d",
            len(dada2_comparisons),
        )

        LOGGER.info(
            "DADA2 zero-imputed rows: %d",
            dada2_comparisons[
                "baseline_absence_zero_imputed"
            ].sum()
            if "baseline_absence_zero_imputed"
            in dada2_comparisons.columns
            else 0,
        )

        LOGGER.info(
            "Filtering interaction rows: %d",
            len(interaction_details),
        )

        LOGGER.info(
            "Interaction zero-imputed rows: %d",
            interaction_details[
                "interaction_reference_zero_imputed"
            ].sum()
            if "interaction_reference_zero_imputed"
            in interaction_details.columns
            else 0,
        )

        LOGGER.info(
            "Taxonomy diagnostic rows: %d",
            len(taxonomy_diagnostics),
        )

        LOGGER.info(
            "Baseline match coverage rows: %d",
            len(match_coverage),
        )

        LOGGER.info(
            "Validation: %d PASS, %d FAIL",
            pass_count,
            fail_count,
        )

        LOGGER.info(
            "Synthesis outputs written to: %s",
            outdir,
        )

        if fail_count:

            LOGGER.error(
                "Synthesis completed with validation failures."
            )

            return 2

        LOGGER.info(
            "ASV-filtering synthesis completed successfully."
        )

        return 0

    except Exception:

        LOGGER.exception(
            "ASV-filtering synthesis failed."
        )

        return 1


if __name__ == "__main__":
    sys.exit(main())
