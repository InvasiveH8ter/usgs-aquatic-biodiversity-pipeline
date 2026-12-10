
#!/usr/bin/env python3
"""
Taxonomy threshold synthesis
============================

Integrates taxonomy evaluation outputs and isolates the independent
effects of:

    1. min_identity
    2. min_query_coverage

Experimental design
-------------------
The baseline and treatment configurations are read
from config/ofat_experiments.yml

Each treatment is compared with the configured baseline while
the other threshold is held constant.

The experiment YAML is the source of truth for the experimental
design. The generated experiment registry is independently
validated against that design.

The script does not rerun taxonomy assignment, BLAST retrieval,
or taxonomy evaluation. It does not modify evaluation outputs.

All outputs are TSV.
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd


# ============================================================
# CONFIGURATION
# ============================================================

EXPECTED_MARKERS = ["COI", "ND1"]

# These values are populated from config/experiments.yml
# by load_experiment_design() before synthesis begins.

BASELINE_ID: str
BASELINE_PARAMETERS: dict[str, Any]

EXPECTED_PARAMETERS: dict[str, dict[str, Any]]
EXPECTED_TAXONOMY_CONFIGS: list[str]
EXPECTED_TREATMENT_CONFIGS: list[str]

IDENTITY_CONFIGS: list[str]
COVERAGE_CONFIGS: list[str]


def load_experiment_design(path: Path) -> None:
    """
    Load taxonomy experiment expectations from ofat_experiments.yml.

    The YAML file is the source of truth for:
        - baseline ID and parameters
        - taxonomy treatment IDs
        - treatment parameters
        - identity and coverage treatment groups

    The generated TSV registry is validated independently
    against these definitions.
    """

    global BASELINE_ID
    global BASELINE_PARAMETERS
    global EXPECTED_PARAMETERS
    global EXPECTED_TAXONOMY_CONFIGS
    global EXPECTED_TREATMENT_CONFIGS
    global IDENTITY_CONFIGS
    global COVERAGE_CONFIGS

    try:
        import yaml
    except ImportError as exc:
        raise ImportError(
            "PyYAML is required to read experiments.yml. "
            "Install it in the Snakemake environment."
        ) from exc

    if not path.exists():
        raise FileNotFoundError(
            f"Experiment configuration not found: {path}"
        )

    with path.open("r", encoding="utf-8") as handle:
        config = yaml.safe_load(handle)

    if not isinstance(config, dict):
        raise ValueError(
            "Experiment configuration must contain a YAML mapping."
        )

    BASELINE_ID = str(config.get("baseline_id", "")).strip()

    if not BASELINE_ID:
        raise ValueError(
            "experiments.yml must define a non-empty baseline_id."
        )

    baseline = config.get("baseline", {})
    BASELINE_PARAMETERS = baseline.get("taxonomy")

    required_parameters = {
        "min_identity",
        "min_query_coverage",
        "max_evalue",
    }

    if not isinstance(BASELINE_PARAMETERS, dict):
        raise ValueError(
            "experiments.yml must define baseline.taxonomy."
        )

    missing = required_parameters - set(BASELINE_PARAMETERS)

    if missing:
        raise ValueError(
            "Baseline taxonomy configuration is missing "
            f"parameters: {sorted(missing)}"
        )

    BASELINE_PARAMETERS = {
        key: float(BASELINE_PARAMETERS[key])
        for key in required_parameters
    }

    EXPECTED_PARAMETERS = {
        BASELINE_ID: BASELINE_PARAMETERS.copy()
    }

    IDENTITY_CONFIGS = []
    COVERAGE_CONFIGS = []

    treatments = config.get("taxonomy", [])

    if not isinstance(treatments, list):
        raise ValueError(
            "The taxonomy section in experiments.yml "
            "must be a list of treatments."
        )

    for treatment in treatments:

        if not isinstance(treatment, dict):
            raise ValueError(
                f"Invalid taxonomy treatment: {treatment}"
            )

        experiment_id = str(
            treatment.get("experiment_id", "")
        ).strip()

        treatment_baseline = str(
            treatment.get("baseline_id", "")
        ).strip()

        parameter = str(
            treatment.get("parameter", "")
        ).strip()

        if not experiment_id:
            raise ValueError(
                "A taxonomy treatment is missing experiment_id."
            )

        if experiment_id == BASELINE_ID:
            raise ValueError(
                f"Treatment ID '{experiment_id}' conflicts "
                "with the baseline ID."
            )

        if experiment_id in EXPECTED_PARAMETERS:
            raise ValueError(
                f"Duplicate taxonomy experiment ID: {experiment_id}"
            )

        if treatment_baseline != BASELINE_ID:
            raise ValueError(
                f"Taxonomy treatment '{experiment_id}' references "
                f"baseline '{treatment_baseline}', but the configured "
                f"baseline is '{BASELINE_ID}'."
            )

        if parameter not in {
            "min_identity",
            "min_query_coverage",
        }:
            raise ValueError(
                f"Unsupported taxonomy treatment parameter "
                f"'{parameter}' in '{experiment_id}'. "
                "Only min_identity and min_query_coverage "
                "are supported by this synthesis."
            )

        if "value" not in treatment:
            raise ValueError(
                f"Taxonomy treatment '{experiment_id}' "
                "does not define a value."
            )

        parameters = BASELINE_PARAMETERS.copy()
        parameters[parameter] = float(treatment["value"])

        EXPECTED_PARAMETERS[experiment_id] = parameters

        if parameter == "min_identity":
            IDENTITY_CONFIGS.append(experiment_id)
        else:
            COVERAGE_CONFIGS.append(experiment_id)

    EXPECTED_TAXONOMY_CONFIGS = list(
        EXPECTED_PARAMETERS
    )

    EXPECTED_TREATMENT_CONFIGS = [
        experiment_id
        for experiment_id in EXPECTED_TAXONOMY_CONFIGS
        if experiment_id != BASELINE_ID
    ]

    if not IDENTITY_CONFIGS and not COVERAGE_CONFIGS:
        raise ValueError(
            "No taxonomy treatments were defined in experiments.yml."
        )

    logging.info(
        "Loaded taxonomy experiment design from %s",
        path,
    )
    logging.info("Baseline ID: %s", BASELINE_ID)
    logging.info(
        "Baseline parameters: %s",
        BASELINE_PARAMETERS,
    )
    logging.info(
        "Taxonomy configurations: %s",
        len(EXPECTED_TAXONOMY_CONFIGS),
    )
    logging.info(
        "Identity treatments: %s",
        IDENTITY_CONFIGS,
    )
    logging.info(
        "Coverage treatments: %s",
        COVERAGE_CONFIGS,
    )

RANKS = [
    "domain",
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "species",
]

EVALUATION_TABLES = [
    "taxonomy_run_summary.tsv",
    "taxonomic_rank_summary.tsv",
    "threshold_sensitivity.tsv",
    "asv_taxonomy_comparison.tsv",
    "assignment_changes.tsv",
]

RUN_SUMMARY_METRICS = [
    "n_asvs",
    "asvs_with_qualifying_hits",
    "asvs_assigned",
    "asvs_unassigned",
    "assignment_fraction",
    "mean_qualifying_hits_per_asv",
    "mean_tied_hits_per_asv",
    "asvs_domain",
    "domain_assignment_fraction",
    "unique_domain_taxa",
    "asvs_phylum",
    "phylum_assignment_fraction",
    "unique_phylum_taxa",
    "asvs_class",
    "class_assignment_fraction",
    "unique_class_taxa",
    "asvs_order",
    "order_assignment_fraction",
    "unique_order_taxa",
    "asvs_family",
    "family_assignment_fraction",
    "unique_family_taxa",
    "asvs_genus",
    "genus_assignment_fraction",
    "unique_genus_taxa",
    "asvs_species",
    "species_assignment_fraction",
    "unique_species_taxa",
]

RANK_SUMMARY_METRICS = [
    "asvs_assigned",
    "asvs_unassigned",
    "unique_taxa",
    "assignment_fraction",
]

ASV_CHANGE_COLUMNS = [
    "domain_change",
    "phylum_change",
    "class_change",
    "order_change",
    "family_change",
    "genus_change",
    "species_change",
]


# ============================================================
# LOGGING AND UTILITIES
# ============================================================

def configure_logging(verbose: bool = False) -> None:
    level = logging.DEBUG if verbose else logging.INFO

    logging.basicConfig(
        level=level,
        format="%(asctime)s [%(levelname)s] %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )


def log_dataframe(label: str, frame: pd.DataFrame) -> None:
    logging.info(
        "%s: %s rows x %s columns",
        label,
        f"{len(frame):,}",
        len(frame.columns),
    )


def read_tsv(path: Path) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(
            f"Required evaluation file not found: {path}"
        )

    frame = pd.read_csv(
        path,
        sep="\t",
        low_memory=False,
    )

    if frame.empty:
        logging.warning("Empty evaluation table: %s", path)

    return frame


def write_tsv(frame: pd.DataFrame, path: Path) -> None:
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

    logging.info(
        "Wrote %s (%s rows)",
        path,
        f"{len(frame):,}",
    )


def require_columns(
    frame: pd.DataFrame,
    columns: list[str],
    label: str,
) -> None:
    missing = [
        column
        for column in columns
        if column not in frame.columns
    ]

    if missing:
        raise ValueError(
            f"{label} is missing required columns: {missing}"
        )


def parse_bool(value: Any) -> bool:
    if isinstance(value, (bool, np.bool_)):
        return bool(value)

    if pd.isna(value):
        return False

    return str(value).strip().lower() in {
        "true",
        "t",
        "1",
        "yes",
    }


def safe_float(value: Any) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return np.nan


def metric_unit(metric: str) -> str:
    if "fraction" in metric:
        return "proportion"

    if metric.startswith("mean_"):
        return "mean"

    return "count"


def threshold_group(taxonomy_id: str) -> str:

    if taxonomy_id in IDENTITY_CONFIGS:
        return "min_identity"

    if taxonomy_id in COVERAGE_CONFIGS:
        return "min_query_coverage"

    if taxonomy_id == BASELINE_ID:
        return "baseline"

    raise ValueError(
        f"Unrecognized taxonomy configuration: {taxonomy_id}"
    )


# ============================================================
# VALIDATION
# ============================================================

class Validation:

    def __init__(self) -> None:
        self.records: list[dict[str, Any]] = []

    def add(
        self,
        check: str,
        passed: bool,
        observed: Any = "",
        expected: Any = "",
        detail: str = "",
    ) -> None:

        self.records.append(
            {
                "check": check,
                "status": "PASS" if passed else "FAIL",
                "observed": str(observed),
                "expected": str(expected),
                "detail": detail,
            }
        )

        logging.info(
            "[%s] %s | observed=%s | expected=%s",
            "PASS" if passed else "FAIL",
            check,
            observed,
            expected,
        )

    def dataframe(self) -> pd.DataFrame:
        return pd.DataFrame(self.records)

    def has_failures(self) -> bool:
        return any(
            record["status"] == "FAIL"
            for record in self.records
        )


# ============================================================
# EXPERIMENT REGISTRY
# ============================================================

def load_registry(
    path: Path,
    validation: Validation,
) -> pd.DataFrame:

    registry = read_tsv(path)

    required = [
        "stage",
        "experiment_id",
        "experiment_type",
        "baseline_id",
        "parameter",
        "value",
        "is_baseline",
        "parameters_json",
        "source_section",
    ]

    require_columns(
        registry,
        required,
        "Experiment registry",
    )

    taxonomy = registry.loc[
        registry["stage"].astype(str).str.lower()
        == "taxonomy"
    ].copy()

    taxonomy["experiment_id"] = (
        taxonomy["experiment_id"].astype(str)
    )

    taxonomy["is_baseline"] = (
        taxonomy["is_baseline"].map(parse_bool)
    )

    observed_ids = set(taxonomy["experiment_id"])
    expected_ids = set(EXPECTED_TAXONOMY_CONFIGS)

    validation.add(
        "registry_configuration_ids",
        observed_ids == expected_ids,
        sorted(observed_ids),
        sorted(expected_ids),
    )

    validation.add(
        "registry_configuration_count",
        len(taxonomy) == len(EXPECTED_TAXONOMY_CONFIGS),
        len(taxonomy),
        len(EXPECTED_TAXONOMY_CONFIGS),
    )

    validation.add(
        "registry_unique_configuration_ids",
        not taxonomy["experiment_id"].duplicated().any(),
        int(taxonomy["experiment_id"].duplicated().sum()),
        0,
    )

    baseline_rows = taxonomy.loc[
        taxonomy["is_baseline"]
    ]

    validation.add(
        "registry_single_baseline",
        len(baseline_rows) == 1,
        len(baseline_rows),
        1,
    )

    if len(baseline_rows) != 1:
        raise ValueError(
            "Taxonomy registry must contain exactly one baseline."
        )

    baseline = baseline_rows.iloc[0]

    validation.add(
        "registry_baseline_id",
        baseline["experiment_id"] == BASELINE_ID,
        baseline["experiment_id"],
        BASELINE_ID,
    )

    validation.add(
        "registry_baseline_reference",
        str(baseline["baseline_id"]) == BASELINE_ID,
        baseline["baseline_id"],
        BASELINE_ID,
    )

    for _, row in taxonomy.iterrows():

        experiment_id = row["experiment_id"]

        try:
            parameters = json.loads(row["parameters_json"])
        except Exception as exc:
            validation.add(
                f"registry_parameters_json_{experiment_id}",
                False,
                str(exc),
                "Valid JSON",
            )
            continue

        expected = EXPECTED_PARAMETERS.get(experiment_id)

        parameters_match = (
            expected is not None
            and set(parameters) >= set(expected)
            and all(
                np.isclose(
                    float(parameters[key]),
                    float(expected[key]),
                )
                for key in expected
            )
        )

        validation.add(
            f"registry_parameters_{experiment_id}",
            parameters_match,
            parameters,
            expected,
        )

    observed_evalues = set()

    for value in taxonomy["parameters_json"]:
        try:
            parameters = json.loads(value)
            observed_evalues.add(
                float(parameters["max_evalue"])
            )
        except Exception:
            continue

    expected_evalue = float(
        BASELINE_PARAMETERS["max_evalue"]
    )

    validation.add(
        "registry_fixed_max_evalue",
        observed_evalues == {expected_evalue},
        sorted(observed_evalues),
        [expected_evalue],
    )

    return taxonomy


def build_configuration_metadata(
    taxonomy_registry: pd.DataFrame,
) -> pd.DataFrame:

    records = []

    for _, row in taxonomy_registry.iterrows():

        parameters = json.loads(row["parameters_json"])

        records.append(
            {
                "stage": row["stage"],
                "taxonomy_id": row["experiment_id"],
                "threshold_group": threshold_group(
                    row["experiment_id"]
                ),
                "experiment_type": row["experiment_type"],
                "baseline_id": row["baseline_id"],
                "parameter": row["parameter"],
                "value": row["value"],
                "is_baseline": row["is_baseline"],
                "min_identity": parameters["min_identity"],
                "min_query_coverage": parameters[
                    "min_query_coverage"
                ],
                "max_evalue": parameters["max_evalue"],
                "source_section": row["source_section"],
                "parameters_json": row["parameters_json"],
            }
        )

    return pd.DataFrame(records)


# ============================================================
# LOAD EVALUATION TABLES
# ============================================================

def load_evaluation_tables(
    evaluation_dir: Path,
    validation: Validation,
) -> dict[str, dict[str, pd.DataFrame]]:

    tables: dict[str, dict[str, pd.DataFrame]] = {}

    for marker in EXPECTED_MARKERS:

        marker_dir = evaluation_dir / marker

        if not marker_dir.is_dir():
            raise FileNotFoundError(
                f"Missing marker evaluation directory: {marker_dir}"
            )

        tables[marker] = {}

        for filename in EVALUATION_TABLES:

            frame = read_tsv(marker_dir / filename)

            tables[marker][filename] = frame

            log_dataframe(
                f"{marker}/{filename}",
                frame,
            )

            if "marker" in frame.columns:

                observed = set(
                    frame["marker"].dropna().astype(str)
                )

                validation.add(
                    f"{marker}_{filename}_marker_consistency",
                    observed == {marker},
                    sorted(observed),
                    [marker],
                )

    return tables


# ============================================================
# EVALUATION VALIDATION
# ============================================================

def validate_evaluation_tables(
    tables: dict[str, dict[str, pd.DataFrame]],
    taxonomy_registry: pd.DataFrame,
    validation: Validation,
) -> None:

    expected_configs = set(EXPECTED_TAXONOMY_CONFIGS)
    expected_treatments = set(EXPECTED_TREATMENT_CONFIGS)

    registry_parameters = {
        row["experiment_id"]: json.loads(row["parameters_json"])
        for _, row in taxonomy_registry.iterrows()
    }

    for marker, marker_tables in tables.items():

        run = marker_tables["taxonomy_run_summary.tsv"]
        rank = marker_tables["taxonomic_rank_summary.tsv"]
        threshold = marker_tables["threshold_sensitivity.tsv"]
        asv = marker_tables["asv_taxonomy_comparison.tsv"]
        changes = marker_tables["assignment_changes.tsv"]

        require_columns(
            run,
            [
                "marker",
                "dada2_id",
                "filtering_id",
                "taxonomy_id",
                "min_identity",
                "min_query_coverage",
                *RUN_SUMMARY_METRICS,
            ],
            f"{marker} run summary",
        )

        require_columns(
            rank,
            [
                "marker",
                "dada2_id",
                "filtering_id",
                "taxonomy_id",
                "min_identity",
                "min_query_coverage",
                "rank",
                *RANK_SUMMARY_METRICS,
            ],
            f"{marker} rank summary",
        )

        require_columns(
            threshold,
            [
                "marker",
                "dada2_id",
                "filtering_id",
                "baseline_id",
                "taxonomy_id",
                "min_identity",
                "baseline_min_identity",
                "min_identity_delta",
                "min_query_coverage",
                "baseline_min_query_coverage",
                "min_query_coverage_delta",
                "changed_parameter",
            ],
            f"{marker} threshold sensitivity",
        )

        require_columns(
            asv,
            [
                "ASV",
                "baseline_id",
                "taxonomy_id",
                "assignment_change",
                "baseline_assigned",
                "comparison_assigned",
            ],
            f"{marker} ASV comparison",
        )

        require_columns(
            changes,
            [
                "ASV",
                "baseline_id",
                "taxonomy_id",
                "assignment_change",
            ],
            f"{marker} assignment changes",
        )

        # ----------------------------------------------------
        # Configuration coverage
        # ----------------------------------------------------

        for label, frame in [
            ("run", run),
            ("rank", rank),
            ("threshold", threshold),
        ]:

            observed = set(frame["taxonomy_id"].astype(str))

            validation.add(
                f"{marker}_{label}_configuration_coverage",
                observed == expected_configs,
                sorted(observed),
                sorted(expected_configs),
            )

        observed_asv_configs = set(
            asv["taxonomy_id"].astype(str)
        )

        validation.add(
            f"{marker}_ASV_treatment_configuration_coverage",
            observed_asv_configs == expected_treatments,
            sorted(observed_asv_configs),
            sorted(expected_treatments),
        )

        # ----------------------------------------------------
        # Expected row counts
        # ----------------------------------------------------

        validation.add(
            f"{marker}_run_summary_row_count",
            len(run) == len(EXPECTED_TAXONOMY_CONFIGS),
            len(run),
            len(EXPECTED_TAXONOMY_CONFIGS),
        )

        validation.add(
            f"{marker}_threshold_row_count",
            len(threshold) == len(EXPECTED_TAXONOMY_CONFIGS),
            len(threshold),
            len(EXPECTED_TAXONOMY_CONFIGS),
        )

        validation.add(
            f"{marker}_rank_summary_row_count",
            len(rank) == len(EXPECTED_TAXONOMY_CONFIGS) * len(RANKS),
            len(rank),
            len(EXPECTED_TAXONOMY_CONFIGS) * len(RANKS),
        )

        # ----------------------------------------------------
        # Unique records
        # ----------------------------------------------------

        validation.add(
            f"{marker}_run_unique_configurations",
            not run["taxonomy_id"].duplicated().any(),
            int(run["taxonomy_id"].duplicated().sum()),
            0,
        )

        validation.add(
            f"{marker}_rank_unique_records",
            not rank.duplicated(
                ["dada2_id", "filtering_id", "taxonomy_id", "rank"]
            ).any(),
            int(
                rank.duplicated(
                    ["dada2_id", "filtering_id", "taxonomy_id", "rank"]
                ).sum()
            ),
            0,
        )

        validation.add(
            f"{marker}_threshold_unique_configurations",
            not threshold["taxonomy_id"].duplicated().any(),
            int(threshold["taxonomy_id"].duplicated().sum()),
            0,
        )

        # ----------------------------------------------------
        # Baseline and comparison references
        # ----------------------------------------------------

        validation.add(
            f"{marker}_threshold_baseline_reference",
            set(threshold["baseline_id"].astype(str))
            == {BASELINE_ID},
            sorted(set(threshold["baseline_id"].astype(str))),
            [BASELINE_ID],
        )

        validation.add(
            f"{marker}_ASV_baseline_reference",
            set(asv["baseline_id"].astype(str))
            == {BASELINE_ID},
            sorted(set(asv["baseline_id"].astype(str))),
            [BASELINE_ID],
        )

        validation.add(
            f"{marker}_changes_baseline_reference",
            set(changes["baseline_id"].astype(str))
            == {BASELINE_ID} if len(changes) else True,
            sorted(set(changes["baseline_id"].astype(str))),
            [BASELINE_ID],
        )

        # ----------------------------------------------------
        # DADA2 and filtering scope
        # ----------------------------------------------------

        run_contexts = (
            run[["dada2_id", "filtering_id"]]
            .drop_duplicates()
        )

        validation.add(
            f"{marker}_single_DADA2_filtering_context",
            len(run_contexts) == 1,
            run_contexts.to_dict("records"),
            "One consistent context per marker",
        )

        # ----------------------------------------------------
        # ASV comparison completeness
        # ----------------------------------------------------

        validation.add(
            f"{marker}_ASV_unique_records",
            not asv.duplicated(["ASV", "taxonomy_id"]).any(),
            int(asv.duplicated(["ASV", "taxonomy_id"]).sum()),
            0,
        )

        treatment_counts = (
            asv.groupby("ASV")["taxonomy_id"].nunique()
        )

        validation.add(
            f"{marker}_ASV_complete_treatment_matrix",
            len(treatment_counts) > 0
            and treatment_counts.eq(len(EXPECTED_TREATMENT_CONFIGS)).all(),
            (
                int(treatment_counts.min())
                if len(treatment_counts)
                else 0
            ),
            len(EXPECTED_TREATMENT_CONFIGS),
        )

        baseline_run = run.loc[
            run["taxonomy_id"].astype(str) == BASELINE_ID
        ]

        expected_asvs = (
            int(baseline_run.iloc[0]["n_asvs"])
            if len(baseline_run) == 1
            else -1
        )

        observed_asvs = int(asv["ASV"].nunique())

        validation.add(
            f"{marker}_ASV_universe_matches_baseline",
            observed_asvs == expected_asvs,
            observed_asvs,
            expected_asvs,
        )

        # ----------------------------------------------------
        # Rank levels
        # ----------------------------------------------------

        observed_ranks = set(
            rank["rank"].astype(str).str.lower()
        )

        validation.add(
            f"{marker}_rank_levels",
            observed_ranks == set(RANKS),
            sorted(observed_ranks),
            sorted(RANKS),
        )

        # ----------------------------------------------------
        # Run parameters agree with registry
        # ----------------------------------------------------

        for _, row in run.iterrows():

            taxonomy_id = str(row["taxonomy_id"])
            expected = registry_parameters.get(taxonomy_id)

            if expected is None:
                continue

            identity_match = np.isclose(
                float(row["min_identity"]),
                float(expected["min_identity"]),
            )

            coverage_match = np.isclose(
                float(row["min_query_coverage"]),
                float(expected["min_query_coverage"]),
            )

            validation.add(
                f"{marker}_{taxonomy_id}_run_parameters",
                identity_match and coverage_match,
                (
                    f"identity={row['min_identity']}; "
                    f"coverage={row['min_query_coverage']}"
                ),
                (
                    f"identity={expected['min_identity']}; "
                    f"coverage={expected['min_query_coverage']}"
                ),
            )

        # ----------------------------------------------------
        # Threshold isolation
        # ----------------------------------------------------

        baseline_identity = float(
            BASELINE_PARAMETERS["min_identity"]
        )

        baseline_coverage = float(
            BASELINE_PARAMETERS["min_query_coverage"]
        )

        for _, row in threshold.iterrows():

            taxonomy_id = str(row["taxonomy_id"])

            if taxonomy_id == BASELINE_ID:
                continue

            expected = registry_parameters.get(taxonomy_id)

            if expected is None:
                continue

            identity_changed = not np.isclose(
                float(expected["min_identity"]),
                baseline_identity,
            )

            coverage_changed = not np.isclose(
                float(expected["min_query_coverage"]),
                baseline_coverage,
            )

            if identity_changed and not coverage_changed:
                expected_parameter = "min_identity"

            elif coverage_changed and not identity_changed:
                expected_parameter = "min_query_coverage"

            else:
                expected_parameter = "INVALID"

            validation.add(
                f"{marker}_{taxonomy_id}_independent_threshold",
                expected_parameter != "INVALID",
                expected_parameter,
                "Exactly one threshold differs from baseline",
            )

            validation.add(
                f"{marker}_{taxonomy_id}_changed_parameter_label",
                str(row["changed_parameter"]) == expected_parameter,
                row["changed_parameter"],
                expected_parameter,
            )

            validation.add(
                f"{marker}_{taxonomy_id}_threshold_parameter_values",
                (
                    np.isclose(
                        float(row["min_identity"]),
                        float(expected["min_identity"]),
                    )
                    and np.isclose(
                        float(row["min_query_coverage"]),
                        float(expected["min_query_coverage"]),
                    )
                ),
                (
                    f"identity={row['min_identity']}; "
                    f"coverage={row['min_query_coverage']}"
                ),
                (
                    f"identity={expected['min_identity']}; "
                    f"coverage={expected['min_query_coverage']}"
                ),
            )

        # ----------------------------------------------------
        # Assignment changes contain only changed records
        # ----------------------------------------------------

        unchanged_count = (
            changes["assignment_change"]
            .astype(str)
            .str.lower()
            .eq("unchanged")
            .sum()
        )

        validation.add(
            f"{marker}_assignment_changes_excludes_unchanged",
            unchanged_count == 0,
            int(unchanged_count),
            0,
        )

        # Confirm assignment-change records are a subset of the
        # full ASV comparison table.
        comparison_keys = set(
            zip(
                asv["ASV"].astype(str),
                asv["taxonomy_id"].astype(str),
            )
        )

        change_keys = set(
            zip(
                changes["ASV"].astype(str),
                changes["taxonomy_id"].astype(str),
            )
        )

        unmatched = change_keys - comparison_keys

        validation.add(
            f"{marker}_assignment_changes_are_comparison_subset",
            len(unmatched) == 0,
            len(unmatched),
            0,
        )

        # Compare the changed-record keys with all non-unchanged
        # ASV comparison records.
        changed_comparison_keys = set(
            zip(
                asv.loc[
                    asv["assignment_change"].astype(str).str.lower()
                    != "unchanged",
                    "ASV",
                ].astype(str),
                asv.loc[
                    asv["assignment_change"].astype(str).str.lower()
                    != "unchanged",
                    "taxonomy_id",
                ].astype(str),
            )
        )

        validation.add(
            f"{marker}_assignment_change_table_matches_comparison",
            change_keys == changed_comparison_keys,
            len(change_keys),
            len(changed_comparison_keys),
        )


# ============================================================
# INTEGRATED DIRECT METRICS
# ============================================================

def build_integrated_metrics(
    tables: dict[str, dict[str, pd.DataFrame]],
) -> pd.DataFrame:

    records = []

    for marker, marker_tables in tables.items():

        run = marker_tables["taxonomy_run_summary.tsv"]

        for _, row in run.iterrows():

            taxonomy_id = str(row["taxonomy_id"])

            for metric in RUN_SUMMARY_METRICS:

                records.append(
                    {
                        "source_table": "taxonomy_run_summary",
                        "metric_level": "configuration",
                        "marker": marker,
                        "dada2_id": row["dada2_id"],
                        "filtering_id": row["filtering_id"],
                        "taxonomy_id": taxonomy_id,
                        "threshold_group": threshold_group(taxonomy_id),
                        "min_identity": row["min_identity"],
                        "min_query_coverage": row["min_query_coverage"],
                        "rank": "",
                        "metric": metric,
                        "metric_value": row[metric],
                        "metric_unit": metric_unit(metric),
                    }
                )

        rank = marker_tables["taxonomic_rank_summary.tsv"]

        for _, row in rank.iterrows():

            taxonomy_id = str(row["taxonomy_id"])

            for metric in RANK_SUMMARY_METRICS:

                records.append(
                    {
                        "source_table": "taxonomic_rank_summary",
                        "metric_level": "rank",
                        "marker": marker,
                        "dada2_id": row["dada2_id"],
                        "filtering_id": row["filtering_id"],
                        "taxonomy_id": taxonomy_id,
                        "threshold_group": threshold_group(taxonomy_id),
                        "min_identity": row["min_identity"],
                        "min_query_coverage": row["min_query_coverage"],
                        "rank": row["rank"],
                        "metric": metric,
                        "metric_value": row[metric],
                        "metric_unit": metric_unit(metric),
                    }
                )

    return pd.DataFrame(records)


# ============================================================
# THRESHOLD EFFECTS
# ============================================================

def build_threshold_effects(
    tables: dict[str, dict[str, pd.DataFrame]],
) -> pd.DataFrame:

    records = []

    id_columns = {
        "marker",
        "dada2_id",
        "filtering_id",
        "baseline_id",
        "taxonomy_id",
        "min_identity",
        "baseline_min_identity",
        "min_identity_delta",
        "min_query_coverage",
        "baseline_min_query_coverage",
        "min_query_coverage_delta",
        "changed_parameter",
    }

    for marker, marker_tables in tables.items():

        frame = marker_tables["threshold_sensitivity.tsv"]

        # The baseline row is not a treatment effect.
        treatments = frame.loc[
            frame["taxonomy_id"].astype(str) != BASELINE_ID
        ]

        for _, row in treatments.iterrows():

            taxonomy_id = str(row["taxonomy_id"])
            parameter = threshold_group(taxonomy_id)

            if parameter not in {
                "min_identity",
                "min_query_coverage",
            }:
                raise ValueError(
                    f"Unexpected threshold group: {parameter}"
                )

            for column in frame.columns:

                if not column.startswith("baseline_"):
                    continue

                metric = column[len("baseline_"):]

                comparison_column = f"comparison_{metric}"
                delta_column = f"delta_{metric}"

                if (
                    comparison_column not in frame.columns
                    or delta_column not in frame.columns
                ):
                    continue

                baseline_value = row[column]
                treatment_value = row[comparison_column]
                difference = row[delta_column]

                baseline_numeric = safe_float(baseline_value)
                difference_numeric = safe_float(difference)

                if (
                    np.isfinite(baseline_numeric)
                    and baseline_numeric != 0
                    and np.isfinite(difference_numeric)
                ):
                    relative_change = (
                        difference_numeric
                        / abs(baseline_numeric)
                    ) * 100
                else:
                    relative_change = np.nan

                records.append(
                    {
                        "marker": marker,
                        "dada2_id": row["dada2_id"],
                        "filtering_id": row["filtering_id"],
                        "baseline_id": row["baseline_id"],
                        "taxonomy_id": taxonomy_id,
                        "threshold_group": parameter,
                        "changed_parameter": parameter,
                        "min_identity": row["min_identity"],
                        "baseline_min_identity": row[
                            "baseline_min_identity"
                        ],
                        "min_identity_delta": row[
                            "min_identity_delta"
                        ],
                        "min_query_coverage": row[
                            "min_query_coverage"
                        ],
                        "baseline_min_query_coverage": row[
                            "baseline_min_query_coverage"
                        ],
                        "min_query_coverage_delta": row[
                            "min_query_coverage_delta"
                        ],
                        "metric": metric,
                        "metric_unit": metric_unit(metric),
                        "baseline_value": baseline_value,
                        "treatment_value": treatment_value,
                        "difference": difference,
                        "relative_change_pct": relative_change,
                    }
                )

    return pd.DataFrame(records)


# ============================================================
# RANK-LEVEL THRESHOLD EFFECTS
# ============================================================

def build_rank_threshold_effects(
    tables: dict[str, dict[str, pd.DataFrame]],
) -> pd.DataFrame:

    records = []

    join_columns = [
        "marker",
        "dada2_id",
        "filtering_id",
        "rank",
    ]

    for marker, marker_tables in tables.items():

        frame = marker_tables["taxonomic_rank_summary.tsv"].copy()

        baseline = frame.loc[
            frame["taxonomy_id"].astype(str) == BASELINE_ID
        ].copy()

        treatments = frame.loc[
            frame["taxonomy_id"].astype(str) != BASELINE_ID
        ].copy()

        baseline = baseline[
            join_columns + RANK_SUMMARY_METRICS
        ].rename(
            columns={
                metric: f"baseline_{metric}"
                for metric in RANK_SUMMARY_METRICS
            }
        )

        merged = treatments.merge(
            baseline,
            on=join_columns,
            how="left",
            validate="many_to_one",
            indicator=True,
        )

        for _, row in merged.iterrows():

            taxonomy_id = str(row["taxonomy_id"])
            parameter = threshold_group(taxonomy_id)

            for metric in RANK_SUMMARY_METRICS:

                baseline_value = safe_float(
                    row[f"baseline_{metric}"]
                )

                treatment_value = safe_float(row[metric])

                if (
                    np.isfinite(baseline_value)
                    and np.isfinite(treatment_value)
                ):
                    difference = treatment_value - baseline_value
                else:
                    difference = np.nan

                if (
                    np.isfinite(baseline_value)
                    and baseline_value != 0
                    and np.isfinite(difference)
                ):
                    relative_change = (
                        difference / abs(baseline_value)
                    ) * 100
                else:
                    relative_change = np.nan

                records.append(
                    {
                        "marker": marker,
                        "dada2_id": row["dada2_id"],
                        "filtering_id": row["filtering_id"],
                        "baseline_id": BASELINE_ID,
                        "taxonomy_id": taxonomy_id,
                        "threshold_group": parameter,
                        "changed_parameter": parameter,
                        "min_identity": row["min_identity"],
                        "min_query_coverage": row[
                            "min_query_coverage"
                        ],
                        "rank": row["rank"],
                        "metric": metric,
                        "metric_unit": metric_unit(metric),
                        "baseline_value": baseline_value,
                        "treatment_value": treatment_value,
                        "difference": difference,
                        "relative_change_pct": relative_change,
                        "baseline_pair_status": row["_merge"],
                    }
                )

    return pd.DataFrame(records)


# ============================================================
# ASV-LEVEL COMPARISONS
# ============================================================

def build_asv_comparisons(
    tables: dict[str, dict[str, pd.DataFrame]],
) -> pd.DataFrame:

    frames = []

    for marker, marker_tables in tables.items():

        frame = marker_tables[
            "asv_taxonomy_comparison.tsv"
        ].copy()

        frame.insert(0, "marker", marker)

        frame["threshold_group"] = (
            frame["taxonomy_id"]
            .astype(str)
            .map(threshold_group)
        )

        frames.append(frame)

    combined = pd.concat(
        frames,
        ignore_index=True,
        sort=False,
    )

    return combined


# ============================================================
# ASSIGNMENT CHANGES
# ============================================================

def build_assignment_changes(
    tables: dict[str, dict[str, pd.DataFrame]],
) -> pd.DataFrame:

    frames = []

    for marker, marker_tables in tables.items():

        frame = marker_tables[
            "assignment_changes.tsv"
        ].copy()

        frame.insert(0, "marker", marker)

        frame["threshold_group"] = (
            frame["taxonomy_id"]
            .astype(str)
            .map(threshold_group)
        )

        frames.append(frame)

    return pd.concat(
        frames,
        ignore_index=True,
        sort=False,
    )


def build_assignment_change_summary(
    changes: pd.DataFrame,
) -> pd.DataFrame:

    if changes.empty:
        return pd.DataFrame()

    return (
        changes.groupby(
            [
                "marker",
                "threshold_group",
                "taxonomy_id",
                "assignment_change",
            ],
            dropna=False,
        )
        .agg(
            changed_ASV_records=("ASV", "size"),
            unique_ASVs=("ASV", "nunique"),
        )
        .reset_index()
        .sort_values(
            [
                "marker",
                "threshold_group",
                "taxonomy_id",
                "assignment_change",
            ]
        )
        .reset_index(drop=True)
    )


def build_rank_change_summary(
    changes: pd.DataFrame,
) -> pd.DataFrame:

    available = [
        column
        for column in ASV_CHANGE_COLUMNS
        if column in changes.columns
    ]

    if not available or changes.empty:
        return pd.DataFrame()

    records = []

    for column in available:

        rank = column.replace("_change", "")

        grouped = (
            changes.groupby(
                [
                    "marker",
                    "threshold_group",
                    "taxonomy_id",
                    column,
                ],
                dropna=False,
            )
            .agg(
                changed_ASV_records=("ASV", "size"),
                unique_ASVs=("ASV", "nunique"),
            )
            .reset_index()
            .rename(
                columns={column: "change_type"}
            )
        )

        grouped["rank"] = rank

        records.append(grouped)

    return pd.concat(
        records,
        ignore_index=True,
        sort=False,
    )


# ============================================================
# SUMMARIES
# ============================================================

def build_marker_summary(
    tables: dict[str, dict[str, pd.DataFrame]],
) -> pd.DataFrame:

    records = []

    for marker, marker_tables in tables.items():

        run = marker_tables["taxonomy_run_summary.tsv"]

        baseline = run.loc[
            run["taxonomy_id"].astype(str) == BASELINE_ID
        ]

        if len(baseline) != 1:
            continue

        baseline = baseline.iloc[0]

        records.append(
            {
                "marker": marker,
                "baseline_n_asvs": baseline["n_asvs"],
                "baseline_asvs_with_qualifying_hits": baseline[
                    "asvs_with_qualifying_hits"
                ],
                "baseline_asvs_assigned": baseline["asvs_assigned"],
                "baseline_asvs_unassigned": baseline["asvs_unassigned"],
                "baseline_assignment_fraction": baseline[
                    "assignment_fraction"
                ],
                "baseline_genus_assignments": baseline["asvs_genus"],
                "baseline_species_assignments": baseline[
                    "asvs_species"
                ],
                "baseline_unique_genera": baseline[
                    "unique_genus_taxa"
                ],
                "baseline_unique_species": baseline[
                    "unique_species_taxa"
                ],
                "n_identity_treatments": len(IDENTITY_CONFIGS),
                "n_coverage_treatments": len(COVERAGE_CONFIGS),
                "n_taxonomy_configurations": len(run),
            }
        )

    return pd.DataFrame(records)


def build_taxonomy_parameter_summary(
    tables: dict[str, dict[str, pd.DataFrame]],
) -> pd.DataFrame:

    frames = []

    for marker, marker_tables in tables.items():

        frame = marker_tables[
            "taxonomy_run_summary.tsv"
        ].copy()

        frame["threshold_group"] = (
            frame["taxonomy_id"]
            .astype(str)
            .map(threshold_group)
        )

        frames.append(frame)

    return (
        pd.concat(
            frames,
            ignore_index=True,
            sort=False,
        )
        .sort_values(
            ["marker", "threshold_group", "taxonomy_id"]
        )
        .reset_index(drop=True)
    )


def build_rank_summary(
    tables: dict[str, dict[str, pd.DataFrame]],
) -> pd.DataFrame:

    frames = []

    for marker, marker_tables in tables.items():

        frame = marker_tables[
            "taxonomic_rank_summary.tsv"
        ].copy()

        frame["threshold_group"] = (
            frame["taxonomy_id"]
            .astype(str)
            .map(threshold_group)
        )

        frames.append(frame)

    return (
        pd.concat(
            frames,
            ignore_index=True,
            sort=False,
        )
        .sort_values(
            [
                "marker",
                "threshold_group",
                "taxonomy_id",
                "rank",
            ]
        )
        .reset_index(drop=True)
    )


# ============================================================
# OUTPUT VALIDATION
# ============================================================

def validate_synthesis_outputs(
    tables: dict[str, dict[str, pd.DataFrame]],
    threshold_effects: pd.DataFrame,
    rank_effects: pd.DataFrame,
    asv_comparisons: pd.DataFrame,
    assignment_changes: pd.DataFrame,
    validation: Validation,
) -> None:

    expected_effect_configs = set(EXPECTED_TREATMENT_CONFIGS)

    # --------------------------------------------------------
    # Threshold effects: all seven treatments, no baseline
    # --------------------------------------------------------

    for marker in EXPECTED_MARKERS:

        observed = set(
            threshold_effects.loc[
                threshold_effects["marker"] == marker,
                "taxonomy_id",
            ].astype(str)
        )

        validation.add(
            f"{marker}_threshold_effect_configuration_coverage",
            observed == expected_effect_configs,
            sorted(observed),
            sorted(expected_effect_configs),
        )

        identity_observed = set(
            threshold_effects.loc[
                (threshold_effects["marker"] == marker)
                & (
                    threshold_effects["threshold_group"]
                    == "min_identity"
                ),
                "taxonomy_id",
            ].astype(str)
        )

        coverage_observed = set(
            threshold_effects.loc[
                (threshold_effects["marker"] == marker)
                & (
                    threshold_effects["threshold_group"]
                    == "min_query_coverage"
                ),
                "taxonomy_id",
            ].astype(str)
        )

        validation.add(
            f"{marker}_identity_effect_configurations",
            identity_observed == set(IDENTITY_CONFIGS),
            sorted(identity_observed),
            sorted(IDENTITY_CONFIGS),
        )

        validation.add(
            f"{marker}_coverage_effect_configurations",
            coverage_observed == set(COVERAGE_CONFIGS),
            sorted(coverage_observed),
            sorted(COVERAGE_CONFIGS),
        )

    validation.add(
        "threshold_effects_exclude_baseline",
        BASELINE_ID not in set(
            threshold_effects["taxonomy_id"].astype(str)
        ),
        BASELINE_ID in set(
            threshold_effects["taxonomy_id"].astype(str)
        ),
        False,
    )

    # --------------------------------------------------------
    # Rank effects: all treatment/rank pairs
    # --------------------------------------------------------

    expected_rank_records = (
        len(EXPECTED_MARKERS)
        * len(EXPECTED_TREATMENT_CONFIGS)
        * len(RANKS)
        * len(RANK_SUMMARY_METRICS)
    )

    validation.add(
        "rank_effect_expected_record_count",
        len(rank_effects) == expected_rank_records,
        len(rank_effects),
        expected_rank_records,
    )

    if not rank_effects.empty:

        unmatched = (
            rank_effects["baseline_pair_status"]
            .astype(str)
            .ne("both")
            .sum()
        )

        validation.add(
            "rank_effect_baseline_pair_completeness",
            unmatched == 0,
            int(unmatched),
            0,
        )

    # --------------------------------------------------------
    # ASV comparison completeness
    # --------------------------------------------------------

    validation.add(
        "ASV_comparisons_exclude_baseline",
        BASELINE_ID not in set(
            asv_comparisons["taxonomy_id"].astype(str)
        ),
        BASELINE_ID in set(
            asv_comparisons["taxonomy_id"].astype(str)
        ),
        False,
    )

    validation.add(
        "ASV_comparisons_reference_baseline",
        set(asv_comparisons["baseline_id"].astype(str))
        == {BASELINE_ID},
        sorted(set(asv_comparisons["baseline_id"].astype(str))),
        [BASELINE_ID],
    )

    # --------------------------------------------------------
    # Assignment changes are a subset of full ASV comparisons
    # --------------------------------------------------------

    comparison_keys = set(
        zip(
            asv_comparisons["marker"].astype(str),
            asv_comparisons["ASV"].astype(str),
            asv_comparisons["taxonomy_id"].astype(str),
        )
    )

    change_keys = set(
        zip(
            assignment_changes["marker"].astype(str),
            assignment_changes["ASV"].astype(str),
            assignment_changes["taxonomy_id"].astype(str),
        )
    )

    unmatched = change_keys - comparison_keys

    validation.add(
        "assignment_changes_are_ASV_comparison_subset",
        len(unmatched) == 0,
        len(unmatched),
        0,
    )

    # --------------------------------------------------------
    # No duplicate ASV/configuration records
    # --------------------------------------------------------

    validation.add(
        "ASV_comparison_unique_records",
        not asv_comparisons.duplicated(
            ["marker", "ASV", "taxonomy_id"]
        ).any(),
        int(
            asv_comparisons.duplicated(
                ["marker", "ASV", "taxonomy_id"]
            ).sum()
        ),
        0,
    )

    validation.add(
        "assignment_change_unique_records",
        not assignment_changes.duplicated(
            ["marker", "ASV", "taxonomy_id"]
        ).any(),
        int(
            assignment_changes.duplicated(
                ["marker", "ASV", "taxonomy_id"]
            ).sum()
        ),
        0,
    )


# ============================================================
# COMMAND-LINE ARGUMENTS
# ============================================================

def parse_args() -> argparse.Namespace:

    parser = argparse.ArgumentParser(
        description=(
            "Synthesize independent taxonomy threshold effects "
            "for min_identity and min_query_coverage."
        )
    )

    parser.add_argument(
        "--experiments",
        required=True,
        type=Path,
        help="OFAT Experiment design YAML file (experiments.yml).",
    )

    parser.add_argument(
        "--registry",
        required=True,
        type=Path,
        help="Experiment registry TSV.",
    )

    parser.add_argument(
        "--evaluation-dir",
        required=True,
        type=Path,
        help="Taxonomy evaluation root directory.",
    )

    parser.add_argument(
        "--outdir",
        required=True,
        type=Path,
        help="Taxonomy synthesis output directory.",
    )

    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Enable verbose logging.",
    )

    return parser.parse_args()


# ============================================================
# MAIN
# ============================================================

def main() -> int:

    args = parse_args()

    configure_logging(args.verbose)
    load_experiment_design(
        args.experiments
    )

    logging.info("=" * 65)
    logging.info("TAXONOMY THRESHOLD SYNTHESIS")
    logging.info("=" * 65)
    logging.info("Experiment design: %s", args.experiments)

    logging.info("Registry: %s", args.registry)
    logging.info("Evaluation directory: %s", args.evaluation_dir)
    logging.info("Output directory: %s", args.outdir)

    args.outdir.mkdir(
        parents=True,
        exist_ok=True,
    )

    summaries_dir = args.outdir / "summaries"
    summaries_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    validation = Validation()

    try:

        # ----------------------------------------------------
        # 1. Registry
        # ----------------------------------------------------

        taxonomy_registry = load_registry(
            args.registry,
            validation,
        )

        configuration_metadata = (
            build_configuration_metadata(
                taxonomy_registry
            )
        )

        # ----------------------------------------------------
        # 2. Evaluation inputs
        # ----------------------------------------------------

        tables = load_evaluation_tables(
            args.evaluation_dir,
            validation,
        )

        validate_evaluation_tables(
            tables,
            taxonomy_registry,
            validation,
        )

        # ----------------------------------------------------
        # 3. Integrated direct metrics
        # ----------------------------------------------------

        integrated_metrics = build_integrated_metrics(
            tables
        )

        # ----------------------------------------------------
        # 4. Independent threshold effects
        # ----------------------------------------------------

        threshold_effects = build_threshold_effects(
            tables
        )

        rank_threshold_effects = (
            build_rank_threshold_effects(
                tables
            )
        )

        # ----------------------------------------------------
        # 5. ASV-level comparisons
        # ----------------------------------------------------

        asv_comparisons = build_asv_comparisons(
            tables
        )

        assignment_changes = build_assignment_changes(
            tables
        )

        assignment_change_summary = (
            build_assignment_change_summary(
                assignment_changes
            )
        )

        rank_change_summary = (
            build_rank_change_summary(
                assignment_changes
            )
        )

        # ----------------------------------------------------
        # 6. Summaries
        # ----------------------------------------------------

        marker_summary = build_marker_summary(
            tables
        )

        taxonomy_parameter_summary = (
            build_taxonomy_parameter_summary(
                tables
            )
        )

        rank_summary = build_rank_summary(
            tables
        )

        # ----------------------------------------------------
        # 7. Cross-output validation
        # ----------------------------------------------------

        validate_synthesis_outputs(
            tables,
            threshold_effects,
            rank_threshold_effects,
            asv_comparisons,
            assignment_changes,
            validation,
        )

        # ----------------------------------------------------
        # 8. Write main outputs
        # ----------------------------------------------------

        outputs = {
            "configuration_metadata.tsv": configuration_metadata,
            "integrated_metrics.tsv": integrated_metrics,
            "threshold_effects.tsv": threshold_effects,
            "rank_threshold_effects.tsv": rank_threshold_effects,
            "asv_taxonomy_comparisons.tsv": asv_comparisons,
            "assignment_changes.tsv": assignment_changes,
            "assignment_change_summary.tsv": assignment_change_summary,
            "rank_change_summary.tsv": rank_change_summary,
        }

        for filename, frame in outputs.items():

            write_tsv(
                frame,
                args.outdir / filename,
            )

        # ----------------------------------------------------
        # 9. Write summaries
        # ----------------------------------------------------

        summary_outputs = {
            "marker_summary.tsv": marker_summary,
            "taxonomy_parameter_summary.tsv": taxonomy_parameter_summary,
            "rank_summary.tsv": rank_summary,
        }

        for filename, frame in summary_outputs.items():

            write_tsv(
                frame,
                summaries_dir / filename,
            )

        # ----------------------------------------------------
        # 10. Write validation last
        # ----------------------------------------------------

        validation_frame = validation.dataframe()

        write_tsv(
            validation_frame,
            args.outdir / "synthesis_validation.tsv",
        )

        passed = int(
            validation_frame["status"].eq("PASS").sum()
        )

        failed = int(
            validation_frame["status"].eq("FAIL").sum()
        )

        logging.info("=" * 65)
        logging.info("TAXONOMY SYNTHESIS COMPLETE")
        logging.info("Validation checks passed: %s", passed)
        logging.info("Validation checks failed: %s", failed)
        logging.info("Configurations: %s", len(EXPECTED_TAXONOMY_CONFIGS))
        logging.info("Identity treatments: %s", len(IDENTITY_CONFIGS))
        logging.info("Coverage treatments: %s", len(COVERAGE_CONFIGS))
        logging.info("=" * 65)

        if validation.has_failures():

            logging.error(
                "Synthesis outputs were written, but validation "
                "contains failures. Review synthesis_validation.tsv."
            )

            return 1

        return 0

    except Exception:

        logging.exception(
            "Taxonomy threshold synthesis failed."
        )

        return 1


if __name__ == "__main__":
    sys.exit(main())
