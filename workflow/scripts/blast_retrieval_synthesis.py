
#!/usr/bin/env python3
"""
BLAST retrieval sensitivity synthesis
=====================================

Integrates existing BLAST retrieval evaluation outputs across markers
and retrieval-depth configurations.

This script does not:
    - rerun BLAST searches;
    - recalculate upstream BLAST alignments;
    - modify evaluation outputs;
    - infer taxonomic assignments;
    - treat retrieval-cap saturation as retrieval completeness;
    - assume the union of observed query-subject pairs is the complete
      reference universe.

Scientific distinctions maintained in the outputs
--------------------------------------------------
1. Retrieval-depth effects on unique reference subject accessions:
   Summarized from retrieval_summary.tsv. A subject accession is counted
   once per marker/configuration, even if it occurs for multiple ASVs.

2. Per-ASV changes in unique subjects retrieved:
   Summarized from asv_retrieval_comparison.tsv and cross-checked against
   the query-subject pair records. Baseline and previous-depth changes
   are reported separately.

3. First recovery of individual query-subject pairs:
   Summarized from reference_recovery.tsv. Each qseqid/sseqid pair is
   counted once in the observed union and assigned its first retrieval
   configuration. These are pair records, not unique database accessions.

4. Stability of best-scoring subject sets:
   Summarized from best_hit_stability.tsv. Set identity means that the
   same subject accession(s) tie for the maximum bit score. It does not
   establish taxonomic assignment stability.

5. Retrieval-cap saturation versus actual completeness:
   Cap saturation is reported using the upstream at_retrieval_cap and
   proportion_of_cap_recovered fields. Actual reference-database
   completeness is not estimable from these evaluation outputs because
   they do not define an independently complete reference universe.

Important distinction for newly recovered pairs
------------------------------------------------
newly_recovered_query_subject_pairs is an incremental first-recovery
count. Each query-subject pair is assigned to exactly one first-recovery
configuration.

It is therefore retained in:
    - reference_recovery_summary.tsv;
    - first_pair_recovery_summary.tsv;
    - integrated_metrics.tsv.

It is deliberately excluded from baseline-relative
retrieval_depth_effects.tsv. Comparing an incremental first-recovery
count against the baseline incremental count would not measure a
cumulative retrieval-depth effect.

Expected evaluation structure
-----------------------------

    evaluation_dir/
        COI/
            retrieval_summary.tsv
            asv_retrieval_comparison.tsv
            reference_recovery.tsv
            best_hit_stability.tsv
        ND1/
            ...

Outputs
-------

    configuration_metadata.tsv
    retrieval_summary_integrated.tsv
    integrated_metrics.tsv
    baseline_effects.tsv
    retrieval_depth_effects.tsv
    asv_retrieval_effects.tsv
    reference_recovery_long.tsv
    reference_recovery_summary.tsv
    first_pair_recovery_summary.tsv
    best_hit_stability_diagnostics.tsv
    best_hit_stability_summary.tsv
    retrieval_completeness_assessment.tsv
    synthesis_validation.tsv
    summaries/
        marker_summary.tsv
        retrieval_depth_summary.tsv
        best_hit_stability_summary.tsv

Important interpretation
-------------------------
The reference_recovery table represents the union of query-subject pairs
observed across the tested retrieval configurations. The deepest
configuration necessarily contains the full observed union in the
provided evaluation outputs. This is not evidence that the complete
underlying reference database was retrieved.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd


# ============================================================
# CONSTANTS
# ============================================================

EXPECTED_MARKERS = ["COI", "ND1"]

EXPECTED_TABLES = [
    "retrieval_summary.tsv",
    "asv_retrieval_comparison.tsv",
    "reference_recovery.tsv",
    "best_hit_stability.tsv",
]

EXPECTED_RETRIEVAL_IDS = [
    "baseline",
    "max_targets_1000",
    "max_targets_5000",
]

RETRIEVAL_DEPTHS = {
    "baseline": 500,
    "max_targets_1000": 1000,
    "max_targets_5000": 5000,
}

BASELINE_ID = "baseline"

# Aggregate retrieval outcomes.
RETRIEVAL_OUTCOME_METRICS = [
    "alignment_rows",
    "query_subject_pairs",
    "unique_reference_sequences",
    "asvs_at_retrieval_cap",
    "proportion_asvs_at_cap",
    "min_hits_per_asv",
    "median_hits_per_asv",
    "max_hits_per_asv",
]

# Cumulative query-subject pair outcomes.
# These are valid baseline-relative retrieval outcomes.
REFERENCE_OUTCOME_METRICS = [
    "recovered_query_subject_pairs",
    "recovered_unique_subject_accessions",
    "asvs_with_recovered_references",
    "proportion_asvs_with_recovered_references",
    "mean_reference_pairs_per_asv",
]

# Incremental first-recovery outcome.
# Retained in integrated/reference/first-recovery outputs, but
# intentionally excluded from baseline-relative depth effects.
FIRST_RECOVERY_METRICS = [
    "newly_recovered_query_subject_pairs",
]

REFERENCE_METRICS = [
    "present",
    "bitscore",
    "pident",
    "qcovs",
    "evalue",
]

REFERENCE_BOOLEAN_COLUMNS = [
    f"present_{retrieval_id}"
    for retrieval_id in EXPECTED_RETRIEVAL_IDS
]

REFERENCE_ALIGNMENT_COLUMNS = [
    f"{metric}_{retrieval_id}"
    for retrieval_id in EXPECTED_RETRIEVAL_IDS
    for metric in ["bitscore", "pident", "qcovs", "evalue"]
]

EXPECTED_BEST_HIT_PAIRS = {
    ("baseline", "max_targets_1000"),
    ("max_targets_1000", "max_targets_5000"),
    ("baseline", "max_targets_5000"),
}


# ============================================================
# GENERAL HELPERS
# ============================================================

def log(message: str, verbose: bool = True) -> None:
    if verbose:
        print(message, flush=True)


def read_tsv_compatible(path: Path) -> pd.DataFrame:
    """Read a TSV with compatibility across pandas versions."""
    if not path.exists():
        raise FileNotFoundError(f"Required input not found: {path}")

    try:
        return pd.read_csv(
            path,
            sep="\t",
            dtype_backend="numpy_nullable",
        )
    except TypeError:
        return pd.read_csv(path, sep="\t")


def write_tsv(frame: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(
        path,
        sep="\t",
        index=False,
        na_rep="",
    )


def parse_bool(value):
    if pd.isna(value):
        return pd.NA

    if isinstance(value, bool):
        return value

    text = str(value).strip().lower()

    if text in {"true", "1", "yes", "y"}:
        return True

    if text in {"false", "0", "no", "n"}:
        return False

    return pd.NA


def coerce_boolean_columns(
    frame: pd.DataFrame,
    columns: list[str],
) -> pd.DataFrame:
    for column in columns:
        if column in frame.columns:
            frame[column] = (
                frame[column]
                .map(parse_bool)
                .astype("boolean")
            )

    return frame


def require_columns(
    frame: pd.DataFrame,
    required: list[str],
    label: str,
) -> None:
    missing = sorted(set(required) - set(frame.columns))

    if missing:
        raise ValueError(
            f"{label} is missing required columns: {missing}"
        )


def safe_divide(numerator, denominator):
    if pd.isna(denominator) or denominator == 0:
        return float("nan")

    return numerator / denominator


def relative_change(baseline, treatment):
    """
    Percentage change relative to the absolute baseline.

    A zero baseline produces an undefined relative change. It is not
    replaced with zero.
    """
    if pd.isna(baseline) or pd.isna(treatment):
        return float("nan")

    if baseline == 0:
        return float("nan")

    return ((treatment - baseline) / abs(baseline)) * 100.0


def numeric_series(frame: pd.DataFrame, column: str) -> pd.Series:
    return pd.to_numeric(frame[column], errors="coerce")


def bool_count_true(series: pd.Series) -> int:
    return int(series.fillna(False).sum())


def check_record(name: str, passed: bool, details) -> dict:
    return {
        "check": name,
        "status": "PASS" if bool(passed) else "FAIL",
        "details": str(details),
    }


# ============================================================
# REGISTRY
# ============================================================

def load_registry(path: Path) -> pd.DataFrame:
    registry = read_tsv_compatible(path)

    required = [
        "stage",
        "experiment_id",
        "experiment_type",
        "baseline_id",
        "parameter",
        "value",
        "is_baseline",
        "description",
        "parameters_json",
    ]

    require_columns(registry, required, "Experiment registry")

    registry = registry.loc[
        registry["stage"].astype(str) == "blast_retrieval"
    ].copy()

    if registry.empty:
        raise ValueError(
            "No blast_retrieval records found in experiment registry."
        )

    registry["is_baseline"] = (
        registry["is_baseline"]
        .map(parse_bool)
        .astype("boolean")
    )

    if registry["experiment_id"].duplicated().any():
        duplicates = registry.loc[
            registry["experiment_id"].duplicated(keep=False),
            "experiment_id",
        ].tolist()

        raise ValueError(
            f"Duplicate BLAST experiment IDs: {duplicates}"
        )

    return registry


def validate_registry(registry: pd.DataFrame) -> list[dict]:
    checks = []

    ids = set(registry["experiment_id"].astype(str))
    expected = set(EXPECTED_RETRIEVAL_IDS)

    checks.append(check_record(
        "expected_retrieval_configurations",
        ids == expected,
        f"Observed={sorted(ids)}; expected={sorted(expected)}",
    ))

    baseline_rows = registry.loc[
        registry["is_baseline"].fillna(False)
    ]

    checks.append(check_record(
        "exactly_one_registered_baseline",
        (
            len(baseline_rows) == 1
            and str(baseline_rows.iloc[0]["experiment_id"]) == BASELINE_ID
        ),
        f"Baseline records={len(baseline_rows)}",
    ))

    baseline_ids = set(
        registry["baseline_id"].dropna().astype(str)
    )

    checks.append(check_record(
        "consistent_baseline_id",
        baseline_ids == {BASELINE_ID},
        f"Observed baseline IDs={sorted(baseline_ids)}",
    ))

    for _, row in registry.iterrows():
        experiment_id = str(row["experiment_id"])

        try:
            parameters = json.loads(row["parameters_json"])
            valid_json = isinstance(parameters, dict)
        except (TypeError, ValueError):
            valid_json = False
            parameters = {}

        checks.append(check_record(
            f"valid_parameters_json:{experiment_id}",
            valid_json,
            f"Parameters={parameters}",
        ))

        expected_depth = RETRIEVAL_DEPTHS.get(experiment_id)

        checks.append(check_record(
            f"retrieval_parameter:{experiment_id}",
            (
                expected_depth is not None
                and parameters.get("max_target_seqs") == expected_depth
            ),
            (
                f"Observed max_target_seqs="
                f"{parameters.get('max_target_seqs')}; "
                f"expected={expected_depth}"
            ),
        ))

    return checks


def build_configuration_metadata(
    registry: pd.DataFrame,
) -> pd.DataFrame:
    frame = registry.copy().rename(columns={
        "experiment_id": "retrieval_id",
    })

    def get_depth(value):
        try:
            return json.loads(value).get("max_target_seqs")
        except (TypeError, ValueError):
            return pd.NA

    frame["max_target_seqs"] = frame[
        "parameters_json"
    ].map(get_depth)

    columns = [
        "retrieval_id",
        "experiment_type",
        "baseline_id",
        "parameter",
        "value",
        "is_baseline",
        "description",
        "max_target_seqs",
        "parameters_json",
        "source_section",
    ]

    available = [column for column in columns if column in frame.columns]

    return (
        frame[available]
        .sort_values("max_target_seqs")
        .reset_index(drop=True)
    )


# ============================================================
# INPUT LOADING
# ============================================================

def load_marker_tables(
    evaluation_dir: Path,
    marker: str,
) -> dict[str, pd.DataFrame]:
    marker_dir = evaluation_dir / marker

    if not marker_dir.is_dir():
        raise FileNotFoundError(
            f"Missing marker evaluation directory: {marker_dir}"
        )

    tables = {}

    for filename in EXPECTED_TABLES:
        path = marker_dir / filename
        key = filename.removesuffix(".tsv")
        tables[key] = read_tsv_compatible(path)

    return tables


def validate_table_marker(
    frame: pd.DataFrame,
    marker: str,
) -> bool:
    if "marker" not in frame.columns:
        return False

    observed = set(frame["marker"].dropna().astype(str))
    return observed == {marker}


# ============================================================
# RETRIEVAL SUMMARY
# ============================================================

def integrate_retrieval_summary(
    tables: dict[str, pd.DataFrame],
    marker: str,
) -> pd.DataFrame:
    frame = tables["retrieval_summary"].copy()

    require_columns(
        frame,
        [
            "marker",
            "retrieval_id",
            "max_target_seqs",
            "query_asvs",
            "alignment_rows",
            "query_subject_pairs",
            "unique_reference_sequences",
            "asvs_at_retrieval_cap",
            "proportion_asvs_at_cap",
            "min_hits_per_asv",
            "median_hits_per_asv",
            "max_hits_per_asv",
        ],
        f"{marker}/retrieval_summary.tsv",
    )

    frame["marker"] = marker

    return frame


# ============================================================
# ASV-LEVEL RETRIEVAL COMPARISONS
# ============================================================

def integrate_asv_retrieval(
    tables: dict[str, pd.DataFrame],
    marker: str,
) -> pd.DataFrame:
    frame = tables["asv_retrieval_comparison"].copy()

    require_columns(
        frame,
        [
            "marker",
            "qseqid",
            "retrieval_id",
            "max_target_seqs",
            "unique_subjects_retrieved",
            "proportion_of_cap_recovered",
            "at_retrieval_cap",
        ],
        f"{marker}/asv_retrieval_comparison.tsv",
    )

    frame["marker"] = marker
    frame = coerce_boolean_columns(frame, ["at_retrieval_cap"])

    frame["unique_subjects_retrieved"] = pd.to_numeric(
        frame["unique_subjects_retrieved"],
        errors="coerce",
    )

    frame["proportion_of_cap_recovered"] = pd.to_numeric(
        frame["proportion_of_cap_recovered"],
        errors="coerce",
    )

    frame["proportion_of_retrieval_cap_filled"] = (
        frame["proportion_of_cap_recovered"]
    )

    return frame


def calculate_asv_retrieval_effects(
    asv_data: pd.DataFrame,
    reference_long: pd.DataFrame,
) -> pd.DataFrame:
    """
    Calculate per-ASV changes in unique subjects retrieved.

    Reports:
      - difference from baseline;
      - difference from the immediately preceding retrieval depth;
      - query-subject pairs added and lost relative to that preceding
        depth, based on the reference-recovery presence matrix;
      - retrieval-cap filling and saturation status.

    Pair additions/losses are derived from the actual pair-presence
    records. They are not inferred from the upstream count-only
    new_subjects_vs_previous_depth field.
    """
    if asv_data.empty:
        return pd.DataFrame()

    keys = ["marker", "qseqid", "retrieval_id"]

    if asv_data.duplicated(keys).any():
        raise ValueError(
            "Duplicate marker/qseqid/retrieval_id records in "
            "ASV retrieval comparison data."
        )

    pair_sets = {}

    if not reference_long.empty:
        recovered = reference_long.loc[
            reference_long["present"].fillna(False)
        ]

        for (marker, qseqid, retrieval_id), group in recovered.groupby(
            ["marker", "qseqid", "retrieval_id"],
            dropna=False,
        ):
            pair_sets[(marker, qseqid, retrieval_id)] = set(
                group["sseqid"].dropna().astype(str)
            )

    records = []

    for marker, marker_data in asv_data.groupby("marker"):
        marker_data = marker_data.copy()

        by_asv = {
            qseqid: group.set_index("retrieval_id", drop=False)
            for qseqid, group in marker_data.groupby("qseqid")
        }

        for qseqid, asv_configs in by_asv.items():
            if BASELINE_ID not in asv_configs.index:
                continue

            baseline_row = asv_configs.loc[BASELINE_ID]
            baseline_count = baseline_row["unique_subjects_retrieved"]
            baseline_set = pair_sets.get(
                (marker, qseqid, BASELINE_ID),
                set(),
            )

            for retrieval_id in EXPECTED_RETRIEVAL_IDS:
                if retrieval_id == BASELINE_ID:
                    continue

                if retrieval_id not in asv_configs.index:
                    continue

                current = asv_configs.loc[retrieval_id]
                current_set = pair_sets.get(
                    (marker, qseqid, retrieval_id),
                    set(),
                )

                current_count = current["unique_subjects_retrieved"]

                previous_id = (
                    "baseline"
                    if retrieval_id == "max_targets_1000"
                    else "max_targets_1000"
                )

                previous_row = (
                    asv_configs.loc[previous_id]
                    if previous_id in asv_configs.index
                    else None
                )

                previous_count = (
                    previous_row["unique_subjects_retrieved"]
                    if previous_row is not None
                    else float("nan")
                )

                previous_set = pair_sets.get(
                    (marker, qseqid, previous_id),
                    set(),
                )

                added = current_set - previous_set
                lost = previous_set - current_set

                baseline_added = current_set - baseline_set
                baseline_lost = baseline_set - current_set

                records.append({
                    "marker": marker,
                    "qseqid": qseqid,
                    "retrieval_id": retrieval_id,
                    "max_target_seqs": current["max_target_seqs"],

                    "unique_subjects_retrieved": current_count,
                    "baseline_unique_subjects_retrieved": baseline_count,
                    "unique_subjects_difference_vs_baseline": (
                        current_count - baseline_count
                        if pd.notna(current_count)
                        and pd.notna(baseline_count)
                        else float("nan")
                    ),

                    "previous_retrieval_id": previous_id,
                    "previous_unique_subjects_retrieved": previous_count,
                    "unique_subjects_difference_vs_previous_depth": (
                        current_count - previous_count
                        if pd.notna(current_count)
                        and pd.notna(previous_count)
                        else float("nan")
                    ),

                    "query_subject_pairs_added_vs_previous_depth":
                        len(added),
                    "query_subject_pairs_lost_vs_previous_depth":
                        len(lost),
                    "net_query_subject_pair_change_vs_previous_depth":
                        len(added) - len(lost),
                    "query_subject_pair_sets_identical_to_previous_depth":
                        current_set == previous_set,

                    "query_subject_pairs_added_vs_baseline":
                        len(baseline_added),
                    "query_subject_pairs_lost_vs_baseline":
                        len(baseline_lost),

                    "proportion_of_retrieval_cap_filled":
                        current["proportion_of_retrieval_cap_filled"],
                    "at_retrieval_cap":
                        current["at_retrieval_cap"],

                    "upstream_new_subjects_vs_previous_depth":
                        current.get("new_subjects_vs_previous_depth"),
                })

    return pd.DataFrame(records)


# ============================================================
# REFERENCE RECOVERY: QUERY-SUBJECT PAIRS
# ============================================================

def reshape_reference_recovery(
    tables: dict[str, pd.DataFrame],
    marker: str,
) -> pd.DataFrame:
    """Convert the upstream wide table to one row per pair/configuration."""
    wide = tables["reference_recovery"].copy()

    required = [
        "marker",
        "qseqid",
        "sseqid",
        "stitle",
        "first_retrieval_id",
        "first_max_target_seqs",
        "retrieval_ids_present",
        "number_of_retrieval_configurations_present",
        *REFERENCE_BOOLEAN_COLUMNS,
        *REFERENCE_ALIGNMENT_COLUMNS,
    ]

    require_columns(
        wide,
        required,
        f"{marker}/reference_recovery.tsv",
    )

    if wide.duplicated(["qseqid", "sseqid"]).any():
        raise ValueError(
            f"{marker}: duplicate qseqid/sseqid pairs in "
            "reference_recovery.tsv"
        )

    wide["marker"] = marker
    wide = coerce_boolean_columns(wide, REFERENCE_BOOLEAN_COLUMNS)

    records = []

    for retrieval_id in EXPECTED_RETRIEVAL_IDS:
        record = wide[
            [
                "marker",
                "qseqid",
                "sseqid",
                "stitle",
                "first_retrieval_id",
                "first_max_target_seqs",
                "retrieval_ids_present",
                "number_of_retrieval_configurations_present",
            ]
        ].copy()

        record["retrieval_id"] = retrieval_id
        record["max_target_seqs"] = RETRIEVAL_DEPTHS[retrieval_id]
        record["present"] = wide[f"present_{retrieval_id}"].values

        for metric in ["bitscore", "pident", "qcovs", "evalue"]:
            record[metric] = wide[f"{metric}_{retrieval_id}"].values

        records.append(record)

    long = pd.concat(records, ignore_index=True)

    for column in [
        "bitscore",
        "pident",
        "qcovs",
        "evalue",
        "max_target_seqs",
        "first_max_target_seqs",
        "number_of_retrieval_configurations_present",
    ]:
        long[column] = pd.to_numeric(long[column], errors="coerce")

    long["present"] = (
        long["present"]
        .map(parse_bool)
        .astype("boolean")
    )

    long["first_recovery_at_this_depth"] = (
        long["first_retrieval_id"] == long["retrieval_id"]
    )

    return long


def summarize_reference_recovery(
    reference_long: pd.DataFrame,
) -> pd.DataFrame:
    """
    Summarize pair recovery by configuration.

    `recovered_query_subject_pairs` counts qseqid/sseqid pairs.
    `recovered_unique_subject_accessions` counts distinct sseqid values
    among those pairs.

    `newly_recovered_query_subject_pairs` is an incremental first-
    recovery count, not a cumulative retrieval outcome.
    """
    if reference_long.empty:
        return pd.DataFrame()

    records = []

    for (marker, retrieval_id), group in reference_long.groupby(
        ["marker", "retrieval_id"],
        dropna=False,
    ):
        present = group["present"]

        if present.isna().any():
            recovered = group.loc[present.eq(True)]
        else:
            recovered = group.loc[present]

        observed_union_pairs = group[
            ["qseqid", "sseqid"]
        ].drop_duplicates().shape[0]

        recovered_pairs = recovered[
            ["qseqid", "sseqid"]
        ].drop_duplicates().shape[0]

        query_asvs = group["qseqid"].nunique()
        recovered_asvs = recovered["qseqid"].nunique()

        records.append({
            "marker": marker,
            "retrieval_id": retrieval_id,
            "max_target_seqs": RETRIEVAL_DEPTHS[retrieval_id],

            "observed_union_query_subject_pairs":
                observed_union_pairs,
            "recovered_query_subject_pairs":
                recovered_pairs,
            "proportion_of_observed_union_pairs_recovered":
                safe_divide(recovered_pairs, observed_union_pairs),

            "recovered_unique_subject_accessions":
                recovered["sseqid"].nunique(),
            "asvs_with_recovered_references":
                recovered_asvs,
            "query_asvs":
                query_asvs,
            "proportion_asvs_with_recovered_references":
                safe_divide(recovered_asvs, query_asvs),
            "mean_reference_pairs_per_asv":
                safe_divide(recovered_pairs, query_asvs),

            "newly_recovered_query_subject_pairs":
                int(
                    group.loc[
                        group["first_recovery_at_this_depth"],
                        ["qseqid", "sseqid"],
                    ].drop_duplicates().shape[0]
                ),

            "retrieval_completeness_assessable":
                False,
            "retrieval_completeness_status":
                "not_assessable_reference_universe_not_defined",
        })

    return pd.DataFrame(records)


def build_first_pair_recovery_summary(
    reference_long: pd.DataFrame,
) -> pd.DataFrame:
    """Count pairs by the first configuration at which each was observed."""
    if reference_long.empty:
        return pd.DataFrame()

    unique_pairs = reference_long[
        [
            "marker",
            "qseqid",
            "sseqid",
            "first_retrieval_id",
            "first_max_target_seqs",
            "number_of_retrieval_configurations_present",
        ]
    ].drop_duplicates(["marker", "qseqid", "sseqid"])

    records = []

    for marker in EXPECTED_MARKERS:
        marker_pairs = unique_pairs.loc[
            unique_pairs["marker"] == marker
        ]

        total_pairs = len(marker_pairs)

        for retrieval_id in EXPECTED_RETRIEVAL_IDS:
            first_pairs = marker_pairs.loc[
                marker_pairs["first_retrieval_id"] == retrieval_id
            ]

            records.append({
                "marker": marker,
                "first_retrieval_id": retrieval_id,
                "first_max_target_seqs": RETRIEVAL_DEPTHS[retrieval_id],
                "new_query_subject_pairs_first_recovered":
                    len(first_pairs),
                "proportion_of_observed_union_pairs_first_recovered":
                    safe_divide(len(first_pairs), total_pairs),
                "cumulative_observed_union_pairs_recovered":
                    int(
                        marker_pairs[
                            marker_pairs["first_retrieval_id"].isin(
                                EXPECTED_RETRIEVAL_IDS[
                                    :EXPECTED_RETRIEVAL_IDS.index(
                                        retrieval_id
                                    ) + 1
                                ]
                            )
                        ].shape[0]
                    ),
                "total_pairs_in_observed_union": total_pairs,
            })

    return pd.DataFrame(records)


# ============================================================
# BEST-HIT STABILITY
# ============================================================

def integrate_best_hit_stability(
    tables: dict[str, pd.DataFrame],
    marker: str,
) -> pd.DataFrame:
    frame = tables["best_hit_stability"].copy()

    require_columns(
        frame,
        [
            "marker",
            "qseqid",
            "comparison_type",
            "retrieval_id_from",
            "retrieval_id_to",
            "best_subject_count_from",
            "best_subject_count_to",
            "best_subject_set_identical",
            "maximum_bitscore_from",
            "maximum_bitscore_to",
            "maximum_bitscore_change",
        ],
        f"{marker}/best_hit_stability.tsv",
    )

    frame["marker"] = marker
    frame = coerce_boolean_columns(
        frame,
        ["best_subject_set_identical"],
    )

    return frame


def summarize_best_hit_stability(
    stability: pd.DataFrame,
) -> pd.DataFrame:
    if stability.empty:
        return pd.DataFrame()

    records = []

    grouping = [
        "marker",
        "comparison_type",
        "retrieval_id_from",
        "retrieval_id_to",
    ]

    for keys, group in stability.groupby(grouping, dropna=False):
        marker, comparison_type, retrieval_from, retrieval_to = keys

        identical = group["best_subject_set_identical"].dropna()

        bitscore_change = pd.to_numeric(
            group["maximum_bitscore_change"],
            errors="coerce",
        )

        records.append({
            "marker": marker,
            "comparison_type": comparison_type,
            "retrieval_id_from": retrieval_from,
            "retrieval_id_to": retrieval_to,
            "asvs_compared": len(group),
            "asvs_with_nonmissing_set_comparison": len(identical),
            "asvs_with_identical_best_subject_sets":
                int(identical.sum()),
            "asvs_with_changed_best_subject_sets":
                int((~identical).sum()),
            "proportion_identical_best_subject_sets":
                safe_divide(int(identical.sum()), len(identical)),
            "mean_maximum_bitscore_change":
                bitscore_change.mean(),
            "median_maximum_bitscore_change":
                bitscore_change.median(),
            "minimum_maximum_bitscore_change":
                bitscore_change.min(),
            "maximum_maximum_bitscore_change":
                bitscore_change.max(),
        })

    return pd.DataFrame(records)


# ============================================================
# RETRIEVAL-DEPTH EFFECTS
# ============================================================

def build_retrieval_depth_effects(
    retrieval_summary: pd.DataFrame,
    reference_summary: pd.DataFrame,
) -> pd.DataFrame:
    """
    Report baseline-relative changes for cumulative retrieval outcomes.

    Incremental first-recovery counts are deliberately excluded:
    newly_recovered_query_subject_pairs describes the number of pairs
    first observed at a particular depth, not the cumulative number
    recovered at that depth.

    It remains available in reference_summary and integrated_metrics.
    """
    records = []

    sources = [
        (
            "retrieval_summary",
            retrieval_summary,
            RETRIEVAL_OUTCOME_METRICS,
        ),
        (
            "reference_recovery_summary",
            reference_summary,
            REFERENCE_OUTCOME_METRICS,
        ),
    ]

    for source_name, frame, metrics in sources:
        if frame.empty:
            continue

        for marker, marker_data in frame.groupby("marker"):
            baseline_rows = marker_data.loc[
                marker_data["retrieval_id"] == BASELINE_ID
            ]

            if len(baseline_rows) != 1:
                continue

            baseline = baseline_rows.iloc[0]

            for _, treatment in marker_data.loc[
                marker_data["retrieval_id"] != BASELINE_ID
            ].iterrows():
                for metric in metrics:
                    if metric not in frame.columns:
                        continue

                    baseline_value = pd.to_numeric(
                        pd.Series([baseline[metric]]),
                        errors="coerce",
                    ).iloc[0]

                    treatment_value = pd.to_numeric(
                        pd.Series([treatment[metric]]),
                        errors="coerce",
                    ).iloc[0]

                    if (
                        pd.isna(baseline_value)
                        or pd.isna(treatment_value)
                    ):
                        difference = float("nan")
                        relative = float("nan")
                    else:
                        difference = treatment_value - baseline_value
                        relative = relative_change(
                            baseline_value,
                            treatment_value,
                        )

                    records.append({
                        "source_table": source_name,
                        "marker": marker,
                        "baseline_id": BASELINE_ID,
                        "treatment_retrieval_id":
                            treatment["retrieval_id"],
                        "baseline_max_target_seqs":
                            baseline.get("max_target_seqs"),
                        "treatment_max_target_seqs":
                            treatment.get("max_target_seqs"),
                        "metric": metric,
                        "baseline_value": baseline_value,
                        "treatment_value": treatment_value,
                        "difference": difference,
                        "relative_change_pct": relative,
                    })

    return pd.DataFrame(records)


def build_integrated_metrics(
    retrieval_summary: pd.DataFrame,
    reference_summary: pd.DataFrame,
) -> pd.DataFrame:
    """
    Long-form configuration-level outcomes.

    Includes both cumulative pair-recovery outcomes and the incremental
    first-recovery count. Their distinct meanings are retained in the
    metric names and metric_class field.
    """
    records = []

    sources = [
        (
            "retrieval_summary",
            retrieval_summary,
            RETRIEVAL_OUTCOME_METRICS,
            "unique_subject_accessions_or_retrieval_summary_outcome",
        ),
        (
            "reference_recovery_summary",
            reference_summary,
            REFERENCE_OUTCOME_METRICS,
            "query_subject_pair_or_pair_recovery_outcome",
        ),
        (
            "reference_recovery_summary",
            reference_summary,
            FIRST_RECOVERY_METRICS,
            "incremental_first_recovery_count",
        ),
    ]

    for source_name, frame, metrics, metric_class in sources:
        if frame.empty:
            continue

        for _, row in frame.iterrows():
            for metric in metrics:
                if metric not in frame.columns:
                    continue

                value = row[metric]

                if pd.isna(value):
                    continue

                records.append({
                    "source_table": source_name,
                    "marker": row["marker"],
                    "retrieval_id": row["retrieval_id"],
                    "max_target_seqs": row.get("max_target_seqs"),
                    "metric": metric,
                    "metric_class": metric_class,
                    "metric_value": value,
                })

    return pd.DataFrame(records)


# ============================================================
# CAP SATURATION AND COMPLETENESS
# ============================================================

def build_completeness_assessment(
    retrieval_summary: pd.DataFrame,
    asv_data: pd.DataFrame,
    reference_summary: pd.DataFrame,
) -> pd.DataFrame:
    """
    Explicitly separate cap saturation from database completeness.

    The outputs can establish whether ASVs reached the configured
    retrieval cap. They cannot establish how many database records
    exist beyond that cap or whether the complete reference database
    has been retrieved.
    """
    records = []

    for marker in EXPECTED_MARKERS:
        marker_summary = retrieval_summary.loc[
            retrieval_summary["marker"] == marker
        ]

        marker_asvs = asv_data.loc[
            asv_data["marker"] == marker
        ]

        marker_reference = reference_summary.loc[
            reference_summary["marker"] == marker
        ]

        for retrieval_id in EXPECTED_RETRIEVAL_IDS:
            summary_rows = marker_summary.loc[
                marker_summary["retrieval_id"] == retrieval_id
            ]

            if len(summary_rows) != 1:
                continue

            summary = summary_rows.iloc[0]

            asv_rows = marker_asvs.loc[
                marker_asvs["retrieval_id"] == retrieval_id
            ]

            reference_rows = marker_reference.loc[
                marker_reference["retrieval_id"] == retrieval_id
            ]

            n_asvs = len(asv_rows)
            asvs_at_cap = int(
                asv_rows["at_retrieval_cap"].fillna(False).sum()
            )

            cap_proportion_from_asv = safe_divide(
                asvs_at_cap,
                n_asvs,
            )

            records.append({
                "marker": marker,
                "retrieval_id": retrieval_id,
                "max_target_seqs": RETRIEVAL_DEPTHS[retrieval_id],

                "query_asvs": summary["query_asvs"],
                "asvs_at_retrieval_cap_summary":
                    summary["asvs_at_retrieval_cap"],
                "proportion_asvs_at_cap_summary":
                    summary["proportion_asvs_at_cap"],

                "asvs_at_retrieval_cap_from_asv_table":
                    asvs_at_cap,
                "proportion_asvs_at_cap_from_asv_table":
                    cap_proportion_from_asv,

                "mean_proportion_of_retrieval_cap_filled":
                    asv_rows[
                        "proportion_of_cap_recovered"
                    ].mean(),

                "cap_saturation_interpretation": (
                    "one_or_more_asvs_reached_configured_cap"
                    if asvs_at_cap > 0
                    else "no_asvs_reached_configured_cap"
                ),

                "observed_union_query_subject_pairs": (
                    reference_rows[
                        "observed_union_query_subject_pairs"
                    ].iloc[0]
                    if not reference_rows.empty
                    else pd.NA
                ),

                "proportion_of_observed_union_pairs_recovered": (
                    reference_rows[
                        "proportion_of_observed_union_pairs_recovered"
                    ].iloc[0]
                    if not reference_rows.empty
                    else pd.NA
                ),

                "actual_reference_database_completeness":
                    pd.NA,
                "reference_completeness_assessable": False,
                "completeness_interpretation": (
                    "not_assessable_no_independent_complete_reference_universe"
                ),
            })

    return pd.DataFrame(records)


# ============================================================
# MARKER SUMMARY
# ============================================================

def build_marker_summary(
    retrieval_summary: pd.DataFrame,
    reference_summary: pd.DataFrame,
    stability_summary: pd.DataFrame,
    first_pair_summary: pd.DataFrame,
) -> pd.DataFrame:
    records = []

    for marker in EXPECTED_MARKERS:
        retrieval = retrieval_summary.loc[
            retrieval_summary["marker"] == marker
        ]

        reference = reference_summary.loc[
            reference_summary["marker"] == marker
        ]

        stability = stability_summary.loc[
            stability_summary["marker"] == marker
        ]

        first_pairs = first_pair_summary.loc[
            first_pair_summary["marker"] == marker
        ]

        baseline_retrieval = retrieval.loc[
            retrieval["retrieval_id"] == BASELINE_ID
        ]

        max_retrieval = retrieval.loc[
            retrieval["retrieval_id"] == "max_targets_5000"
        ]

        max_reference = reference.loc[
            reference["retrieval_id"] == "max_targets_5000"
        ]

        def first_pair_count(retrieval_id):
            selected = first_pairs.loc[
                first_pairs["first_retrieval_id"] == retrieval_id,
                "new_query_subject_pairs_first_recovered",
            ]
            return selected.iloc[0] if not selected.empty else pd.NA

        records.append({
            "marker": marker,
            "retrieval_configurations": retrieval[
                "retrieval_id"
            ].nunique(),

            "query_asvs": (
                retrieval["query_asvs"].iloc[0]
                if not retrieval.empty
                else pd.NA
            ),

            "baseline_unique_reference_accessions": (
                baseline_retrieval[
                    "unique_reference_sequences"
                ].iloc[0]
                if not baseline_retrieval.empty
                else pd.NA
            ),

            "max_depth_unique_reference_accessions": (
                max_retrieval[
                    "unique_reference_sequences"
                ].iloc[0]
                if not max_retrieval.empty
                else pd.NA
            ),

            "max_depth_recovered_query_subject_pairs": (
                max_reference[
                    "recovered_query_subject_pairs"
                ].iloc[0]
                if not max_reference.empty
                else pd.NA
            ),

            "observed_union_query_subject_pairs": (
                max_reference[
                    "observed_union_query_subject_pairs"
                ].iloc[0]
                if not max_reference.empty
                else pd.NA
            ),

            "new_pairs_first_recovered_at_baseline":
                first_pair_count(BASELINE_ID),

            "new_pairs_first_recovered_at_1000":
                first_pair_count("max_targets_1000"),

            "new_pairs_first_recovered_at_5000":
                first_pair_count("max_targets_5000"),

            "best_hit_stability_comparison_groups": len(stability),
        })

    return pd.DataFrame(records)


# ============================================================
# VALIDATION
# ============================================================

def build_validation(
    registry_checks: list[dict],
    loaded_tables: dict,
    retrieval_summary: pd.DataFrame,
    asv_data: pd.DataFrame,
    reference_long: pd.DataFrame,
    stability: pd.DataFrame,
) -> pd.DataFrame:
    checks = list(registry_checks)

    # --------------------------------------------------------
    # File/table and marker checks
    # --------------------------------------------------------

    checks.append(check_record(
        "both_expected_markers_present",
        set(loaded_tables) == set(EXPECTED_MARKERS),
        f"Observed markers={sorted(loaded_tables)}",
    ))

    expected_table_names = {
        "retrieval_summary",
        "asv_retrieval_comparison",
        "reference_recovery",
        "best_hit_stability",
    }

    for marker in EXPECTED_MARKERS:
        tables = loaded_tables.get(marker, {})

        checks.append(check_record(
            f"{marker}_all_four_tables_loaded",
            set(tables) == expected_table_names,
            f"Loaded tables={sorted(tables)}",
        ))

        for table_name, frame in tables.items():
            checks.append(check_record(
                f"{marker}_{table_name}_nonempty",
                not frame.empty,
                f"Rows={len(frame)}",
            ))

            checks.append(check_record(
                f"{marker}_{table_name}_marker_consistent",
                validate_table_marker(frame, marker),
                "All marker values match the marker directory.",
            ))

    # --------------------------------------------------------
    # Retrieval summary completeness
    # --------------------------------------------------------

    for marker in EXPECTED_MARKERS:
        marker_summary = retrieval_summary.loc[
            retrieval_summary["marker"] == marker
        ]

        observed = set(
            marker_summary["retrieval_id"].astype(str)
        )

        checks.append(check_record(
            f"{marker}_retrieval_summary_configurations_complete",
            observed == set(EXPECTED_RETRIEVAL_IDS),
            f"Observed={sorted(observed)}",
        ))

        checks.append(check_record(
            f"{marker}_retrieval_summary_one_row_per_configuration",
            (
                not marker_summary["retrieval_id"].duplicated().any()
                and len(marker_summary) == len(EXPECTED_RETRIEVAL_IDS)
            ),
            f"Rows={len(marker_summary)}",
        ))

        if not marker_summary.empty:
            observed_depths = dict(zip(
                marker_summary["retrieval_id"].astype(str),
                pd.to_numeric(
                    marker_summary["max_target_seqs"],
                    errors="coerce",
                ),
            ))

            checks.append(check_record(
                f"{marker}_retrieval_summary_depths_match_registry",
                all(
                    observed_depths.get(key) == value
                    for key, value in RETRIEVAL_DEPTHS.items()
                ),
                f"Observed depths={observed_depths}",
            ))

    # --------------------------------------------------------
    # ASV-level configuration and identity checks
    # --------------------------------------------------------

    for marker in EXPECTED_MARKERS:
        marker_asvs = asv_data.loc[
            asv_data["marker"] == marker
        ]

        observed = set(
            marker_asvs["retrieval_id"].astype(str)
        )

        checks.append(check_record(
            f"{marker}_asv_retrieval_configurations_complete",
            observed == set(EXPECTED_RETRIEVAL_IDS),
            f"Observed={sorted(observed)}",
        ))

        duplicate_keys = marker_asvs.duplicated(
            ["qseqid", "retrieval_id"]
        ).any()

        checks.append(check_record(
            f"{marker}_asv_retrieval_rows_unique",
            not duplicate_keys,
            "One row per ASV and retrieval configuration.",
        ))

        identity_sets = {
            retrieval_id: set(
                marker_asvs.loc[
                    marker_asvs["retrieval_id"] == retrieval_id,
                    "qseqid",
                ].astype(str)
            )
            for retrieval_id in EXPECTED_RETRIEVAL_IDS
        }

        same_identity_sets = (
            len(identity_sets) == len(EXPECTED_RETRIEVAL_IDS)
            and len({
                frozenset(value)
                for value in identity_sets.values()
            }) == 1
        )

        checks.append(check_record(
            f"{marker}_asv_identity_sets_consistent_across_depths",
            same_identity_sets,
            {
                key: len(value)
                for key, value in identity_sets.items()
            },
        ))

        summary_counts = {
            str(row["retrieval_id"]): int(row["query_asvs"])
            for _, row in retrieval_summary.loc[
                retrieval_summary["marker"] == marker
            ].iterrows()
        }

        asv_counts = {
            retrieval_id: len(identity_sets[retrieval_id])
            for retrieval_id in EXPECTED_RETRIEVAL_IDS
        }

        checks.append(check_record(
            f"{marker}_asv_counts_match_retrieval_summary",
            all(
                summary_counts.get(key) == asv_counts.get(key)
                for key in EXPECTED_RETRIEVAL_IDS
            ),
            f"Summary={summary_counts}; ASV table={asv_counts}",
        ))

        invalid_cap_flags = marker_asvs[
            "at_retrieval_cap"
        ].isna().sum()

        checks.append(check_record(
            f"{marker}_asv_cap_flags_complete",
            invalid_cap_flags == 0,
            f"Missing or unparseable flags={invalid_cap_flags}",
        ))

    # --------------------------------------------------------
    # Reference-pair presence and metadata checks
    # --------------------------------------------------------

    for marker in EXPECTED_MARKERS:
        marker_refs = reference_long.loc[
            reference_long["marker"] == marker
        ]

        observed = set(marker_refs["retrieval_id"].astype(str))

        checks.append(check_record(
            f"{marker}_reference_recovery_configurations_complete",
            observed == set(EXPECTED_RETRIEVAL_IDS),
            f"Observed={sorted(observed)}",
        ))

        checks.append(check_record(
            f"{marker}_reference_recovery_rows_unique",
            not marker_refs.duplicated(
                ["qseqid", "sseqid", "retrieval_id"]
            ).any(),
            "No duplicate ASV/reference/configuration records.",
        ))

        missing_presence = int(marker_refs["present"].isna().sum())

        checks.append(check_record(
            f"{marker}_reference_presence_flags_complete",
            missing_presence == 0,
            f"Missing or unparseable presence flags={missing_presence}",
        ))

        if missing_presence == 0:
            absent = marker_refs.loc[
                marker_refs["present"] == False
            ]

            present = marker_refs.loc[
                marker_refs["present"] == True
            ]

            absent_has_alignment = (
                absent[
                    ["bitscore", "pident", "qcovs", "evalue"]
                ].notna().any(axis=1).any()
            )

            present_missing_alignment = (
                present[
                    ["bitscore", "pident", "qcovs", "evalue"]
                ].isna().any(axis=1).any()
            )

            checks.append(check_record(
                f"{marker}_absent_pairs_have_missing_alignment_metrics",
                not absent_has_alignment,
                "Absent pair rows should have missing alignment statistics.",
            ))

            checks.append(check_record(
                f"{marker}_present_pairs_have_alignment_metrics",
                not present_missing_alignment,
                "Recovered pair rows should have all four alignment statistics.",
            ))

        pair_metadata = marker_refs.groupby(
            ["qseqid", "sseqid"],
            dropna=False,
        ).agg(
            first_id_n=("first_retrieval_id", "nunique"),
            first_depth_n=("first_max_target_seqs", "nunique"),
            n_configs_n=(
                "number_of_retrieval_configurations_present",
                "nunique",
            ),
        )

        metadata_consistent = (
            (pair_metadata["first_id_n"] == 1).all()
            and (pair_metadata["first_depth_n"] == 1).all()
            and (pair_metadata["n_configs_n"] == 1).all()
        )

        checks.append(check_record(
            f"{marker}_pair_first_recovery_metadata_consistent",
            metadata_consistent,
            "First-recovery metadata must be constant across each pair's rows.",
        ))

        if missing_presence == 0:
            first_recovery_valid = True
            first_recovery_problems = []

            for (qseqid, sseqid), group in marker_refs.groupby(
                ["qseqid", "sseqid"],
                dropna=False,
            ):
                first_id_values = group[
                    "first_retrieval_id"
                ].dropna().astype(str).unique()

                if len(first_id_values) != 1:
                    first_recovery_valid = False
                    first_recovery_problems.append(
                        f"{qseqid}/{sseqid}: invalid first ID"
                    )
                    continue

                first_id = first_id_values[0]

                if first_id not in EXPECTED_RETRIEVAL_IDS:
                    first_recovery_valid = False
                    first_recovery_problems.append(
                        f"{qseqid}/{sseqid}: unknown first ID {first_id}"
                    )
                    continue

                observed_first = group.loc[
                    group["present"] == True,
                    "retrieval_id",
                ].astype(str)

                if observed_first.empty:
                    first_recovery_valid = False
                    first_recovery_problems.append(
                        f"{qseqid}/{sseqid}: never present"
                    )
                    continue

                expected_first = min(
                    observed_first,
                    key=EXPECTED_RETRIEVAL_IDS.index,
                )

                if first_id != expected_first:
                    first_recovery_valid = False
                    first_recovery_problems.append(
                        f"{qseqid}/{sseqid}: "
                        f"recorded={first_id}, observed={expected_first}"
                    )

            checks.append(check_record(
                f"{marker}_first_retrieval_matches_presence_matrix",
                first_recovery_valid,
                (
                    first_recovery_problems[:10]
                    if first_recovery_problems
                    else "First retrieval IDs agree with presence flags."
                ),
            ))

            count_valid = True
            count_problems = []

            for (qseqid, sseqid), group in marker_refs.groupby(
                ["qseqid", "sseqid"],
                dropna=False,
            ):
                observed_count = int(
                    group["present"].fillna(False).sum()
                )

                recorded_values = pd.to_numeric(
                    group[
                        "number_of_retrieval_configurations_present"
                    ],
                    errors="coerce",
                ).dropna().unique()

                if (
                    len(recorded_values) != 1
                    or recorded_values[0] != observed_count
                ):
                    count_valid = False
                    count_problems.append(
                        f"{qseqid}/{sseqid}: "
                        f"recorded={recorded_values.tolist()}, "
                        f"observed={observed_count}"
                    )

            checks.append(check_record(
                f"{marker}_number_of_configurations_present_consistent",
                count_valid,
                (
                    count_problems[:10]
                    if count_problems
                    else "Recorded counts agree with presence flags."
                ),
            ))

    # --------------------------------------------------------
    # Cross-table reconciliation:
    # retrieval_summary vs reference-recovery presence matrix
    # --------------------------------------------------------

    for marker in EXPECTED_MARKERS:
        marker_summary = retrieval_summary.loc[
            retrieval_summary["marker"] == marker
        ]

        marker_refs = reference_long.loc[
            reference_long["marker"] == marker
        ]

        pair_count_valid = True
        subject_count_valid = True
        pair_problems = []
        subject_problems = []

        if marker_refs["present"].isna().any():
            pair_count_valid = False
            subject_count_valid = False
            pair_problems.append(
                "Presence matrix contains missing/unparseable flags."
            )
            subject_problems.append(
                "Presence matrix contains missing/unparseable flags."
            )
        else:
            for retrieval_id in EXPECTED_RETRIEVAL_IDS:
                summary_rows = marker_summary.loc[
                    marker_summary["retrieval_id"] == retrieval_id
                ]

                reference_rows = marker_refs.loc[
                    marker_refs["retrieval_id"] == retrieval_id
                ]

                if len(summary_rows) != 1:
                    pair_count_valid = False
                    subject_count_valid = False
                    pair_problems.append(
                        f"{retrieval_id}: expected one retrieval summary row."
                    )
                    subject_problems.append(
                        f"{retrieval_id}: expected one retrieval summary row."
                    )
                    continue

                recovered = reference_rows.loc[
                    reference_rows["present"] == True
                ]

                observed_pairs = recovered[
                    ["qseqid", "sseqid"]
                ].drop_duplicates().shape[0]

                observed_subjects = recovered["sseqid"].nunique()

                summary = summary_rows.iloc[0]

                expected_pairs = pd.to_numeric(
                    pd.Series([summary["query_subject_pairs"]]),
                    errors="coerce",
                ).iloc[0]

                expected_subjects = pd.to_numeric(
                    pd.Series([summary["unique_reference_sequences"]]),
                    errors="coerce",
                ).iloc[0]

                if (
                    pd.isna(expected_pairs)
                    or observed_pairs != expected_pairs
                ):
                    pair_count_valid = False
                    pair_problems.append(
                        f"{retrieval_id}: summary={expected_pairs}, "
                        f"presence matrix={observed_pairs}"
                    )

                if (
                    pd.isna(expected_subjects)
                    or observed_subjects != expected_subjects
                ):
                    subject_count_valid = False
                    subject_problems.append(
                        f"{retrieval_id}: summary={expected_subjects}, "
                        f"presence matrix={observed_subjects}"
                    )

        checks.append(check_record(
            f"{marker}_query_subject_pair_counts_reconcile",
            pair_count_valid,
            (
                pair_problems[:10]
                if pair_problems
                else "Recovered pair counts match retrieval_summary.tsv."
            ),
        ))

        checks.append(check_record(
            f"{marker}_unique_subject_accession_counts_reconcile",
            subject_count_valid,
            (
                subject_problems[:10]
                if subject_problems
                else "Unique subject counts match retrieval_summary.tsv."
            ),
        ))

    # --------------------------------------------------------
    # Best-hit comparison checks
    # --------------------------------------------------------

    for marker in EXPECTED_MARKERS:
        marker_stability = stability.loc[
            stability["marker"] == marker
        ]

        observed_pairs = set(zip(
            marker_stability["retrieval_id_from"].astype(str),
            marker_stability["retrieval_id_to"].astype(str),
        ))

        checks.append(check_record(
            f"{marker}_expected_best_hit_transition_pairs",
            observed_pairs == EXPECTED_BEST_HIT_PAIRS,
            f"Observed={sorted(observed_pairs)}",
        ))

        duplicate_comparisons = marker_stability.duplicated(
            [
                "qseqid",
                "comparison_type",
                "retrieval_id_from",
                "retrieval_id_to",
            ]
        ).any()

        checks.append(check_record(
            f"{marker}_best_hit_comparison_rows_unique",
            not duplicate_comparisons,
            "One row per ASV/comparison type/retrieval transition.",
        ))

        missing_set_flags = int(
            marker_stability[
                "best_subject_set_identical"
            ].isna().sum()
        )

        checks.append(check_record(
            f"{marker}_best_hit_set_comparison_flags_complete",
            missing_set_flags == 0,
            f"Missing or unparseable flags={missing_set_flags}",
        ))

        marker_asvs = asv_data.loc[
            asv_data["marker"] == marker
        ]

        asv_counts = marker_asvs.groupby(
            "retrieval_id"
        )["qseqid"].nunique()

        expected_asvs = (
            int(asv_counts.iloc[0])
            if not asv_counts.empty
            else 0
        )

        observed_transition_counts = (
            marker_stability.groupby(
                ["retrieval_id_from", "retrieval_id_to"]
            )["qseqid"].nunique()
        )

        transitions_complete = all(
            observed_transition_counts.get(pair, 0) == expected_asvs
            for pair in EXPECTED_BEST_HIT_PAIRS
        )

        checks.append(check_record(
            f"{marker}_best_hit_transition_asv_coverage",
            transitions_complete,
            (
                f"Expected ASVs per transition={expected_asvs}; "
                f"observed={observed_transition_counts.to_dict()}"
            ),
        ))

    return pd.DataFrame(checks)


# ============================================================
# MAIN
# ============================================================

def main():
    parser = argparse.ArgumentParser(
        description="Synthesize BLAST retrieval sensitivity results."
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
        help="BLAST retrieval evaluation root directory.",
    )

    parser.add_argument(
        "--outdir",
        required=True,
        type=Path,
        help="Synthesis output directory.",
    )

    parser.add_argument(
        "--verbose",
        action="store_true",
    )

    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    log("Loading BLAST experiment registry...", args.verbose)

    registry = load_registry(args.registry)
    registry_checks = validate_registry(registry)
    metadata = build_configuration_metadata(registry)

    log("Loading marker-specific evaluation tables...", args.verbose)

    loaded_tables = {}
    retrieval_frames = []
    asv_frames = []
    reference_frames = []
    stability_frames = []

    for marker in EXPECTED_MARKERS:
        log(f"Processing {marker}...", args.verbose)

        tables = load_marker_tables(args.evaluation_dir, marker)
        loaded_tables[marker] = tables

        retrieval_frames.append(
            integrate_retrieval_summary(tables, marker)
        )

        asv_frames.append(
            integrate_asv_retrieval(tables, marker)
        )

        reference_frames.append(
            reshape_reference_recovery(tables, marker)
        )

        stability_frames.append(
            integrate_best_hit_stability(tables, marker)
        )

    retrieval_summary = pd.concat(
        retrieval_frames,
        ignore_index=True,
    )

    asv_data = pd.concat(
        asv_frames,
        ignore_index=True,
    )

    reference_long = pd.concat(
        reference_frames,
        ignore_index=True,
    )

    stability = pd.concat(
        stability_frames,
        ignore_index=True,
    )

    log("Calculating per-ASV retrieval effects...", args.verbose)

    asv_effects = calculate_asv_retrieval_effects(
        asv_data,
        reference_long,
    )

    log("Summarizing query-subject pair recovery...", args.verbose)

    reference_summary = summarize_reference_recovery(reference_long)

    first_pair_summary = build_first_pair_recovery_summary(
        reference_long
    )

    log("Summarizing best-hit stability...", args.verbose)

    stability_summary = summarize_best_hit_stability(stability)

    log("Calculating retrieval-depth effects...", args.verbose)

    retrieval_depth_effects = build_retrieval_depth_effects(
        retrieval_summary,
        reference_summary,
    )

    integrated = build_integrated_metrics(
        retrieval_summary,
        reference_summary,
    )

    log("Assessing cap saturation and completeness...", args.verbose)

    completeness_assessment = build_completeness_assessment(
        retrieval_summary,
        asv_data,
        reference_summary,
    )

    marker_summary = build_marker_summary(
        retrieval_summary,
        reference_summary,
        stability_summary,
        first_pair_summary,
    )

    log("Running synthesis validation...", args.verbose)

    validation = build_validation(
        registry_checks,
        loaded_tables,
        retrieval_summary,
        asv_data,
        reference_long,
        stability,
    )

    log("Writing synthesis outputs...", args.verbose)

    outputs = {
        "configuration_metadata.tsv": metadata,
        "retrieval_summary_integrated.tsv": retrieval_summary,
        "integrated_metrics.tsv": integrated,
        "baseline_effects.tsv": retrieval_depth_effects,
        "retrieval_depth_effects.tsv": retrieval_depth_effects,
        "asv_retrieval_effects.tsv": asv_effects,
        "reference_recovery_long.tsv": reference_long,
        "reference_recovery_summary.tsv": reference_summary,
        "first_pair_recovery_summary.tsv": first_pair_summary,
        "best_hit_stability_diagnostics.tsv": stability,
        "best_hit_stability_summary.tsv": stability_summary,
        "retrieval_completeness_assessment.tsv":
            completeness_assessment,
        "summaries/marker_summary.tsv": marker_summary,
        "summaries/retrieval_depth_summary.tsv": retrieval_summary,
        "summaries/best_hit_stability_summary.tsv": stability_summary,
        "synthesis_validation.tsv": validation,
    }

    for relative_path, frame in outputs.items():
        write_tsv(frame, args.outdir / relative_path)

    failures = validation.loc[
        validation["status"] == "FAIL"
    ]

    print("\n" + "=" * 72)
    print("BLAST RETRIEVAL SYNTHESIS")
    print("=" * 72)
    print(f"Markers: {', '.join(EXPECTED_MARKERS)}")
    print(f"Retrieval configurations: {len(metadata)}")
    print(f"Integrated outcome records: {len(integrated):,}")
    print(f"Retrieval-depth effect records: {len(retrieval_depth_effects):,}")
    print(f"Per-ASV retrieval effect records: {len(asv_effects):,}")
    print(f"Query-subject/configuration records: {len(reference_long):,}")
    print(f"First-pair recovery summary rows: {len(first_pair_summary):,}")
    print(f"Best-hit stability records: {len(stability):,}")
    print(
        f"Validation checks: {len(validation)} "
        f"({len(validation) - len(failures)} PASS, "
        f"{len(failures)} FAIL)"
    )

    if not failures.empty:
        print("\nFAILED VALIDATION CHECKS:")
        print(
            failures[
                ["check", "details"]
            ].to_string(index=False)
        )

        print("\nSynthesis completed with validation failures.")
        sys.exit(1)

    print("\nAll synthesis validation checks passed.")
    print(f"Output directory: {args.outdir}")


if __name__ == "__main__":
    main()
