
#!/usr/bin/env python3

"""
Evaluate taxonomic assignment outcomes across complete stringency profiles.

Profiles:
    permissive
    medium
    strict

Branches:
    filtered
    unfiltered

Purpose:
    Evaluate taxonomy assignment outcomes across the three complete
    stringency profiles.

    Each profile has its own DADA2, filtering, and taxonomy settings.
    Taxonomic results are therefore interpreted as complete-profile
    outcomes rather than isolated taxonomy-threshold effects.

Comparisons include:
    - Overall taxonomic assignment rates
    - Assignment status distributions
    - Assignment rates at each taxonomic rank
    - Number of unique taxa identified at each rank
    - Taxonomic composition
    - Pairwise profile agreement on shared ASVs
    - Filtered versus unfiltered taxonomy agreement within profiles
    - Taxonomic resolution distributions

Inputs:
    results/stringency/taxonomy/{marker}/{profile_id}/{branch}/
        taxonomy_assignments.tsv
        taxonomy_summary.tsv

Configuration:
    config/config.yml
    config/stringency_experiments.yml

Outputs:
    run_summary.csv
    rank_summary.csv
    assignment_status_summary.csv
    taxonomy_composition.csv
    pairwise_profile_agreement.csv
    filtered_unfiltered_agreement.csv
    filtered_unfiltered_asv_comparison.csv
    taxonomy_configurations.csv
    input_validation.csv
    evaluation_metadata.json
    evaluation.log

    plots/
        assignment_rates.png
        rank_assignment_rates.png
        taxonomic_resolution.png
        profile_taxonomy_agreement.png
        filtered_unfiltered_agreement.png

Taxonomic ranks:
    domain
    phylum
    class
    order
    family
    genus
    species

Interpretation:
    Profile comparisons are made using shared ASVs.

    Filtered and unfiltered taxonomy comparisons are also restricted
    to ASVs present in both branches.

    Differences between complete profiles should not be interpreted
    as isolated effects of individual parameters.
"""

from __future__ import annotations

import argparse
import itertools
import json
import logging
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml


# ============================================================
# CONSTANTS
# ============================================================

EXPECTED_PROFILES = [
    "permissive",
    "medium",
    "strict",
]

BRANCHES = [
    "filtered",
    "unfiltered",
]

TAXONOMIC_RANKS = [
    "domain",
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "species",
]

PROFILE_ORDER = {
    profile: index
    for index, profile in enumerate(EXPECTED_PROFILES)
}

RESOLUTION_ORDER = [
    "unassigned",
    "domain",
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "species",
]

ASSIGNMENT_STATUSES = [
    "single_hit",
    "tied_hits_lca",
    "qualifying_hits_no_taxonomy",
    "no_qualifying_hits",
]


# ============================================================
# LOGGING
# ============================================================

def configure_logging(outdir: Path) -> None:
    """Configure console and file logging."""

    outdir.mkdir(
        parents=True,
        exist_ok=True,
    )

    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s | %(levelname)s | %(message)s",
        handlers=[
            logging.StreamHandler(sys.stdout),
            logging.FileHandler(
                outdir / "evaluation.log",
                mode="w",
            ),
        ],
        force=True,
    )


# ============================================================
# CONFIGURATION
# ============================================================

def load_yaml(path: Path) -> dict:
    """Load a YAML file and require a mapping."""

    if not path.exists():
        raise FileNotFoundError(
            f"Configuration file not found: {path}"
        )

    with path.open("r", encoding="utf-8") as handle:
        data = yaml.safe_load(handle)

    if not isinstance(data, dict):
        raise ValueError(
            f"Expected a YAML mapping in configuration file: {path}"
        )

    return data


def load_stringency_profiles(
    experiments_file: Path,
) -> dict:
    """Load and validate the stringency taxonomy configurations."""

    experiments = load_yaml(experiments_file)

    if experiments.get("design_type") != "stringency":
        raise ValueError(
            "The supplied experiments file does not declare "
            "design_type: stringency."
        )

    profiles_raw = experiments.get("profiles")

    if not isinstance(profiles_raw, list):
        raise ValueError(
            "The stringency experiments file must contain "
            "a profiles list."
        )

    profiles = {}

    for profile in profiles_raw:

        if not isinstance(profile, dict):
            raise ValueError(
                "Each stringency profile must be a YAML mapping."
            )

        profile_id = profile.get("experiment_id")

        if not profile_id:
            raise ValueError(
                "A stringency profile is missing experiment_id."
            )

        if profile_id in profiles:
            raise ValueError(
                f"Duplicate stringency profile ID: {profile_id}"
            )

        taxonomy_config = profile.get("taxonomy")

        if not isinstance(taxonomy_config, dict):
            raise ValueError(
                f"Profile '{profile_id}' is missing its taxonomy "
                "configuration."
            )

        profiles[profile_id] = taxonomy_config

    if set(profiles) != set(EXPECTED_PROFILES):
        raise ValueError(
            "Expected exactly the following stringency profiles: "
            f"{EXPECTED_PROFILES}. Found: {list(profiles)}"
        )

    return {
        profile_id: profiles[profile_id]
        for profile_id in EXPECTED_PROFILES
    }


# ============================================================
# TAXONOMY INPUT READING
# ============================================================

def read_taxonomy_assignments(path: Path) -> pd.DataFrame:
    """
    Read taxonomy_assignments.tsv.

    Expected columns from assign_taxonomy.py:

        ASV
        assignment_status
        qualifying_hit_count
        tied_hit_count
        best_bitscore
        best_identity
        best_query_coverage
        best_evalue
        taxonomy
        tax_domain
        tax_phylum
        tax_class
        tax_order
        tax_family
        tax_genus
        tax_species
    """

    if not path.exists():
        raise FileNotFoundError(
            f"Taxonomy assignments not found: {path}"
        )

    assignments = pd.read_csv(
        path,
        sep="\t",
        dtype={"ASV": str},
        keep_default_na=False,
    )

    required_columns = {
        "ASV",
        "assignment_status",
        "qualifying_hit_count",
        "tied_hit_count",
        "taxonomy",
    }

    required_columns.update(
        f"tax_{rank}"
        for rank in TAXONOMIC_RANKS
    )

    missing_columns = (
        required_columns - set(assignments.columns)
    )

    if missing_columns:
        raise ValueError(
            f"Taxonomy assignments file is missing required columns: "
            f"{sorted(missing_columns)}. File: {path}"
        )

    if assignments.empty:
        raise ValueError(
            f"Taxonomy assignments file is empty: {path}"
        )

    assignments["ASV"] = (
        assignments["ASV"].astype(str).str.strip()
    )

    if assignments["ASV"].eq("").any():
        raise ValueError(
            f"Empty ASV identifiers found in: {path}"
        )

    if assignments["ASV"].duplicated().any():
        raise ValueError(
            f"Duplicate ASV assignments found in: {path}"
        )

    string_columns = [
        "assignment_status",
        "taxonomy",
        *[
            f"tax_{rank}"
            for rank in TAXONOMIC_RANKS
        ],
    ]

    for column in string_columns:

        assignments[column] = (
            assignments[column]
            .fillna("")
            .astype(str)
            .str.strip()
        )

    numeric_columns = [
        "qualifying_hit_count",
        "tied_hit_count",
    ]

    for column in numeric_columns:

        assignments[column] = pd.to_numeric(
            assignments[column],
            errors="raise",
        )

    if (
        assignments[numeric_columns] < 0
    ).any().any():
        raise ValueError(
            f"Negative hit counts found in: {path}"
        )

    return assignments


def read_taxonomy_summary(path: Path) -> pd.DataFrame:
    """Read the one-row taxonomy_summary.tsv output."""

    if not path.exists():
        raise FileNotFoundError(
            f"Taxonomy summary not found: {path}"
        )

    summary = pd.read_csv(
        path,
        sep="\t",
    )

    if len(summary) != 1:
        raise ValueError(
            "Expected exactly one row in taxonomy summary: "
            f"{path}"
        )

    return summary


# ============================================================
# TAXONOMY NORMALIZATION AND RESOLUTION
# ============================================================

def normalize_taxon(value) -> str:
    """Normalize missing or uninformative taxonomic values."""

    if value is None or pd.isna(value):
        return ""

    value = str(value).strip()

    if value.lower() in {
        "",
        "na",
        "nan",
        "none",
        "unclassified",
        "unknown",
        "uncultured",
        "unassigned",
        "unidentified",
        "environmental sample",
    }:
        return ""

    return value


def get_rank_resolution(row: pd.Series) -> str:
    """
    Determine the highest resolved taxonomic rank.

    The current assign_taxonomy.py implementation extracts genus
    and species from BLAST subject descriptions. Higher ranks are
    retained as empty unless supported by another source.
    """

    for rank in reversed(TAXONOMIC_RANKS):

        value = normalize_taxon(
            row.get(f"tax_{rank}", "")
        )

        if value:
            return rank

    return "unassigned"


def add_assignment_fields(
    assignments: pd.DataFrame,
) -> pd.DataFrame:
    """Add derived assignment and resolution fields."""

    assignments = assignments.copy()

    assignments["is_assigned"] = (
        assignments["taxonomy"].apply(
            lambda value: bool(
                normalize_taxon(value)
            )
        )
    )

    assignments["taxonomic_resolution"] = (
        assignments.apply(
            get_rank_resolution,
            axis=1,
        )
    )

    assignments["has_qualifying_hits"] = (
        assignments["qualifying_hit_count"] > 0
    )

    return assignments


# ============================================================
# INPUT VALIDATION
# ============================================================


# ============================================================
# INPUT VALIDATION
# ============================================================

def validate_taxonomy_run(
    marker: str,
    profile_id: str,
    branch: str,
    assignments: pd.DataFrame,
    summary: pd.DataFrame,
) -> list:
    """
    Validate assignment accounting against taxonomy summary.

    Checks:
        - Summary ASV counts agree with assignment records.
        - Assignment statuses belong to the expected status set.
        - Assignment statuses agree with taxonomy availability.
        - No-hit status agrees with qualifying_hit_count.
        - Qualifying-hit counts are consistent with assignment status.
        - Tied-hit counts do not exceed qualifying-hit counts.

    Validation failures are recorded for the evaluation report.
    Structural input problems are rejected during file reading.
    """

    validation = []

    def add_check(
        check,
        observed,
        expected,
        passed,
        details="",
    ):
        validation.append({
            "marker": marker,
            "profile_id": profile_id,
            "branch": branch,
            "check": check,
            "observed": observed,
            "expected": expected,
            "passed": bool(passed),
            "details": details,
        })

    asv_count = len(assignments)

    assigned_count = int(
        assignments["is_assigned"].sum()
    )

    unassigned_count = (
        asv_count - assigned_count
    )

    status_values = set(
        assignments["assignment_status"]
    )

    unknown_statuses = (
        status_values - set(ASSIGNMENT_STATUSES)
    )

    # --------------------------------------------------------
    # TAXONOMY SUMMARY ACCOUNTING
    # --------------------------------------------------------

    summary_row = summary.iloc[0]

    summary_checks = {
        "asvs_input": asv_count,
        "asvs_assigned": assigned_count,
        "asvs_unassigned": unassigned_count,
    }

    for summary_column, observed in summary_checks.items():

        if summary_column not in summary.columns:

            add_check(
                f"summary_{summary_column}",
                "missing",
                observed,
                False,
                "Expected field absent from taxonomy_summary.tsv.",
            )

            continue

        expected = pd.to_numeric(
            summary_row[summary_column],
            errors="raise",
        )

        passed = (
            pd.notna(expected)
            and float(expected).is_integer()
            and int(expected) == observed
        )

        add_check(
            f"summary_{summary_column}",
            observed,
            expected,
            passed,
        )

    # --------------------------------------------------------
    # ASSIGNMENT STATUS VALIDATION
    # --------------------------------------------------------

    add_check(
        "assignment_status_values",
        sorted(status_values),
        sorted(ASSIGNMENT_STATUSES),
        len(unknown_statuses) == 0,
        (
            f"Unexpected statuses: "
            f"{sorted(unknown_statuses)}"
        ),
    )

    status_counts = (
        assignments["assignment_status"]
        .value_counts()
        .to_dict()
    )

    recognized_status_count = sum(
        status_counts.get(status, 0)
        for status in ASSIGNMENT_STATUSES
    )

    add_check(
        "assignment_status_accounting",
        recognized_status_count,
        asv_count,
        recognized_status_count == asv_count,
    )

    # --------------------------------------------------------
    # ASSIGNMENT / TAXONOMY CONSISTENCY
    # --------------------------------------------------------

    assigned_statuses = {
        "single_hit",
        "tied_hits_lca",
    }

    expected_assigned = (
        assignments["assignment_status"].isin(
            assigned_statuses
        )
    )

    observed_assigned = (
        assignments["is_assigned"]
    )

    status_taxonomy_consistency = (
        expected_assigned == observed_assigned
    ).all()

    inconsistent_assignments = int(
        (
            expected_assigned != observed_assigned
        ).sum()
    )

    add_check(
        "assignment_status_taxonomy_consistency",
        inconsistent_assignments,
        0,
        status_taxonomy_consistency,
        (
            "Assignment status and taxonomy availability "
            "must agree."
        ),
    )

    # --------------------------------------------------------
    # QUALIFYING-HIT CONSISTENCY
    # --------------------------------------------------------

    no_hit_status = (
        assignments["assignment_status"]
        == "no_qualifying_hits"
    )

    zero_qualifying_hits = (
        assignments["qualifying_hit_count"] == 0
    )

    no_hit_consistency = (
        no_hit_status == zero_qualifying_hits
    ).all()

    add_check(
        "no_qualifying_hit_status_consistency",
        int(
            (
                no_hit_status != zero_qualifying_hits
            ).sum()
        ),
        0,
        no_hit_consistency,
    )

    qualifying_without_taxonomy = (
        assignments["assignment_status"]
        == "qualifying_hits_no_taxonomy"
    )

    qualifying_without_taxonomy_consistency = (
        (
            qualifying_without_taxonomy
            == (
                (assignments["qualifying_hit_count"] > 0)
                & ~assignments["is_assigned"]
            )
        ).all()
    )

    add_check(
        "qualifying_hits_without_taxonomy_consistency",
        int(
            (
                qualifying_without_taxonomy
                != (
                    (assignments["qualifying_hit_count"] > 0)
                    & ~assignments["is_assigned"]
                )
            ).sum()
        ),
        0,
        qualifying_without_taxonomy_consistency,
    )

    tied_hit_consistency = (
        assignments["tied_hit_count"]
        <= assignments["qualifying_hit_count"]
    ).all()

    add_check(
        "tied_hit_count_consistency",
        int(
            (
                assignments["tied_hit_count"]
                > assignments["qualifying_hit_count"]
            ).sum()
        ),
        0,
        tied_hit_consistency,
    )

    return validation


def validate_assignment_tables(
    assignment_tables: dict,
) -> None:
    """
    Require all expected profile/branch assignment tables.

    ASV universes are intentionally not required to match:
    filtering and complete-profile differences can change them.
    """

    expected_combinations = {
        (profile_id, branch)
        for profile_id in EXPECTED_PROFILES
        for branch in BRANCHES
    }

    observed_combinations = set(
        assignment_tables
    )

    missing = (
        expected_combinations - observed_combinations
    )

    unexpected = (
        observed_combinations - expected_combinations
    )

    if missing or unexpected:
        raise ValueError(
            "Taxonomy evaluation has an incomplete or unexpected "
            "set of profile/branch inputs. "
            f"Missing: {sorted(missing)}; "
            f"unexpected: {sorted(unexpected)}."
        )

# ============================================================
# PROFILE-LEVEL TAXONOMY EVALUATION
# ============================================================

def evaluate_one_run(
    marker: str,
    profile_id: str,
    branch: str,
    assignments: pd.DataFrame,
) -> tuple[dict, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Calculate overall, rank-level, status, and composition metrics."""


    total_asvs = len(assignments)

    assigned_asvs = int(
        assignments["is_assigned"].sum()
    )

    unassigned_asvs = (
        total_asvs - assigned_asvs
    )

    summary = {
        "marker": marker,
        "profile_id": profile_id,
        "branch": branch,

        "asvs_input": total_asvs,
        "asvs_assigned": assigned_asvs,
        "asvs_unassigned": unassigned_asvs,

        "assignment_rate": (
            assigned_asvs / total_asvs
            if total_asvs
            else np.nan
        ),

        "unassigned_rate": (
            unassigned_asvs / total_asvs
            if total_asvs
            else np.nan
        ),

        "asvs_with_qualifying_hits": int(
            assignments["has_qualifying_hits"].sum()
        ),

        "asvs_single_hit": int(
            (
                assignments["assignment_status"]
                == "single_hit"
            ).sum()
        ),

        "asvs_tied_hits_lca": int(
            (
                assignments["assignment_status"]
                == "tied_hits_lca"
            ).sum()
        ),

        "asvs_qualifying_hits_no_taxonomy": int(
            (
                assignments["assignment_status"]
                == "qualifying_hits_no_taxonomy"
            ).sum()
        ),

        "asvs_no_qualifying_hits": int(
            (
                assignments["assignment_status"]
                == "no_qualifying_hits"
            ).sum()
        ),

        "mean_qualifying_hits_per_asv": float(
            assignments["qualifying_hit_count"].mean()
        ),

        "mean_tied_hits_per_asv": float(
            assignments["tied_hit_count"].mean()
        ),
    }

    resolution_counts = (
        assignments["taxonomic_resolution"]
        .value_counts()
        .to_dict()
    )

    for resolution in RESOLUTION_ORDER:

        summary[
            f"asvs_resolved_to_{resolution}"
        ] = int(
            resolution_counts.get(resolution, 0)
        )

    # --------------------------------------------------------
    # RANK SUMMARY
    # --------------------------------------------------------

    rank_rows = []

    for rank in TAXONOMIC_RANKS:

        column = f"tax_{rank}"

        assigned_values = (
            assignments[column]
            .apply(normalize_taxon)
        )

        assigned_values = assigned_values[
            assigned_values != ""
        ]

        assigned_count = len(assigned_values)

        rank_rows.append({
            "marker": marker,
            "profile_id": profile_id,
            "branch": branch,
            "rank": rank,

            "asvs_input": total_asvs,
            "asvs_assigned": assigned_count,
            "asvs_unassigned": (
                total_asvs - assigned_count
            ),

            "assignment_fraction": (
                assigned_count / total_asvs
                if total_asvs
                else np.nan
            ),

            "unique_taxa": (
                assigned_values.nunique()
            ),
        })

    rank_summary = pd.DataFrame(
        rank_rows
    )

    # --------------------------------------------------------
    # ASSIGNMENT STATUS SUMMARY
    # --------------------------------------------------------

    status_counts = (
        assignments["assignment_status"]
        .value_counts()
        .to_dict()
    )

    status_rows = []

    for status in ASSIGNMENT_STATUSES:

        count = int(
            status_counts.get(status, 0)
        )

        status_rows.append({
            "marker": marker,
            "profile_id": profile_id,
            "branch": branch,
            "assignment_status": status,
            "asv_count": count,
            "asv_fraction": (
                count / total_asvs
                if total_asvs
                else np.nan
            ),
        })

    status_summary = pd.DataFrame(
        status_rows
    )

    # --------------------------------------------------------
    # TAXONOMIC COMPOSITION
    # --------------------------------------------------------

    composition_rows = []

    for rank in TAXONOMIC_RANKS:

        column = f"tax_{rank}"

        values = (
            assignments[column]
            .apply(normalize_taxon)
        )

        values = values[values != ""]

        counts = values.value_counts()

        for taxon, count in counts.items():

            composition_rows.append({
                "marker": marker,
                "profile_id": profile_id,
                "branch": branch,
                "rank": rank,
                "taxon": taxon,
                "asv_count": int(count),
                "asv_fraction": (
                    count / total_asvs
                    if total_asvs
                    else np.nan
                ),
            })

    composition = pd.DataFrame(
        composition_rows,
        columns=[
            "marker",
            "profile_id",
            "branch",
            "rank",
            "taxon",
            "asv_count",
            "asv_fraction",
        ],
    )

    return (
        summary,
        rank_summary,
        status_summary,
        composition,
    )


# ============================================================
# PAIRWISE PROFILE AGREEMENT
# ============================================================

def compare_assignment_tables(
    marker: str,
    profile_a: str,
    profile_b: str,
    branch: str,
    assignments_a: pd.DataFrame,
    assignments_b: pd.DataFrame,
) -> list:
    """
    Compare taxonomic assignments across two profiles.

    Agreement is calculated on shared ASVs only.

    For each rank:
        - agreement_all_shared: agreement including unassigned values
        - agreement_both_assigned: agreement among ASVs assigned
          at that rank in both profiles
    """

    a = add_assignment_fields(
        assignments_a
    ).set_index("ASV")

    b = add_assignment_fields(
        assignments_b
    ).set_index("ASV")

    asvs_a = set(a.index)
    asvs_b = set(b.index)

    shared_asvs = sorted(
        asvs_a & asvs_b
    )

    union_asvs = (
        asvs_a | asvs_b
    )

    a = a.loc[shared_asvs]
    b = b.loc[shared_asvs]

    rows = []

    for rank in TAXONOMIC_RANKS:

        column = f"tax_{rank}"

        values_a = (
            a[column].apply(normalize_taxon)
        )

        values_b = (
            b[column].apply(normalize_taxon)
        )

        both_assigned = (
            (values_a != "")
            & (values_b != "")
        )

        agreement = (
            values_a == values_b
        )

        jointly_assigned_count = int(
            both_assigned.sum()
        )

        rows.append({
            "comparison_type": "profile_pair",
            "marker": marker,
            "branch": branch,
            "profile_a": profile_a,
            "profile_b": profile_b,
            "rank": rank,

            "asvs_a": len(asvs_a),
            "asvs_b": len(asvs_b),
            "shared_asvs": len(shared_asvs),
            "union_asvs": len(union_asvs),

            "shared_asv_fraction_of_union": (
                len(shared_asvs) / len(union_asvs)
                if union_asvs
                else np.nan
            ),

            "asvs_assigned_in_both": jointly_assigned_count,

            "agreement_all_shared": (
                float(agreement.mean())
                if len(agreement)
                else np.nan
            ),

            "agreement_both_assigned": (
                float(agreement[both_assigned].mean())
                if jointly_assigned_count
                else np.nan
            ),

            "matching_assignments": int(
                agreement[both_assigned].sum()
            ),

            "different_assignments": int(
                (~agreement[both_assigned]).sum()
            ),
        })

    # Full lineage agreement.
    taxonomy_a = (
        a["taxonomy"].apply(normalize_taxon)
    )

    taxonomy_b = (
        b["taxonomy"].apply(normalize_taxon)
    )

    taxonomy_both_assigned = (
        (taxonomy_a != "")
        & (taxonomy_b != "")
    )

    taxonomy_agreement = (
        taxonomy_a == taxonomy_b
    )

    rows.append({
        "comparison_type": "profile_pair",
        "marker": marker,
        "branch": branch,
        "profile_a": profile_a,
        "profile_b": profile_b,
        "rank": "full_taxonomy",

        "asvs_a": len(asvs_a),
        "asvs_b": len(asvs_b),
        "shared_asvs": len(shared_asvs),
        "union_asvs": len(union_asvs),

        "shared_asv_fraction_of_union": (
            len(shared_asvs) / len(union_asvs)
            if union_asvs
            else np.nan
        ),

        "asvs_assigned_in_both": int(
            taxonomy_both_assigned.sum()
        ),

        "agreement_all_shared": (
            float(taxonomy_agreement.mean())
            if len(taxonomy_agreement)
            else np.nan
        ),

        "agreement_both_assigned": (
            float(
                taxonomy_agreement[
                    taxonomy_both_assigned
                ].mean()
            )
            if taxonomy_both_assigned.any()
            else np.nan
        ),

        "matching_assignments": int(
            taxonomy_agreement[
                taxonomy_both_assigned
            ].sum()
        ),

        "different_assignments": int(
            (
                ~taxonomy_agreement[
                    taxonomy_both_assigned
                ]
            ).sum()
        ),
    })

    return rows


def build_pairwise_profile_agreement(
    marker: str,
    assignment_tables: dict,
) -> pd.DataFrame:
    """Compare all profile pairs within filtered and unfiltered branches."""

    rows = []

    for branch in BRANCHES:

        for profile_a, profile_b in itertools.combinations(
            EXPECTED_PROFILES,
            2,
        ):

            rows.extend(
                compare_assignment_tables(
                    marker=marker,
                    profile_a=profile_a,
                    profile_b=profile_b,
                    branch=branch,
                    assignments_a=assignment_tables[
                        (profile_a, branch)
                    ],
                    assignments_b=assignment_tables[
                        (profile_b, branch)
                    ],
                )
            )

    return pd.DataFrame(rows)


# ============================================================
# FILTERED VERSUS UNFILTERED AGREEMENT
# ============================================================

def compare_filtered_unfiltered(
    marker: str,
    profile_id: str,
    filtered: pd.DataFrame,
    unfiltered: pd.DataFrame,
) -> tuple[list, pd.DataFrame]:
    """
    Compare filtered and unfiltered taxonomy assignments
    within one profile.

    The comparison is restricted to ASVs present in both branches.
    """

    filtered = add_assignment_fields(
        filtered
    ).set_index("ASV")

    unfiltered = add_assignment_fields(
        unfiltered
    ).set_index("ASV")

    filtered_asvs = set(filtered.index)
    unfiltered_asvs = set(unfiltered.index)

    shared_asvs = sorted(
        filtered_asvs & unfiltered_asvs
    )

    filtered_only = (
        filtered_asvs - unfiltered_asvs
    )

    unfiltered_only = (
        unfiltered_asvs - filtered_asvs
    )

    f = filtered.loc[shared_asvs]
    u = unfiltered.loc[shared_asvs]

    rows = []

    for rank in TAXONOMIC_RANKS:

        column = f"tax_{rank}"

        filtered_values = (
            f[column].apply(normalize_taxon)
        )

        unfiltered_values = (
            u[column].apply(normalize_taxon)
        )

        both_assigned = (
            (filtered_values != "")
            & (unfiltered_values != "")
        )

        agreement = (
            filtered_values == unfiltered_values
        )

        jointly_assigned_count = int(
            both_assigned.sum()
        )

        rows.append({
            "marker": marker,
            "profile_id": profile_id,
            "rank": rank,

            "filtered_asvs": len(filtered_asvs),
            "unfiltered_asvs": len(unfiltered_asvs),
            "shared_asvs": len(shared_asvs),

            "filtered_only_asvs": len(filtered_only),
            "unfiltered_only_asvs": len(unfiltered_only),

            "asvs_assigned_in_both": jointly_assigned_count,

            "agreement_all_shared": (
                float(agreement.mean())
                if len(agreement)
                else np.nan
            ),

            "agreement_both_assigned": (
                float(agreement[both_assigned].mean())
                if jointly_assigned_count
                else np.nan
            ),

            "matching_assignments": int(
                agreement[both_assigned].sum()
            ),

            "different_assignments": int(
                (~agreement[both_assigned]).sum()
            ),
        })

    # Full taxonomy string comparison.
    filtered_taxonomy = (
        f["taxonomy"].apply(normalize_taxon)
    )

    unfiltered_taxonomy = (
        u["taxonomy"].apply(normalize_taxon)
    )

    both_assigned = (
        (filtered_taxonomy != "")
        & (unfiltered_taxonomy != "")
    )

    agreement = (
        filtered_taxonomy == unfiltered_taxonomy
    )

    rows.append({
        "marker": marker,
        "profile_id": profile_id,
        "rank": "full_taxonomy",

        "filtered_asvs": len(filtered_asvs),
        "unfiltered_asvs": len(unfiltered_asvs),
        "shared_asvs": len(shared_asvs),

        "filtered_only_asvs": len(filtered_only),
        "unfiltered_only_asvs": len(unfiltered_only),

        "asvs_assigned_in_both": int(
            both_assigned.sum()
        ),

        "agreement_all_shared": (
            float(agreement.mean())
            if len(agreement)
            else np.nan
        ),

        "agreement_both_assigned": (
            float(agreement[both_assigned].mean())
            if both_assigned.any()
            else np.nan
        ),

        "matching_assignments": int(
            agreement[both_assigned].sum()
        ),

        "different_assignments": int(
            (~agreement[both_assigned]).sum()
        ),
    })

    # --------------------------------------------------------
    # ASV-LEVEL COMPARISON
    # --------------------------------------------------------

    comparison = pd.DataFrame({
        "marker": marker,
        "profile_id": profile_id,
        "ASV": shared_asvs,
    })

    comparison["filtered_assignment_status"] = (
        f["assignment_status"].values
    )

    comparison["unfiltered_assignment_status"] = (
        u["assignment_status"].values
    )

    comparison["filtered_taxonomy"] = (
        f["taxonomy"].values
    )

    comparison["unfiltered_taxonomy"] = (
        u["taxonomy"].values
    )

    comparison["filtered_resolution"] = (
        f["taxonomic_resolution"].values
    )

    comparison["unfiltered_resolution"] = (
        u["taxonomic_resolution"].values
    )

    comparison["full_taxonomy_agreement"] = (
        comparison["filtered_taxonomy"]
        == comparison["unfiltered_taxonomy"]
    )

    comparison["resolution_agreement"] = (
        comparison["filtered_resolution"]
        == comparison["unfiltered_resolution"]
    )

    return rows, comparison


# ============================================================
# PLOTTING
# ============================================================

def make_plots(
    marker: str,
    run_summary: pd.DataFrame,
    rank_summary: pd.DataFrame,
    pairwise_agreement: pd.DataFrame,
    filtered_unfiltered_agreement: pd.DataFrame,
    plot_dir: Path,
) -> None:
    """Generate marker-specific taxonomy evaluation plots."""

    plot_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    # --------------------------------------------------------
    # OVERALL ASSIGNMENT RATES
    # --------------------------------------------------------

    fig, ax = plt.subplots(figsize=(9, 5))

    x = np.arange(len(EXPECTED_PROFILES))
    width = 0.35

    for index, branch in enumerate(BRANCHES):

        subset = (
            run_summary.loc[
                run_summary["branch"] == branch
            ]
            .set_index("profile_id")
            .reindex(EXPECTED_PROFILES)
        )

        ax.bar(
            x + (index - 0.5) * width,
            subset["assignment_rate"] * 100,
            width,
            label=branch,
        )

    ax.set_xticks(x)
    ax.set_xticklabels(EXPECTED_PROFILES)

    ax.set_ylim(0, 100)

    ax.set_title(
        f"{marker}: Overall taxonomic assignment rates"
    )

    ax.set_xlabel("Stringency profile")
    ax.set_ylabel("ASVs assigned (%)")
    ax.legend(title="Taxonomy branch")

    fig.tight_layout()
    fig.savefig(
        plot_dir / "assignment_rates.png",
        dpi=300,
    )
    plt.close(fig)

    # --------------------------------------------------------
    # RANK ASSIGNMENT RATES
    # --------------------------------------------------------

    fig, ax = plt.subplots(figsize=(10, 6))

    for branch in BRANCHES:

        subset = rank_summary.loc[
            rank_summary["branch"] == branch
        ]

        for profile_id in EXPECTED_PROFILES:

            profile_data = (
                subset.loc[
                    subset["profile_id"] == profile_id
                ]
                .set_index("rank")
                .reindex(TAXONOMIC_RANKS)
            )

            ax.plot(
                TAXONOMIC_RANKS,
                profile_data["assignment_fraction"] * 100,
                marker="o",
                label=f"{profile_id} ({branch})",
            )

    ax.set_ylim(0, 100)

    ax.set_title(
        f"{marker}: Taxonomic assignment by rank"
    )

    ax.set_xlabel("Taxonomic rank")
    ax.set_ylabel("ASVs assigned (%)")

    ax.legend(
        title="Profile / branch",
        fontsize=8,
    )

    fig.tight_layout()
    fig.savefig(
        plot_dir / "rank_assignment_rates.png",
        dpi=300,
    )
    plt.close(fig)

    # --------------------------------------------------------
    # TAXONOMIC RESOLUTION
    # --------------------------------------------------------

    resolution_columns = [
        f"asvs_resolved_to_{rank}"
        for rank in RESOLUTION_ORDER
    ]

    fig, ax = plt.subplots(figsize=(11, 6))

    x = np.arange(len(EXPECTED_PROFILES))
    width = 0.12

    for resolution_index, resolution in enumerate(
        RESOLUTION_ORDER
    ):

        for branch_index, branch in enumerate(BRANCHES):

            subset = (
                run_summary.loc[
                    run_summary["branch"] == branch
                ]
                .set_index("profile_id")
                .reindex(EXPECTED_PROFILES)
            )

            offset = (
                resolution_index * width
                + (branch_index * width * 0.5)
            )

            ax.bar(
                x + offset,
                subset[
                    f"asvs_resolved_to_{resolution}"
                ],
                width * 0.5,
                label=f"{resolution} ({branch})",
            )

    ax.set_xticks(
        x + (len(RESOLUTION_ORDER) * width / 2)
    )

    ax.set_xticklabels(
        EXPECTED_PROFILES
    )

    ax.set_title(
        f"{marker}: Taxonomic resolution distribution"
    )

    ax.set_xlabel("Stringency profile")
    ax.set_ylabel("Number of ASVs")

    ax.legend(
        title="Resolution / branch",
        fontsize=7,
        ncol=2,
    )

    fig.tight_layout()
    fig.savefig(
        plot_dir / "taxonomic_resolution.png",
        dpi=300,
    )
    plt.close(fig)

    # --------------------------------------------------------
    # PROFILE TAXONOMY AGREEMENT
    # --------------------------------------------------------

    agreement_data = pairwise_agreement.loc[
        pairwise_agreement["rank"] == "full_taxonomy"
    ].copy()

    fig, ax = plt.subplots(figsize=(9, 5))

    if not agreement_data.empty:

        labels = [
            (
                f"{row.profile_a} vs. {row.profile_b}\n"
                f"{row.branch}"
            )
            for row in agreement_data.itertuples()
        ]

        ax.bar(
            labels,
            agreement_data["agreement_both_assigned"],
        )

    ax.set_ylim(0, 1)

    ax.set_title(
        f"{marker}: Full taxonomy agreement between profiles"
    )

    ax.set_xlabel("Profile comparison")
    ax.set_ylabel("Agreement among jointly assigned ASVs")

    ax.tick_params(
        axis="x",
        rotation=20,
    )

    fig.tight_layout()
    fig.savefig(
        plot_dir / "profile_taxonomy_agreement.png",
        dpi=300,
    )
    plt.close(fig)

    # --------------------------------------------------------
    # FILTERED / UNFILTERED AGREEMENT
    # --------------------------------------------------------

    agreement_data = filtered_unfiltered_agreement.loc[
        filtered_unfiltered_agreement["rank"]
        == "full_taxonomy"
    ].copy()

    fig, ax = plt.subplots(figsize=(8, 5))

    if not agreement_data.empty:

        ax.bar(
            agreement_data["profile_id"],
            agreement_data["agreement_both_assigned"],
        )

    ax.set_ylim(0, 1)

    ax.set_title(
        f"{marker}: Filtered vs. unfiltered taxonomy agreement"
    )

    ax.set_xlabel("Stringency profile")
    ax.set_ylabel("Agreement among jointly assigned ASVs")

    fig.tight_layout()
    fig.savefig(
        plot_dir / "filtered_unfiltered_agreement.png",
        dpi=300,
    )
    plt.close(fig)


# ============================================================
# OUTPUT
# ============================================================

def write_csv(
    data: pd.DataFrame,
    path: Path,
) -> None:
    """Write a CSV file."""

    path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    data.to_csv(
        path,
        index=False,
    )


def write_evaluation_metadata(
    outdir: Path,
    marker: str,
    profiles: dict,
) -> None:
    """Write evaluation configuration and interpretation metadata."""

    metadata = {
        "marker": marker,
        "profiles": profiles,
        "branches": BRANCHES,
        "taxonomic_ranks": TAXONOMIC_RANKS,
        "evaluation_type": "stringency_taxonomy",
        "profile_order": EXPECTED_PROFILES,
        "profile_comparisons": (
            "Pairwise profile agreement is calculated using "
            "ASVs shared between the two profiles."
        ),
        "branch_comparisons": (
            "Filtered and unfiltered agreement is calculated "
            "using ASVs shared between the two branches."
        ),
        "interpretation": (
            "Results represent complete-profile taxonomy outcomes. "
            "They do not isolate individual taxonomy threshold effects."
        ),
    }

    with (
        outdir / "evaluation_metadata.json"
    ).open(
        "w",
        encoding="utf-8",
    ) as handle:

        json.dump(
            metadata,
            handle,
            indent=2,
        )


# ============================================================
# MAIN
# ============================================================

def main() -> None:

    parser = argparse.ArgumentParser(
        description=(
            "Evaluate taxonomy assignment outcomes across "
            "stringency profiles."
        )
    )

    parser.add_argument(
        "--marker",
        required=True,
        help="Marker to evaluate (e.g. COI or ND1).",
    )

    parser.add_argument(
        "--config",
        required=True,
        type=Path,
        help="Path to config/config.yml.",
    )

    parser.add_argument(
        "--experiments",
        required=True,
        type=Path,
        help="Path to config/stringency_experiments.yml.",
    )

    parser.add_argument(
        "--results-root",
        required=True,
        type=Path,
        help="Root results directory.",
    )

    parser.add_argument(
        "--outdir",
        required=True,
        type=Path,
        help="Output directory for this marker's evaluation.",
    )

    args = parser.parse_args()

    marker = args.marker
    results_root = args.results_root
    outdir = args.outdir

    outdir.mkdir(
        parents=True,
        exist_ok=True,
    )

    configure_logging(outdir)

    logging.info("=" * 70)
    logging.info("STRINGENCY TAXONOMY EVALUATION")
    logging.info("=" * 70)

    logging.info("Marker: %s", marker)
    logging.info("Results root: %s", results_root)
    logging.info("Output directory: %s", outdir)

    # --------------------------------------------------------
    # LOAD CONFIGURATION
    # --------------------------------------------------------

    config = load_yaml(
        args.config
    )

    profiles = load_stringency_profiles(
        args.experiments
    )

    logging.info(
        "Configured profiles: %s",
        list(profiles),
    )

    # --------------------------------------------------------
    # LOAD TAXONOMY ASSIGNMENTS
    # --------------------------------------------------------

    assignment_tables = {}
    validation_rows = []

    run_rows = []
    rank_frames = []
    status_frames = []
    composition_frames = []

    for profile_id in EXPECTED_PROFILES:

        for branch in BRANCHES:

            logging.info("-" * 70)

            logging.info(
                "Loading %s / %s",
                profile_id,
                branch,
            )

            taxonomy_root = (
                results_root
                / "stringency"
                / "taxonomy"
                / marker
                / profile_id
                / branch
            )

            assignments_path = (
                taxonomy_root
                / "taxonomy_assignments.tsv"
            )

            summary_path = (
                taxonomy_root
                / "taxonomy_summary.tsv"
            )

            assignments = read_taxonomy_assignments(
                assignments_path
            )

            assignments = add_assignment_fields(
                assignments
            )

            summary = read_taxonomy_summary(
                summary_path
            )

            validation_rows.extend(
                validate_taxonomy_run(
                    marker=marker,
                    profile_id=profile_id,
                    branch=branch,
                    assignments=assignments,
                    summary=summary,
                )
            )

            (
                run_summary,
                rank_summary,
                status_summary,
                composition,
            ) = evaluate_one_run(
                marker=marker,
                profile_id=profile_id,
                branch=branch,
                assignments=assignments,
            )

            run_rows.append(
                run_summary
            )

            rank_frames.append(
                rank_summary
            )

            status_frames.append(
                status_summary
            )

            composition_frames.append(
                composition
            )

            assignment_tables[
                (profile_id, branch)
            ] = assignments

            logging.info(
                (
                    "%s / %s: %s ASVs; "
                    "%s assigned (%.2f%%)"
                ),
                profile_id,
                branch,
                run_summary["asvs_input"],
                run_summary["asvs_assigned"],
                run_summary["assignment_rate"] * 100,
            )
    validate_assignment_tables(
        assignment_tables
    )

    # --------------------------------------------------------
    # COMBINE RUN-LEVEL RESULTS
    # --------------------------------------------------------

    run_summary = pd.DataFrame(
        run_rows
    )

    rank_summary = pd.concat(
        rank_frames,
        ignore_index=True,
    )

    assignment_status_summary = pd.concat(
        status_frames,
        ignore_index=True,
    )

    taxonomy_composition = pd.concat(
        composition_frames,
        ignore_index=True,
    )

    input_validation = pd.DataFrame(
        validation_rows
    )

    # --------------------------------------------------------
    # PAIRWISE PROFILE AGREEMENT
    # --------------------------------------------------------

    pairwise_profile_agreement = (
        build_pairwise_profile_agreement(
            marker=marker,
            assignment_tables=assignment_tables,
        )
    )

    # --------------------------------------------------------
    # FILTERED / UNFILTERED AGREEMENT
    # --------------------------------------------------------

    filtered_unfiltered_rows = []
    filtered_unfiltered_asv_frames = []

    for profile_id in EXPECTED_PROFILES:

        rows, asv_comparison = compare_filtered_unfiltered(
            marker=marker,
            profile_id=profile_id,
            filtered=assignment_tables[
                (profile_id, "filtered")
            ],
            unfiltered=assignment_tables[
                (profile_id, "unfiltered")
            ],
        )

        filtered_unfiltered_rows.extend(
            rows
        )

        filtered_unfiltered_asv_frames.append(
            asv_comparison
        )

    filtered_unfiltered_agreement = pd.DataFrame(
        filtered_unfiltered_rows
    )

    filtered_unfiltered_asv_comparison = pd.concat(
        filtered_unfiltered_asv_frames,
        ignore_index=True,
    )

    # --------------------------------------------------------
    # TAXONOMY CONFIGURATION SUMMARY
    # --------------------------------------------------------

    taxonomy_configurations = pd.DataFrame([
        {
            "marker": marker,
            "profile_id": profile_id,
            **profiles[profile_id],
        }
        for profile_id in EXPECTED_PROFILES
    ])

    # --------------------------------------------------------
    # WRITE OUTPUT TABLES
    # --------------------------------------------------------

    write_csv(
        run_summary,
        outdir / "run_summary.csv",
    )

    write_csv(
        rank_summary,
        outdir / "rank_summary.csv",
    )

    write_csv(
        assignment_status_summary,
        outdir / "assignment_status_summary.csv",
    )

    write_csv(
        taxonomy_composition,
        outdir / "taxonomy_composition.csv",
    )

    write_csv(
        pairwise_profile_agreement,
        outdir / "pairwise_profile_agreement.csv",
    )

    write_csv(
        filtered_unfiltered_agreement,
        outdir / "filtered_unfiltered_agreement.csv",
    )

    write_csv(
        filtered_unfiltered_asv_comparison,
        outdir / "filtered_unfiltered_asv_comparison.csv",
    )

    write_csv(
        taxonomy_configurations,
        outdir / "taxonomy_configurations.csv",
    )

    write_csv(
        input_validation,
        outdir / "input_validation.csv",
    )

    write_evaluation_metadata(
        outdir=outdir,
        marker=marker,
        profiles=profiles,
    )

    # --------------------------------------------------------
    # PLOTS
    # --------------------------------------------------------

    make_plots(
        marker=marker,
        run_summary=run_summary,
        rank_summary=rank_summary,
        pairwise_agreement=pairwise_profile_agreement,
        filtered_unfiltered_agreement=(
            filtered_unfiltered_agreement
        ),
        plot_dir=outdir / "plots",
    )

    # --------------------------------------------------------
    # FINAL SUMMARY
    # --------------------------------------------------------

    logging.info("=" * 70)
    logging.info("STRINGENCY TAXONOMY EVALUATION COMPLETE")
    logging.info("=" * 70)

    logging.info(
        "\n%s",
        run_summary[
            [
                "profile_id",
                "branch",
                "asvs_input",
                "asvs_assigned",
                "assignment_rate",
                "asvs_no_qualifying_hits",
                "asvs_qualifying_hits_no_taxonomy",
            ]
        ].to_string(index=False),
    )

    failed_checks = input_validation.loc[
        ~input_validation["passed"]
    ]

    if not failed_checks.empty:

        logging.warning(
            "%s input validation checks did not pass.",
            len(failed_checks),
        )

        logging.warning(
            "\n%s",
            failed_checks.to_string(index=False),
        )

    else:

        logging.info(
            "All taxonomy input validation checks passed."
        )

    logging.info(
        "Output directory: %s",
        outdir,
    )


if __name__ == "__main__":

    try:
        main()

    except Exception:

        logging.exception(
            "Stringency taxonomy evaluation failed."
        )

        raise
