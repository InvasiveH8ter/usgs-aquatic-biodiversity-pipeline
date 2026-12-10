
#!/usr/bin/env python3

"""
Evaluate DADA2 outcomes across complete stringency profiles.

Profiles:
    permissive
    medium
    strict

Purpose:
    Evaluate the effects of the complete DADA2 configurations used by
    the stringency workflow.

    This script deliberately evaluates DADA2 outputs only. It does not
    evaluate taxonomy assignments or filtering outcomes.

Inputs:
    results/stringency/exports/dada2/{marker}/{profile_id}/
        feature-table/feature-table.tsv
        rep-seqs/dna-sequences.fasta
        denoising-stats.tsv

Configuration:
    config/config.yml
    config/stringency_experiments.yml

Outputs:
    run_summary.csv
    sample_metrics.csv
    asv_prevalence.csv
    input_validation.csv
    pairwise_config_comparison.csv
    sample_config_comparison.csv
    denoising_stats_summary.csv

    plots/
        asv_counts.png
        total_reads.png
        sample_asv_richness.png
        sample_read_counts.png
        profile_similarity.png

Interpretation:
    These are complete-profile comparisons. Because the stringency
    profiles coordinate multiple DADA2 parameters, observed differences
    should not be interpreted as the isolated effect of any single
    parameter.
"""

from __future__ import annotations

import argparse
import itertools
import json
import logging
import re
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

EXPECTED_PROFILES = ["permissive", "medium", "strict"]

FEATURE_TABLE_RELATIVE_PATH = (
    Path("feature-table") / "feature-table.tsv"
)

REP_SEQS_RELATIVE_PATH = (
    Path("rep-seqs") / "dna-sequences.fasta"
)

DENOISING_STATS_RELATIVE_PATH = Path("denoising-stats.tsv")

PROFILE_ORDER = {
    profile: index
    for index, profile in enumerate(EXPECTED_PROFILES)
}


# ============================================================
# LOGGING
# ============================================================

def configure_logging(outdir: Path) -> None:
    """Configure console and file logging."""

    outdir.mkdir(parents=True, exist_ok=True)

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
        raise FileNotFoundError(f"Configuration file not found: {path}")

    with path.open("r", encoding="utf-8") as handle:
        data = yaml.safe_load(handle)

    if not isinstance(data, dict):
        raise ValueError(
            f"Expected a YAML mapping in configuration file: {path}"
        )

    return data


def validate_profile_sample_universes(
    marker: str,
    tables: dict,
) -> None:
    """Require identical sample sets across all DADA2 profiles."""

    reference_profile = EXPECTED_PROFILES[0]
    reference_samples = set(tables[reference_profile].columns)

    for profile_id in EXPECTED_PROFILES[1:]:

        profile_samples = set(tables[profile_id].columns)

        missing = reference_samples - profile_samples
        unexpected = profile_samples - reference_samples

        if missing or unexpected:
            raise ValueError(
                f"{marker}: sample universe differs between "
                f"'{reference_profile}' and '{profile_id}'. "
                f"Missing samples: {sorted(missing)}; "
                f"unexpected samples: {sorted(unexpected)}."
            )

def load_stringency_profiles(experiments_file: Path) -> dict:
    """
    Load and validate the stringency profile definitions.

    Expected structure:

        profiles:
          - experiment_id: permissive
            dada2:
              ...
          - experiment_id: medium
            dada2:
              ...
          - experiment_id: strict
            dada2:
              ...
    """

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

        dada2_config = profile.get("dada2")

        if not isinstance(dada2_config, dict):
            raise ValueError(
                f"Profile '{profile_id}' is missing its DADA2 configuration."
            )

        profiles[profile_id] = dada2_config

    if set(profiles) != set(EXPECTED_PROFILES):
        raise ValueError(
            "Expected exactly the following stringency profiles: "
            f"{EXPECTED_PROFILES}. Found: {list(profiles)}"
        )

    return {
        profile_id: profiles[profile_id]
        for profile_id in EXPECTED_PROFILES
    }


def find_config_values(data, target_keys):
    """
    Recursively find configuration values by key.

    This supports sample-group settings whether they are stored at
    the top level or inside a nested configuration section.
    """

    found = {}

    if isinstance(data, dict):

        for key, value in data.items():

            normalized_key = str(key).lower()

            if normalized_key in target_keys:
                found[normalized_key] = value

            if isinstance(value, (dict, list)):
                found.update(
                    find_config_values(value, target_keys)
                )

    elif isinstance(data, list):

        for value in data:

            if isinstance(value, (dict, list)):
                found.update(
                    find_config_values(value, target_keys)
                )

    return found


def load_sample_groups(config: dict) -> dict:
    """
    Identify configured NTC and mock sample IDs.

    The function recognizes common configuration key variants.
    Samples not explicitly identified are classified as environmental.
    """

    possible_keys = {
        "ntc_samples",
        "ntc_sample_ids",
        "negative_control_samples",
        "mock_samples",
        "mock_sample_ids",
        "mock_community_samples",
    }

    values = find_config_values(config, possible_keys)

    ntc_samples = set()
    mock_samples = set()

    for key, value in values.items():

        if value is None:
            continue

        if isinstance(value, str):
            sample_ids = [value]

        elif isinstance(value, (list, tuple, set)):
            sample_ids = list(value)

        else:
            continue

        sample_ids = {
            str(sample_id)
            for sample_id in sample_ids
        }

        if "ntc" in key or "negative_control" in key:
            ntc_samples.update(sample_ids)

        elif "mock" in key:
            mock_samples.update(sample_ids)

    return {
        "ntc": ntc_samples,
        "mock": mock_samples,
    }


def classify_sample(sample_id: str, sample_groups: dict) -> str:
    """Classify a sample as NTC, mock, or environmental."""

    if sample_id in sample_groups["ntc"]:
        return "ntc"

    if sample_id in sample_groups["mock"]:
        return "mock"

    return "environmental"


# ============================================================
# INPUT FILE READING
# ============================================================


def read_feature_table(path: Path) -> pd.DataFrame:
    """
    Read a QIIME 2 exported feature table.

    QIIME 2 BIOM exports can begin with a metadata comment:
        # Constructed from biom file

    The actual tabular header follows:
        #OTU ID    sample_1    sample_2 ...

    Expected structure after parsing:
        rows = ASVs
        columns = samples
        first column = feature ID
    """

    if not path.exists():
        raise FileNotFoundError(
            f"Feature table not found: {path}"
        )

    # Detect and skip the optional BIOM export comment.
    with path.open("r", encoding="utf-8") as handle:
        first_line = handle.readline().strip()

    skiprows = (
        1
        if first_line.startswith("# Constructed from biom file")
        else 0
    )

    table = pd.read_csv(
        path,
        sep="\t",
        dtype={0: str},
        skiprows=skiprows,
    )

    if table.empty:
        raise ValueError(
            f"Feature table is empty: {path}"
        )

    feature_id_column = table.columns[0]

    if feature_id_column not in ("#OTU ID", "feature_id"):
        raise ValueError(
            f"Unexpected feature ID column '{feature_id_column}' "
            f"in feature table: {path}"
        )

    table = table.rename(
        columns={
            feature_id_column: "feature_id"
        }
    )

    table["feature_id"] = (
        table["feature_id"].astype(str)
    )

    if table["feature_id"].duplicated().any():
        duplicates = (
            table.loc[
                table["feature_id"].duplicated(keep=False),
                "feature_id",
            ]
            .value_counts()
            .head(20)
            .to_dict()
        )

        raise ValueError(
            f"Duplicate feature IDs in feature table: {path}. "
            f"Examples: {duplicates}"
        )

    table = table.set_index("feature_id")

    for column in table.columns:
        table[column] = pd.to_numeric(
            table[column],
            errors="raise",
        )

    if (table < 0).any().any():
        raise ValueError(
            f"Negative read counts found in feature table: {path}"
        )

    return table



def read_fasta_ids(path: Path) -> set:
    """Read sequence IDs from a FASTA file."""

    if not path.exists():
        raise FileNotFoundError(
            f"Representative sequence FASTA not found: {path}"
        )

    sequence_ids = set()

    with path.open("r", encoding="utf-8") as handle:

        for line in handle:

            line = line.strip()

            if line.startswith(">"):

                sequence_id = line[1:].split()[0]

                if sequence_id in sequence_ids:
                    raise ValueError(
                        "Duplicate representative sequence ID "
                        f"'{sequence_id}' in {path}"
                    )

                sequence_ids.add(sequence_id)

    if not sequence_ids:
        raise ValueError(
            f"No FASTA sequence IDs found in: {path}"
        )

    return sequence_ids


def read_denoising_stats(path: Path) -> pd.DataFrame:
    """Read exported QIIME 2 DADA2 denoising statistics."""

    if not path.exists():
        raise FileNotFoundError(
            f"Denoising statistics not found: {path}"
        )

    stats = pd.read_csv(
        path,
        sep="\t",
    )

    if stats.empty:
        raise ValueError(
            f"Denoising statistics file is empty: {path}"
        )

    sample_id_column = next(
        (
            column
            for column in stats.columns
            if str(column).lower() in {
                "sample-id",
                "sample_id",
                "sampleid",
            }
        ),
        None,
    )

    if sample_id_column is None:
        raise ValueError(
            "Could not identify a sample ID column in "
            f"denoising statistics: {path}"
        )

    stats = stats.rename(
        columns={sample_id_column: "sample_id"}
    )

    stats["sample_id"] = stats["sample_id"].astype(str)

    if stats["sample_id"].duplicated().any():
        raise ValueError(
            f"Duplicate sample IDs in denoising statistics: {path}"
        )

    return stats


# ============================================================
# INPUT VALIDATION
# ============================================================

def validate_run_inputs(
    marker: str,
    profile_id: str,
    table: pd.DataFrame,
    fasta_ids: set,
    stats: pd.DataFrame,
) -> list:
    """
    Validate feature table, FASTA, and denoising statistics.

    Validation results are recorded rather than silently ignored.
    A mismatch between the feature table and FASTA is treated as
    a fatal error because those files should describe the same
    representative sequence universe.
    """

    validation = []

    table_ids = set(table.index)
    table_samples = set(table.columns)
    stats_samples = set(stats["sample_id"])

    missing_from_fasta = table_ids - fasta_ids
    unexpected_in_fasta = fasta_ids - table_ids

    missing_stats_samples = table_samples - stats_samples
    unexpected_stats_samples = stats_samples - table_samples

    def add_check(check, observed, expected, passed, details=""):
        validation.append({
            "marker": marker,
            "profile_id": profile_id,
            "check": check,
            "observed": observed,
            "expected": expected,
            "passed": bool(passed),
            "details": details,
        })

    add_check(
        "feature_table_asv_count",
        len(table_ids),
        "> 0",
        len(table_ids) > 0,
    )

    add_check(
        "representative_sequence_count",
        len(fasta_ids),
        "> 0",
        len(fasta_ids) > 0,
    )

    add_check(
        "feature_table_fasta_asv_universe",
        len(table_ids & fasta_ids),
        len(table_ids),
        table_ids == fasta_ids,
        (
            f"Missing from FASTA: {len(missing_from_fasta)}; "
            f"unexpected in FASTA: {len(unexpected_in_fasta)}"
        ),
    )

    add_check(
        "denoising_stats_sample_coverage",
        len(table_samples & stats_samples),
        len(table_samples),
        table_samples.issubset(stats_samples),
        (
            f"Missing stats samples: {len(missing_stats_samples)}; "
            f"unexpected stats samples: {len(unexpected_stats_samples)}"
        ),
    )

    add_check(
        "feature_table_sample_count",
        len(table_samples),
        "> 0",
        len(table_samples) > 0,
    )

    add_check(
        "feature_table_read_count",
        int(table.to_numpy().sum()),
        "> 0",
        int(table.to_numpy().sum()) > 0,
    )

    if table_ids != fasta_ids:
        raise ValueError(
            f"{marker}/{profile_id}: feature table and FASTA "
            "contain different ASV universes. "
            f"Missing from FASTA: {len(missing_from_fasta)}; "
            f"unexpected in FASTA: {len(unexpected_in_fasta)}."
        )

    if not table_samples.issubset(stats_samples):
        raise ValueError(
            f"{marker}/{profile_id}: denoising statistics do not "
            "contain all feature-table samples. "
            f"Missing samples: {sorted(missing_stats_samples)}"
        )

    return validation


# ============================================================
# DADA2 STATISTICS
# ============================================================

def identify_numeric_stats(stats: pd.DataFrame) -> list:
    """Identify numeric denoising-statistics columns."""

    numeric_columns = []

    for column in stats.columns:

        if column == "sample_id":
            continue

        converted = pd.to_numeric(
            stats[column],
            errors="coerce",
        )

        if converted.notna().any():
            numeric_columns.append(column)

    return numeric_columns


def summarize_denoising_stats(
    marker: str,
    profile_id: str,
    stats: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Produce sample-level and profile-level DADA2 statistics.

    Numeric columns are retained dynamically so the evaluator
    does not depend on a fixed QIIME 2 export column set.
    """

    numeric_columns = identify_numeric_stats(stats)

    sample_stats = stats.copy()

    for column in numeric_columns:
        sample_stats[column] = pd.to_numeric(
            sample_stats[column],
            errors="coerce",
        )

    sample_stats.insert(0, "profile_id", profile_id)
    sample_stats.insert(0, "marker", marker)

    summary_rows = []

    for column in numeric_columns:

        values = sample_stats[column].dropna()

        summary_rows.append({
            "marker": marker,
            "profile_id": profile_id,
            "metric": column,
            "sample_count": len(values),
            "total": values.sum(),
            "mean": values.mean(),
            "median": values.median(),
            "minimum": values.min(),
            "maximum": values.max(),
        })

    return (
        sample_stats,
        pd.DataFrame(summary_rows),
    )


# ============================================================
# RUN-LEVEL EVALUATION
# ============================================================

def evaluate_one_profile(
    marker: str,
    profile_id: str,
    dada2_config: dict,
    table: pd.DataFrame,
    fasta_ids: set,
    stats: pd.DataFrame,
    sample_groups: dict,
) -> tuple[dict, pd.DataFrame, pd.DataFrame]:
    """Calculate DADA2 metrics for one marker/profile combination."""

    sample_ids = list(table.columns)

    sample_reads = table.sum(axis=0)
    sample_richness = (table > 0).sum(axis=0)

    total_reads = int(table.to_numpy().sum())
    total_asvs = int(len(table))

    samples_with_reads = int((sample_reads > 0).sum())

    asv_prevalence = (table > 0).sum(axis=1)

    prevalence_summary = pd.DataFrame({
        "marker": marker,
        "profile_id": profile_id,
        "feature_id": table.index.astype(str),
        "prevalence": asv_prevalence.values,
        "total_reads": table.sum(axis=1).values,
    })

    sample_metrics = pd.DataFrame({
        "marker": marker,
        "profile_id": profile_id,
        "sample_id": sample_ids,
        "sample_class": [
            classify_sample(sample_id, sample_groups)
            for sample_id in sample_ids
        ],
        "total_reads": sample_reads.values,
        "asv_richness": sample_richness.values,
    })

    summary = {
        "marker": marker,
        "profile_id": profile_id,

        "max_ee_f": dada2_config.get("max_ee_f"),
        "max_ee_r": dada2_config.get("max_ee_r"),
        "trunc_q": dada2_config.get("trunc_q"),

        "asv_count": total_asvs,
        "fasta_asv_count": len(fasta_ids),
        "total_reads": total_reads,
        "sample_count": len(sample_ids),
        "samples_with_reads": samples_with_reads,
        "samples_without_reads": len(sample_ids) - samples_with_reads,

        "mean_sample_reads": float(sample_reads.mean()),
        "median_sample_reads": float(sample_reads.median()),

        "mean_sample_asv_richness": float(sample_richness.mean()),
        "median_sample_asv_richness": float(sample_richness.median()),

        "mean_asv_prevalence": float(asv_prevalence.mean()),
        "median_asv_prevalence": float(asv_prevalence.median()),

        "asvs_present_in_one_sample": int((asv_prevalence == 1).sum()),
        "asvs_present_in_multiple_samples": int((asv_prevalence > 1).sum()),
        "asvs_present_in_all_samples": int(
            (asv_prevalence == len(sample_ids)).sum()
        ),
    }

    return summary, sample_metrics, prevalence_summary


# ============================================================
# PAIRWISE PROFILE COMPARISONS
# ============================================================

def compare_profiles(
    marker: str,
    tables: dict,
    sample_metrics: dict,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """
    Compare all pairs of stringency profiles.

    Comparisons include:
        - Shared ASVs
        - ASVs unique to each profile
        - Jaccard similarity
        - Read-count differences
        - Per-sample richness differences
        - Per-sample read-count differences
    """

    pairwise_rows = []
    sample_comparison_rows = []

    for profile_a, profile_b in itertools.combinations(
        EXPECTED_PROFILES,
        2,
    ):

        table_a = tables[profile_a]
        table_b = tables[profile_b]

        asvs_a = set(table_a.index)
        asvs_b = set(table_b.index)

        shared = asvs_a & asvs_b
        unique_a = asvs_a - asvs_b
        unique_b = asvs_b - asvs_a
        union = asvs_a | asvs_b

        jaccard = (
            len(shared) / len(union)
            if union
            else np.nan
        )

        reads_a = int(table_a.to_numpy().sum())
        reads_b = int(table_b.to_numpy().sum())

        pairwise_rows.append({
            "marker": marker,
            "profile_a": profile_a,
            "profile_b": profile_b,

            "asvs_a": len(asvs_a),
            "asvs_b": len(asvs_b),
            "shared_asvs": len(shared),
            "unique_to_a": len(unique_a),
            "unique_to_b": len(unique_b),
            "union_asvs": len(union),

            "jaccard_similarity": jaccard,

            "reads_a": reads_a,
            "reads_b": reads_b,
            "read_difference_b_minus_a": reads_b - reads_a,

            "asv_difference_b_minus_a": len(asvs_b) - len(asvs_a),
        })

        metrics_a = sample_metrics[profile_a].set_index("sample_id")
        metrics_b = sample_metrics[profile_b].set_index("sample_id")

        common_samples = sorted(
            set(metrics_a.index) & set(metrics_b.index)
        )

        for sample_id in common_samples:

            row_a = metrics_a.loc[sample_id]
            row_b = metrics_b.loc[sample_id]

            sample_comparison_rows.append({
                "marker": marker,
                "profile_a": profile_a,
                "profile_b": profile_b,
                "sample_id": sample_id,
                "sample_class": row_a["sample_class"],

                "reads_a": row_a["total_reads"],
                "reads_b": row_b["total_reads"],
                "read_difference_b_minus_a": (
                    row_b["total_reads"] - row_a["total_reads"]
                ),

                "richness_a": row_a["asv_richness"],
                "richness_b": row_b["asv_richness"],
                "richness_difference_b_minus_a": (
                    row_b["asv_richness"] - row_a["asv_richness"]
                ),
            })

    return (
        pd.DataFrame(pairwise_rows),
        pd.DataFrame(sample_comparison_rows),
    )


# ============================================================
# PLOTTING
# ============================================================

def make_plots(
    marker: str,
    run_summary: pd.DataFrame,
    sample_metrics: pd.DataFrame,
    pairwise_comparison: pd.DataFrame,
    plot_dir: Path,
) -> None:
    """Generate marker-specific DADA2 evaluation plots."""

    plot_dir.mkdir(parents=True, exist_ok=True)

    profile_order = EXPECTED_PROFILES

    summary = (
        run_summary
        .set_index("profile_id")
        .reindex(profile_order)
    )

    # --------------------------------------------------------
    # ASV COUNTS
    # --------------------------------------------------------

    fig, ax = plt.subplots(figsize=(8, 5))

    ax.bar(
        profile_order,
        summary["asv_count"],
    )

    ax.set_title(f"{marker}: DADA2 ASV recovery")
    ax.set_xlabel("Stringency profile")
    ax.set_ylabel("Number of ASVs")

    fig.tight_layout()
    fig.savefig(
        plot_dir / "asv_counts.png",
        dpi=300,
    )
    plt.close(fig)

    # --------------------------------------------------------
    # TOTAL READS
    # --------------------------------------------------------

    fig, ax = plt.subplots(figsize=(8, 5))

    ax.bar(
        profile_order,
        summary["total_reads"],
    )

    ax.set_title(f"{marker}: Total retained reads")
    ax.set_xlabel("Stringency profile")
    ax.set_ylabel("Total reads")

    fig.tight_layout()
    fig.savefig(
        plot_dir / "total_reads.png",
        dpi=300,
    )
    plt.close(fig)

    # --------------------------------------------------------
    # SAMPLE ASV RICHNESS
    # --------------------------------------------------------

    fig, ax = plt.subplots(figsize=(9, 5))

    richness_groups = [
        sample_metrics.loc[
            sample_metrics["profile_id"] == profile_id,
            "asv_richness",
        ].dropna().values
        for profile_id in profile_order
    ]

    ax.boxplot(
        richness_groups,
        tick_labels=profile_order,
        showfliers=True,
    )

    ax.set_title(f"{marker}: Per-sample ASV richness")
    ax.set_xlabel("Stringency profile")
    ax.set_ylabel("ASV richness")

    fig.tight_layout()
    fig.savefig(
        plot_dir / "sample_asv_richness.png",
        dpi=300,
    )
    plt.close(fig)

    # --------------------------------------------------------
    # SAMPLE READ COUNTS
    # --------------------------------------------------------

    fig, ax = plt.subplots(figsize=(9, 5))

    read_groups = [
        sample_metrics.loc[
            sample_metrics["profile_id"] == profile_id,
            "total_reads",
        ].dropna().values
        for profile_id in profile_order
    ]

    ax.boxplot(
        read_groups,
        tick_labels=profile_order,
        showfliers=True,
    )

    ax.set_title(f"{marker}: Per-sample retained reads")
    ax.set_xlabel("Stringency profile")
    ax.set_ylabel("Read count")

    fig.tight_layout()
    fig.savefig(
        plot_dir / "sample_read_counts.png",
        dpi=300,
    )
    plt.close(fig)

    # --------------------------------------------------------
    # PROFILE SIMILARITY
    # --------------------------------------------------------

    fig, ax = plt.subplots(figsize=(8, 5))

    pair_labels = [
        f"{row.profile_a} vs. {row.profile_b}"
        for row in pairwise_comparison.itertuples()
    ]

    ax.bar(
        pair_labels,
        pairwise_comparison["jaccard_similarity"],
    )

    ax.set_ylim(0, 1)
    ax.set_title(f"{marker}: Pairwise ASV Jaccard similarity")
    ax.set_xlabel("Profile comparison")
    ax.set_ylabel("Jaccard similarity")

    ax.tick_params(
        axis="x",
        rotation=25,
    )

    fig.tight_layout()
    fig.savefig(
        plot_dir / "profile_similarity.png",
        dpi=300,
    )
    plt.close(fig)


# ============================================================
# OUTPUT
# ============================================================

def write_csv(data: pd.DataFrame, path: Path) -> None:
    """Write a CSV file, including headers for empty results."""

    path.parent.mkdir(parents=True, exist_ok=True)
    data.to_csv(path, index=False)


def write_evaluation_metadata(
    outdir: Path,
    marker: str,
    profiles: dict,
) -> None:
    """Write a record of the evaluation configuration."""

    metadata = {
        "marker": marker,
        "profiles": profiles,
        "evaluation_type": "stringency_dada2",
        "profile_order": EXPECTED_PROFILES,
        "interpretation": (
            "Comparisons represent complete DADA2 profile effects. "
            "They do not isolate individual parameter effects."
        ),
    }

    with (outdir / "evaluation_metadata.json").open(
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
            "Evaluate DADA2 outcomes across stringency profiles."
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
    logging.info("STRINGENCY DADA2 EVALUATION")
    logging.info("=" * 70)
    logging.info("Marker: %s", marker)
    logging.info("Results root: %s", results_root)
    logging.info("Output directory: %s", outdir)

    # --------------------------------------------------------
    # LOAD CONFIGURATION
    # --------------------------------------------------------

    config = load_yaml(args.config)

    profiles = load_stringency_profiles(
        args.experiments
    )

    sample_groups = load_sample_groups(config)

    logging.info(
        "Configured profiles: %s",
        list(profiles),
    )

    logging.info(
        "Configured NTC samples: %s",
        sorted(sample_groups["ntc"]),
    )

    logging.info(
        "Configured mock samples: %s",
        sorted(sample_groups["mock"]),
    )

    # --------------------------------------------------------
    # LOAD AND EVALUATE EACH PROFILE
    # --------------------------------------------------------

    run_rows = []
    sample_metric_frames = []
    prevalence_frames = []
    validation_rows = []
    denoising_sample_frames = []
    denoising_summary_frames = []

    tables = {}
    sample_metrics_by_profile = {}

    for profile_id in EXPECTED_PROFILES:

        logging.info("-" * 70)
        logging.info("Evaluating profile: %s", profile_id)

        profile_root = (
            results_root
            / "stringency"
            / "exports"
            / "dada2"
            / marker
            / profile_id
        )

        feature_table_path = (
            profile_root / FEATURE_TABLE_RELATIVE_PATH
        )

        fasta_path = (
            profile_root / REP_SEQS_RELATIVE_PATH
        )

        stats_path = (
            profile_root / DENOISING_STATS_RELATIVE_PATH
        )

        logging.info(
            "Feature table: %s",
            feature_table_path,
        )

        logging.info(
            "Representative sequences: %s",
            fasta_path,
        )

        logging.info(
            "Denoising statistics: %s",
            stats_path,
        )

        table = read_feature_table(
            feature_table_path
        )

        fasta_ids = read_fasta_ids(
            fasta_path
        )

        stats = read_denoising_stats(
            stats_path
        )

        validation_rows.extend(
            validate_run_inputs(
                marker=marker,
                profile_id=profile_id,
                table=table,
                fasta_ids=fasta_ids,
                stats=stats,
            )
        )

        summary, sample_metrics, prevalence = evaluate_one_profile(
            marker=marker,
            profile_id=profile_id,
            dada2_config=profiles[profile_id],
            table=table,
            fasta_ids=fasta_ids,
            stats=stats,
            sample_groups=sample_groups,
        )

        denoising_samples, denoising_summary = (
            summarize_denoising_stats(
                marker=marker,
                profile_id=profile_id,
                stats=stats,
            )
        )

        run_rows.append(summary)

        sample_metric_frames.append(
            sample_metrics
        )

        prevalence_frames.append(
            prevalence
        )

        denoising_sample_frames.append(
            denoising_samples
        )

        denoising_summary_frames.append(
            denoising_summary
        )

        tables[profile_id] = table

        sample_metrics_by_profile[profile_id] = (
            sample_metrics
        )

        logging.info(
            "%s: %s ASVs; %s reads; %s samples",
            profile_id,
            summary["asv_count"],
            summary["total_reads"],
            summary["sample_count"],
        )

    validate_profile_sample_universes(
        marker=marker,
        tables=tables,
    )
    # --------------------------------------------------------
    # COMBINE PROFILE RESULTS
    # --------------------------------------------------------

    run_summary = pd.DataFrame(run_rows)

    sample_metrics = pd.concat(
        sample_metric_frames,
        ignore_index=True,
    )

    asv_prevalence = pd.concat(
        prevalence_frames,
        ignore_index=True,
    )

    input_validation = pd.DataFrame(
        validation_rows
    )

    denoising_stats_samples = pd.concat(
        denoising_sample_frames,
        ignore_index=True,
    )

    denoising_stats_summary = pd.concat(
        denoising_summary_frames,
        ignore_index=True,
    )

    # --------------------------------------------------------
    # PAIRWISE COMPARISONS
    # --------------------------------------------------------

    (
        pairwise_comparison,
        sample_comparison,
    ) = compare_profiles(
        marker=marker,
        tables=tables,
        sample_metrics=sample_metrics_by_profile,
    )

    # --------------------------------------------------------
    # WRITE TABLES
    # --------------------------------------------------------

    write_csv(
        run_summary,
        outdir / "run_summary.csv",
    )

    write_csv(
        sample_metrics,
        outdir / "sample_metrics.csv",
    )

    write_csv(
        asv_prevalence,
        outdir / "asv_prevalence.csv",
    )

    write_csv(
        input_validation,
        outdir / "input_validation.csv",
    )

    write_csv(
        pairwise_comparison,
        outdir / "pairwise_config_comparison.csv",
    )

    write_csv(
        sample_comparison,
        outdir / "sample_config_comparison.csv",
    )

    write_csv(
        denoising_stats_samples,
        outdir / "denoising_stats_by_sample.csv",
    )

    write_csv(
        denoising_stats_summary,
        outdir / "denoising_stats_summary.csv",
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
        sample_metrics=sample_metrics,
        pairwise_comparison=pairwise_comparison,
        plot_dir=outdir / "plots",
    )

    # --------------------------------------------------------
    # FINAL SUMMARY
    # --------------------------------------------------------

    logging.info("=" * 70)
    logging.info("STRINGENCY DADA2 EVALUATION COMPLETE")
    logging.info("=" * 70)

    logging.info(
        "\n%s",
        run_summary[
            [
                "profile_id",
                "asv_count",
                "total_reads",
                "mean_sample_asv_richness",
            ]
        ].to_string(index=False),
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
            "Stringency DADA2 evaluation failed."
        )

        raise
