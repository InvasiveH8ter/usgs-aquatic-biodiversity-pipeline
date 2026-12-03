#!/usr/bin/env python3

"""
Visualize BLAST retrieval-depth effects.

Inputs
------
Synthesis tables from:
    results/synthesis/blast_retrieval/

Optional evaluation tables from:
    results/evaluation/blast_retrieval/

Outputs
-------
    retrieval_depth_overview.png
    asv_retrieval_response.png
    best_hit_stability.png
    visualization_manifest.tsv
    visualization_report.txt

The script visualizes the consequences of changing BLAST max_target_seqs.
It does not infer taxonomic assignments from BLAST reference titles, and it
does not treat the observed union of retrieved references as a complete
reference-database universe.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from datetime import datetime

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter


# ------------------------------------------------------------
# Configuration
# ------------------------------------------------------------

MARKERS = ["COI", "ND1"]

RETRIEVAL_ORDER = [
    "baseline",
    "max_targets_1000",
    "max_targets_5000",
]

RETRIEVAL_LABELS = {
    "baseline": "500",
    "max_targets_1000": "1,000",
    "max_targets_5000": "5,000",
}

COMPARISON_ORDER = [
    "consecutive",
    "baseline_to_depth",
]

REQUIRED_SYNTHESIS_FILES = [
    "retrieval_summary_integrated.tsv",
    "reference_recovery_summary.tsv",
    "first_pair_recovery_summary.tsv",
    "asv_retrieval_effects.tsv",
    "best_hit_stability_summary.tsv",
    "retrieval_completeness_assessment.tsv",
    "synthesis_validation.tsv",
]

FIGURE_FILES = [
    "retrieval_depth_overview.png",
    "asv_retrieval_response.png",
    "best_hit_stability.png",
]


# ------------------------------------------------------------
# Argument parsing
# ------------------------------------------------------------

def parse_args():
    parser = argparse.ArgumentParser(
        description="Visualize BLAST retrieval-depth synthesis results."
    )

    parser.add_argument(
        "--synthesis-dir",
        required=True,
        type=Path,
        help="BLAST retrieval synthesis directory.",
    )

    parser.add_argument(
        "--evaluation-dir",
        required=False,
        type=Path,
        default=None,
        help="Optional BLAST retrieval evaluation directory.",
    )

    parser.add_argument(
        "--output-dir",
        required=True,
        type=Path,
        help="Visualization output directory.",
    )

    return parser.parse_args()


# ------------------------------------------------------------
# General utilities
# ------------------------------------------------------------

def print_section(title: str):
    print("\n" + "=" * 100)
    print(title)
    print("=" * 100)


def read_table(path: Path) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(f"Required input file not found: {path}")

    return pd.read_csv(path, sep="\t")


def require_columns(
    df: pd.DataFrame,
    columns: list[str],
    table_name: str,
):
    missing = sorted(set(columns) - set(df.columns))

    if missing:
        raise ValueError(
            f"{table_name} is missing required columns: {missing}"
        )


def save_figure(fig, path: Path):
    fig.savefig(
        path,
        dpi=300,
        bbox_inches="tight",
        facecolor="white",
    )

    plt.close(fig)

    print(f"Created figure: {path.name}")


def format_marker_axis(ax):
    ax.set_xticks(range(len(MARKERS)))
    ax.set_xticklabels(MARKERS)


def ordered_retrieval_data(df: pd.DataFrame) -> pd.DataFrame:
    result = df.copy()

    result["retrieval_id"] = pd.Categorical(
        result["retrieval_id"],
        categories=RETRIEVAL_ORDER,
        ordered=True,
    )

    return result.sort_values(
        ["marker", "retrieval_id"]
    )


def add_value_labels(ax, bars, formatter=None):
    for bar in bars:
        value = bar.get_height()

        if pd.isna(value):
            continue

        if formatter is None:
            label = f"{value:,.0f}"
        else:
            label = formatter(value)

        ax.annotate(
            label,
            xy=(
                bar.get_x() + bar.get_width() / 2,
                value,
            ),
            xytext=(0, 4),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=8,
        )


def validate_marker_coverage(df: pd.DataFrame, table_name: str):
    observed = set(df["marker"].dropna().unique())
    expected = set(MARKERS)

    if observed != expected:
        raise ValueError(
            f"{table_name} marker coverage differs from expectation. "
            f"Expected={sorted(expected)}, observed={sorted(observed)}"
        )


# ------------------------------------------------------------
# Input loading and validation
# ------------------------------------------------------------

def load_inputs(synthesis_dir: Path):
    print_section("LOADING BLAST RETRIEVAL SYNTHESIS TABLES")

    tables = {}

    for filename in REQUIRED_SYNTHESIS_FILES:
        path = synthesis_dir / filename
        tables[filename] = read_table(path)

        print(
            f"{filename:<45} "
            f"{len(tables[filename]):>12,} rows"
        )

    # --------------------------------------------------------
    # Required schema checks
    # --------------------------------------------------------

    require_columns(
        tables["retrieval_summary_integrated.tsv"],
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
        ],
        "retrieval_summary_integrated.tsv",
    )

    require_columns(
        tables["reference_recovery_summary.tsv"],
        [
            "marker",
            "retrieval_id",
            "max_target_seqs",
            "observed_union_query_subject_pairs",
            "recovered_query_subject_pairs",
            "proportion_of_observed_union_pairs_recovered",
            "recovered_unique_subject_accessions",
            "asvs_with_recovered_references",
            "query_asvs",
            "retrieval_completeness_assessable",
        ],
        "reference_recovery_summary.tsv",
    )

    require_columns(
        tables["first_pair_recovery_summary.tsv"],
        [
            "marker",
            "first_retrieval_id",
            "first_max_target_seqs",
            "new_query_subject_pairs_first_recovered",
            "proportion_of_observed_union_pairs_first_recovered",
            "cumulative_observed_union_pairs_recovered",
            "total_pairs_in_observed_union",
        ],
        "first_pair_recovery_summary.tsv",
    )

    require_columns(
        tables["asv_retrieval_effects.tsv"],
        [
            "marker",
            "qseqid",
            "retrieval_id",
            "max_target_seqs",
            "unique_subjects_retrieved",
            "unique_subjects_difference_vs_baseline",
            "query_subject_pairs_added_vs_previous_depth",
            "query_subject_pairs_lost_vs_previous_depth",
            "proportion_of_retrieval_cap_filled",
            "at_retrieval_cap",
        ],
        "asv_retrieval_effects.tsv",
    )

    require_columns(
        tables["best_hit_stability_summary.tsv"],
        [
            "marker",
            "comparison_type",
            "retrieval_id_from",
            "retrieval_id_to",
            "asvs_compared",
            "asvs_with_identical_best_subject_sets",
            "asvs_with_changed_best_subject_sets",
            "proportion_identical_best_subject_sets",
            "mean_maximum_bitscore_change",
            "median_maximum_bitscore_change",
        ],
        "best_hit_stability_summary.tsv",
    )

    require_columns(
        tables["retrieval_completeness_assessment.tsv"],
        [
            "marker",
            "retrieval_id",
            "max_target_seqs",
            "proportion_asvs_at_cap_from_asv_table",
            "proportion_of_observed_union_pairs_recovered",
            "reference_completeness_assessable",
            "completeness_interpretation",
        ],
        "retrieval_completeness_assessment.tsv",
    )

    require_columns(
        tables["synthesis_validation.tsv"],
        [
            "check",
            "status",
            "details",
        ],
        "synthesis_validation.tsv",
    )

    # --------------------------------------------------------
    # Marker coverage checks
    # --------------------------------------------------------

    for filename in [
        "retrieval_summary_integrated.tsv",
        "reference_recovery_summary.tsv",
        "first_pair_recovery_summary.tsv",
        "asv_retrieval_effects.tsv",
        "best_hit_stability_summary.tsv",
        "retrieval_completeness_assessment.tsv",
    ]:
        validate_marker_coverage(
            tables[filename],
            filename,
        )

    # --------------------------------------------------------
    # Retrieval configuration checks
    # --------------------------------------------------------

    retrieval_summary = tables["retrieval_summary_integrated.tsv"]

    for marker in MARKERS:
        marker_data = retrieval_summary[
            retrieval_summary["marker"] == marker
        ]

        observed = set(marker_data["retrieval_id"].astype(str))

        if observed != set(RETRIEVAL_ORDER):
            raise ValueError(
                f"{marker} retrieval configurations differ from expectation. "
                f"Observed={sorted(observed)}"
            )

    # --------------------------------------------------------
    # Synthesis validation checks
    # --------------------------------------------------------

    validation = tables["synthesis_validation.tsv"]

    failed = validation[
        validation["status"].astype(str).str.upper() != "PASS"
    ]

    if not failed.empty:
        print("\nWARNING: Synthesis validation contains non-PASS checks.")
        print(failed.to_string(index=False))

    return tables


# ------------------------------------------------------------
# Figure 1: Retrieval-depth overview
# ------------------------------------------------------------

def plot_retrieval_depth_overview(
    tables: dict[str, pd.DataFrame],
    output_dir: Path,
):
    print_section("FIGURE 1: RETRIEVAL-DEPTH OVERVIEW")

    retrieval = ordered_retrieval_data(
        tables["retrieval_summary_integrated.tsv"]
    )

    recovery = ordered_retrieval_data(
        tables["reference_recovery_summary.tsv"]
    )

    first_recovery = tables["first_pair_recovery_summary.tsv"].copy()

    completeness = ordered_retrieval_data(
        tables["retrieval_completeness_assessment.tsv"]
    )

    fig, axes = plt.subplots(
        2,
        2,
        figsize=(13, 9),
    )

    fig.suptitle(
        "BLAST retrieval-depth effects",
        fontsize=16,
        fontweight="bold",
        y=1.02,
    )

    x = np.arange(len(RETRIEVAL_ORDER))

    # --------------------------------------------------------
    # Panel A: Unique reference accessions
    # --------------------------------------------------------

    ax = axes[0, 0]

    for marker in MARKERS:
        subset = retrieval[
            retrieval["marker"] == marker
        ].sort_values("retrieval_id")

        ax.plot(
            x,
            subset["unique_reference_sequences"],
            marker="o",
            linewidth=2,
            markersize=6,
            label=marker,
        )

    ax.set_title("Unique reference accessions retrieved")
    ax.set_xlabel("Maximum targets per ASV")
    ax.set_ylabel("Unique reference accessions")
    ax.set_xticks(x)
    ax.set_xticklabels(
        [RETRIEVAL_LABELS[value] for value in RETRIEVAL_ORDER]
    )
    ax.grid(axis="y", alpha=0.3)
    ax.legend(title="Marker")

    # --------------------------------------------------------
    # Panel B: Observed-union query-subject pair recovery
    # --------------------------------------------------------

    ax = axes[0, 1]

    for marker in MARKERS:
        subset = recovery[
            recovery["marker"] == marker
        ].sort_values("retrieval_id")

        ax.plot(
            x,
            subset["proportion_of_observed_union_pairs_recovered"],
            marker="o",
            linewidth=2,
            markersize=6,
            label=marker,
        )

    ax.set_title("Observed-union query–subject pairs recovered")
    ax.set_xlabel("Maximum targets per ASV")
    ax.set_ylabel("Proportion of observed union recovered")
    ax.set_xticks(x)
    ax.set_xticklabels(
        [RETRIEVAL_LABELS[value] for value in RETRIEVAL_ORDER]
    )
    ax.set_ylim(0, 1.05)
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.grid(axis="y", alpha=0.3)
    ax.legend(title="Marker")

    # --------------------------------------------------------
    # Panel C: First recovery contribution by depth
    # --------------------------------------------------------

    ax = axes[1, 0]

    width = 0.35

    first_depth_order = [
        "baseline",
        "max_targets_1000",
        "max_targets_5000",
    ]

    depth_labels = [
        "500",
        "1,000",
        "5,000",
    ]

    for marker_index, marker in enumerate(MARKERS):
        subset = first_recovery[
            first_recovery["marker"] == marker
        ].copy()

        subset["first_retrieval_id"] = pd.Categorical(
            subset["first_retrieval_id"],
            categories=first_depth_order,
            ordered=True,
        )

        subset = subset.sort_values("first_retrieval_id")

        values = (
            subset[
                "proportion_of_observed_union_pairs_first_recovered"
            ]
            .to_numpy()
        )

        positions = (
            x
            + (marker_index - 0.5) * width
        )

        bars = ax.bar(
            positions,
            values,
            width=width,
            label=marker,
        )

        add_value_labels(
            ax,
            bars,
            formatter=lambda value: f"{value:.0%}",
        )

    ax.set_title("New query–subject pairs first recovered at each depth")
    ax.set_xlabel("Maximum targets per ASV")
    ax.set_ylabel("Share of observed union")
    ax.set_xticks(x)
    ax.set_xticklabels(depth_labels)
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.set_ylim(0, 1.15)
    ax.grid(axis="y", alpha=0.3)
    ax.legend(title="Marker")

    # --------------------------------------------------------
    # Panel D: ASVs reaching retrieval cap
    # --------------------------------------------------------

    ax = axes[1, 1]

    for marker in MARKERS:
        subset = completeness[
            completeness["marker"] == marker
        ].sort_values("retrieval_id")

        ax.plot(
            x,
            subset["proportion_asvs_at_cap_from_asv_table"],
            marker="o",
            linewidth=2,
            markersize=6,
            label=marker,
        )

    ax.set_title("ASVs reaching the configured retrieval cap")
    ax.set_xlabel("Maximum targets per ASV")
    ax.set_ylabel("Proportion of ASVs at cap")
    ax.set_xticks(x)
    ax.set_xticklabels(
        [RETRIEVAL_LABELS[value] for value in RETRIEVAL_ORDER]
    )
    ax.set_ylim(0, 1.05)
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.grid(axis="y", alpha=0.3)
    ax.legend(title="Marker")

    fig.tight_layout()

    save_figure(
        fig,
        output_dir / "retrieval_depth_overview.png",
    )


# ------------------------------------------------------------
# Figure 2: Per-ASV retrieval response
# ------------------------------------------------------------

def plot_asv_retrieval_response(
    tables: dict[str, pd.DataFrame],
    output_dir: Path,
):
    print_section("FIGURE 2: PER-ASV RETRIEVAL RESPONSE")

    df = tables["asv_retrieval_effects.tsv"].copy()

    df["retrieval_id"] = pd.Categorical(
        df["retrieval_id"],
        categories=[
            "max_targets_1000",
            "max_targets_5000",
        ],
        ordered=True,
    )

    fig, axes = plt.subplots(
        2,
        2,
        figsize=(13, 9),
    )

    fig.suptitle(
        "Per-ASV response to increased BLAST retrieval depth",
        fontsize=16,
        fontweight="bold",
        y=1.02,
    )

    treatment_order = [
        "max_targets_1000",
        "max_targets_5000",
    ]

    treatment_labels = [
        "1,000 vs 500",
        "5,000 vs 500",
    ]

    # --------------------------------------------------------
    # Panel A: Additional unique subjects relative to baseline
    # --------------------------------------------------------

    ax = axes[0, 0]

    positions = []
    values = []
    labels = []

    for marker_index, marker in enumerate(MARKERS):
        for treatment_index, retrieval_id in enumerate(treatment_order):
            subset = df[
                (df["marker"] == marker)
                & (df["retrieval_id"] == retrieval_id)
            ]

            offset = (
                marker_index * 3
                + treatment_index
            )

            positions.append(offset)
            values.append(
                subset["unique_subjects_difference_vs_baseline"]
                .dropna()
                .to_numpy()
            )
            labels.append(
                f"{marker}\n{treatment_labels[treatment_index]}"
            )

    bp = ax.boxplot(
        values,
        positions=positions,
        widths=0.65,
        patch_artist=False,
        showfliers=False,
    )

    ax.set_title("Additional unique subjects per ASV vs baseline")
    ax.set_ylabel("Additional unique subjects")
    ax.set_xticks(positions)
    ax.set_xticklabels(labels, fontsize=8)
    ax.grid(axis="y", alpha=0.3)

    # --------------------------------------------------------
    # Panel B: New query-subject pairs vs previous depth
    # --------------------------------------------------------

    ax = axes[0, 1]

    positions = []
    values = []
    labels = []

    for marker_index, marker in enumerate(MARKERS):
        for treatment_index, retrieval_id in enumerate(treatment_order):
            subset = df[
                (df["marker"] == marker)
                & (df["retrieval_id"] == retrieval_id)
            ]

            offset = (
                marker_index * 3
                + treatment_index
            )

            positions.append(offset)
            values.append(
                subset[
                    "query_subject_pairs_added_vs_previous_depth"
                ]
                .dropna()
                .to_numpy()
            )
            labels.append(
                f"{marker}\n{treatment_labels[treatment_index]}"
            )

    ax.boxplot(
        values,
        positions=positions,
        widths=0.65,
        showfliers=False,
    )

    ax.set_title("New query–subject pairs per ASV vs previous depth")
    ax.set_ylabel("New query–subject pairs")
    ax.set_xticks(positions)
    ax.set_xticklabels(labels, fontsize=8)
    ax.grid(axis="y", alpha=0.3)

    # --------------------------------------------------------
    # Panel C: Proportion of retrieval cap filled
    # --------------------------------------------------------

    ax = axes[1, 0]

    positions = []
    values = []
    labels = []

    for marker_index, marker in enumerate(MARKERS):
        for treatment_index, retrieval_id in enumerate(treatment_order):
            subset = df[
                (df["marker"] == marker)
                & (df["retrieval_id"] == retrieval_id)
            ]

            offset = (
                marker_index * 3
                + treatment_index
            )

            positions.append(offset)
            values.append(
                subset["proportion_of_retrieval_cap_filled"]
                .dropna()
                .to_numpy()
            )
            labels.append(
                f"{marker}\n{treatment_labels[treatment_index]}"
            )

    ax.boxplot(
        values,
        positions=positions,
        widths=0.65,
        showfliers=False,
    )

    ax.set_title("Proportion of configured retrieval cap filled")
    ax.set_ylabel("Proportion of retrieval cap")
    ax.set_ylim(0, 1.05)
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.set_xticks(positions)
    ax.set_xticklabels(labels, fontsize=8)
    ax.grid(axis="y", alpha=0.3)

    # --------------------------------------------------------
    # Panel D: ASVs with identical query-subject sets
    # --------------------------------------------------------

    ax = axes[1, 1]

    summary = (
        df.groupby(
            ["marker", "retrieval_id"],
            observed=True,
        )
        .agg(
            asvs_compared=("qseqid", "nunique"),
            identical_sets=(
                "query_subject_pair_sets_identical_to_previous_depth",
                "sum",
            ),
        )
        .reset_index()
    )

    summary["proportion_identical"] = (
        summary["identical_sets"]
        / summary["asvs_compared"]
    )

    width = 0.35
    x = np.arange(len(treatment_order))

    for marker_index, marker in enumerate(MARKERS):
        subset = summary[
            summary["marker"] == marker
        ].set_index("retrieval_id").reindex(treatment_order)

        positions = (
            x
            + (marker_index - 0.5) * width
        )

        bars = ax.bar(
            positions,
            subset["proportion_identical"],
            width=width,
            label=marker,
        )

        add_value_labels(
            ax,
            bars,
            formatter=lambda value: f"{value:.0%}",
        )

    ax.set_title("ASVs with identical query–subject sets")
    ax.set_xlabel("Comparison with previous retrieval depth")
    ax.set_ylabel("Proportion of ASVs with identical sets")
    ax.set_xticks(x)
    ax.set_xticklabels(treatment_labels)
    ax.set_ylim(0, 1.15)
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.grid(axis="y", alpha=0.3)
    ax.legend(title="Marker")

    fig.tight_layout()

    save_figure(
        fig,
        output_dir / "asv_retrieval_response.png",
    )


# ------------------------------------------------------------
# Figure 3: Best-hit stability
# ------------------------------------------------------------

def plot_best_hit_stability(
    tables: dict[str, pd.DataFrame],
    output_dir: Path,
):
    print_section("FIGURE 3: BEST-HIT STABILITY")

    df = tables["best_hit_stability_summary.tsv"].copy()

    comparison_labels = {
        ("consecutive", "baseline", "max_targets_1000"):
            "500 → 1,000",

        ("consecutive", "max_targets_1000", "max_targets_5000"):
            "1,000 → 5,000",

        ("baseline_to_depth", "baseline", "max_targets_5000"):
            "500 → 5,000",
    }

    df["comparison_label"] = df.apply(
        lambda row: comparison_labels.get(
            (
                row["comparison_type"],
                row["retrieval_id_from"],
                row["retrieval_id_to"],
            ),
            (
                f"{row['retrieval_id_from']} → "
                f"{row['retrieval_id_to']}"
            ),
        ),
        axis=1,
    )

    comparison_order = [
        "500 → 1,000",
        "1,000 → 5,000",
        "500 → 5,000",
    ]

    df["comparison_label"] = pd.Categorical(
        df["comparison_label"],
        categories=comparison_order,
        ordered=True,
    )

    df = df.sort_values(
        ["marker", "comparison_label"]
    )

    fig, axes = plt.subplots(
        2,
        1,
        figsize=(11, 8),
        sharex=True,
    )

    fig.suptitle(
        "Stability of best-scoring BLAST subject sets",
        fontsize=16,
        fontweight="bold",
        y=1.02,
    )

    x = np.arange(len(comparison_order))
    width = 0.35

    # --------------------------------------------------------
    # Panel A: Identical best-subject sets
    # --------------------------------------------------------

    ax = axes[0]

    for marker_index, marker in enumerate(MARKERS):
        subset = (
            df[df["marker"] == marker]
            .set_index("comparison_label")
            .reindex(comparison_order)
        )

        positions = (
            x
            + (marker_index - 0.5) * width
        )

        bars = ax.bar(
            positions,
            subset["proportion_identical_best_subject_sets"],
            width=width,
            label=marker,
        )

        add_value_labels(
            ax,
            bars,
            formatter=lambda value: f"{value:.1%}",
        )

    ax.set_title("Proportion of ASVs with identical best-subject sets")
    ax.set_ylabel("Identical best-subject sets")
    ax.set_ylim(0, 1.15)
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.grid(axis="y", alpha=0.3)
    ax.legend(title="Marker")

    # --------------------------------------------------------
    # Panel B: Maximum bitscore change
    # --------------------------------------------------------

    ax = axes[1]

    for marker in MARKERS:
        subset = (
            df[df["marker"] == marker]
            .set_index("comparison_label")
            .reindex(comparison_order)
        )

        ax.plot(
            x,
            subset["median_maximum_bitscore_change"],
            marker="o",
            linewidth=2,
            markersize=6,
            label=f"{marker}: median",
        )

    ax.axhline(
        0,
        linestyle="--",
        linewidth=1,
        alpha=0.7,
    )

    ax.set_title("Median change in maximum bitscore")
    ax.set_ylabel("Bitscore change")
    ax.set_xticks(x)
    ax.set_xticklabels(comparison_order)
    ax.set_xlabel("Retrieval-depth comparison")
    ax.grid(axis="y", alpha=0.3)
    ax.legend()

    fig.tight_layout()

    save_figure(
        fig,
        output_dir / "best_hit_stability.png",
    )


# ------------------------------------------------------------
# Visualization manifest
# ------------------------------------------------------------

def write_manifest(output_dir: Path):
    rows = [
        {
            "figure": "retrieval_depth_overview.png",
            "figure_group": "retrieval_depth",
            "description": (
                "Retrieval-depth effects on unique reference accessions, "
                "observed-union query-subject pair recovery, first recovery "
                "contributions, and ASVs reaching the configured cap."
            ),
        },
        {
            "figure": "asv_retrieval_response.png",
            "figure_group": "per_asv_retrieval",
            "description": (
                "Per-ASV changes in retrieved subjects, newly recovered "
                "query-subject pairs, retrieval-cap utilization, and "
                "query-subject set stability."
            ),
        },
        {
            "figure": "best_hit_stability.png",
            "figure_group": "best_hit_stability",
            "description": (
                "Stability of best-scoring BLAST subject sets and "
                "maximum bitscore across retrieval-depth comparisons."
            ),
        },
    ]

    manifest = pd.DataFrame(rows)

    manifest["file_exists"] = manifest["figure"].apply(
        lambda filename: (
            output_dir / filename
        ).exists()
    )

    manifest_path = output_dir / "visualization_manifest.tsv"

    manifest.to_csv(
        manifest_path,
        sep="\t",
        index=False,
    )

    print(f"Created manifest: {manifest_path.name}")


# ------------------------------------------------------------
# Visualization report
# ------------------------------------------------------------

def write_report(
    tables: dict[str, pd.DataFrame],
    output_dir: Path,
    evaluation_dir: Path | None,
):
    retrieval = tables["retrieval_summary_integrated.tsv"]
    recovery = tables["reference_recovery_summary.tsv"]
    completeness = tables["retrieval_completeness_assessment.tsv"]
    stability = tables["best_hit_stability_summary.tsv"]
    asv = tables["asv_retrieval_effects.tsv"]
    validation = tables["synthesis_validation.tsv"]

    lines = []

    lines.append("=" * 90)
    lines.append("BLAST RETRIEVAL VISUALIZATION REPORT")
    lines.append("=" * 90)
    lines.append("")
    lines.append(
        f"Generated: {datetime.now().isoformat(timespec='seconds')}"
    )
    lines.append(f"Synthesis directory: {tables['_synthesis_dir']}")
    lines.append(f"Evaluation directory: {evaluation_dir}")
    lines.append(f"Markers: {', '.join(MARKERS)}")
    lines.append(
        "Retrieval depths: 500, 1,000, and 5,000 maximum targets per ASV"
    )
    lines.append("")

    # --------------------------------------------------------
    # Retrieval summary
    # --------------------------------------------------------

    lines.append("RETRIEVAL SUMMARY")
    lines.append("-" * 90)

    for marker in MARKERS:
        lines.append(f"\n{marker}")

        marker_data = retrieval[
            retrieval["marker"] == marker
        ].sort_values("max_target_seqs")

        for _, row in marker_data.iterrows():
            lines.append(
                f"  {int(row['max_target_seqs']):>5,} targets: "
                f"{int(row['unique_reference_sequences']):>10,} "
                f"unique reference accessions; "
                f"{int(row['query_subject_pairs']):>10,} "
                f"query-subject pairs; "
                f"{int(row['asvs_at_retrieval_cap']):>5,}/"
                f"{int(row['query_asvs']):,} ASVs at cap"
            )

    # --------------------------------------------------------
    # Observed union recovery
    # --------------------------------------------------------

    lines.append("\n\nOBSERVED-UNION QUERY-SUBJECT PAIR RECOVERY")
    lines.append("-" * 90)

    for marker in MARKERS:
        lines.append(f"\n{marker}")

        marker_data = recovery[
            recovery["marker"] == marker
        ].sort_values("max_target_seqs")

        for _, row in marker_data.iterrows():
            lines.append(
                f"  {int(row['max_target_seqs']):>5,} targets: "
                f"{row['proportion_of_observed_union_pairs_recovered']:.1%} "
                f"of observed union recovered "
                f"({int(row['recovered_query_subject_pairs']):,}/"
                f"{int(row['observed_union_query_subject_pairs']):,})"
            )

    # --------------------------------------------------------
    # Retrieval cap saturation
    # --------------------------------------------------------

    lines.append("\n\nRETRIEVAL CAP SATURATION")
    lines.append("-" * 90)

    for marker in MARKERS:
        marker_data = completeness[
            completeness["marker"] == marker
        ].sort_values("max_target_seqs")

        for _, row in marker_data.iterrows():
            lines.append(
                f"{marker}, {int(row['max_target_seqs']):,} targets: "
                f"{row['proportion_asvs_at_cap_from_asv_table']:.1%} "
                f"of ASVs reached the configured cap"
            )

    # --------------------------------------------------------
    # Best-hit stability
    # --------------------------------------------------------

    lines.append("\n\nBEST-HIT STABILITY")
    lines.append("-" * 90)

    for marker in MARKERS:
        marker_data = stability[
            stability["marker"] == marker
        ]

        lines.append(f"\n{marker}")

        for _, row in marker_data.iterrows():
            lines.append(
                f"  {row['retrieval_id_from']} -> "
                f"{row['retrieval_id_to']}: "
                f"{row['proportion_identical_best_subject_sets']:.1%} "
                f"identical best-subject sets "
                f"({int(row['asvs_with_identical_best_subject_sets']):,}/"
                f"{int(row['asvs_with_nonmissing_set_comparison']):,}); "
                f"median bitscore change="
                f"{row['median_maximum_bitscore_change']:.3f}"
            )

    # --------------------------------------------------------
    # Per-ASV response
    # --------------------------------------------------------

    lines.append("\n\nPER-ASV RETRIEVAL RESPONSE")
    lines.append("-" * 90)

    for marker in MARKERS:
        marker_data = asv[
            asv["marker"] == marker
        ]

        lines.append(
            f"{marker}: {marker_data['qseqid'].nunique():,} "
            f"unique ASVs represented in treatment comparisons"
        )

        for retrieval_id in [
            "max_targets_1000",
            "max_targets_5000",
        ]:
            subset = marker_data[
                marker_data["retrieval_id"] == retrieval_id
            ]

            if subset.empty:
                continue

            lines.append(
                f"  {retrieval_id}: "
                f"median additional subjects vs baseline="
                f"{subset['unique_subjects_difference_vs_baseline'].median():,.0f}; "
                f"median new query-subject pairs vs previous depth="
                f"{subset['query_subject_pairs_added_vs_previous_depth'].median():,.0f}; "
                f"ASVs at cap="
                f"{subset['at_retrieval_cap'].mean():.1%}"
            )

    # --------------------------------------------------------
    # Completeness interpretation
    # --------------------------------------------------------

    lines.append("\n\nREFERENCE COMPLETENESS INTERPRETATION")
    lines.append("-" * 90)

    assessable = completeness[
        "reference_completeness_assessable"
    ].fillna(False)

    lines.append(
        f"Assessable rows: {int(assessable.sum())}/{len(completeness)}"
    )

    if not assessable.any():
        lines.append(
            "Reference-database completeness is not assessable because "
            "an independent complete reference universe is not defined."
        )

    lines.append(
        "The observed union of retrieved query-subject pairs is used only "
        "as an internal comparison universe. Recovery proportions must not "
        "be interpreted as completeness against the full reference database."
    )

    # --------------------------------------------------------
    # Validation
    # --------------------------------------------------------

    lines.append("\n\nSYNTHESIS VALIDATION")
    lines.append("-" * 90)

    for _, row in validation.iterrows():
        lines.append(
            f"{row['status']}: {row['check']} — {row['details']}"
        )

    # --------------------------------------------------------
    # Figure inventory
    # --------------------------------------------------------

    lines.append("\n\nGENERATED FIGURES")
    lines.append("-" * 90)

    for filename in FIGURE_FILES:
        lines.append(
            f"{filename}: "
            f"{'PRESENT' if (output_dir / filename).exists() else 'MISSING'}"
        )

    lines.append("")

    report_path = output_dir / "visualization_report.txt"

    report_path.write_text(
        "\n".join(lines),
        encoding="utf-8",
    )

    print(f"Created report: {report_path.name}")


# ------------------------------------------------------------
# Main
# ------------------------------------------------------------

def main():
    args = parse_args()

    synthesis_dir = args.synthesis_dir.resolve()
    evaluation_dir = (
        args.evaluation_dir.resolve()
        if args.evaluation_dir is not None
        else None
    )
    output_dir = args.output_dir.resolve()

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    print_section("BLAST RETRIEVAL VISUALIZATION")

    print(f"Synthesis directory: {synthesis_dir}")
    print(f"Evaluation directory: {evaluation_dir}")
    print(f"Output directory: {output_dir}")

    if not synthesis_dir.exists():
        raise FileNotFoundError(
            f"Synthesis directory does not exist: {synthesis_dir}"
        )

    tables = load_inputs(synthesis_dir)

    # Retain provenance for the report.
    tables["_synthesis_dir"] = str(synthesis_dir)

    # --------------------------------------------------------
    # Generate figures
    # --------------------------------------------------------

    plot_retrieval_depth_overview(
        tables,
        output_dir,
    )

    plot_asv_retrieval_response(
        tables,
        output_dir,
    )

    plot_best_hit_stability(
        tables,
        output_dir,
    )

    # --------------------------------------------------------
    # Generate supporting outputs
    # --------------------------------------------------------

    write_manifest(output_dir)

    write_report(
        tables,
        output_dir,
        evaluation_dir,
    )

    # --------------------------------------------------------
    # Final inventory
    # --------------------------------------------------------

    print_section("BLAST VISUALIZATION OUTPUT INVENTORY")

    for path in sorted(output_dir.iterdir()):
        if path.is_file():
            print(
                f"{path.name:<45} "
                f"{path.stat().st_size:>12,} bytes"
            )

    print_section("BLAST VISUALIZATION COMPLETE")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(
            f"\nERROR: {type(exc).__name__}: {exc}",
            file=sys.stderr,
        )
        raise