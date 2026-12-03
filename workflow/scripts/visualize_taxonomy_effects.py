
#!/usr/bin/env python3
"""
Taxonomy threshold visualization
=================================

Creates three figures summarizing the effects of taxonomy assignment
thresholds using existing taxonomy synthesis outputs.

Input tables
------------
threshold_effects.tsv
rank_threshold_effects.tsv

Figures
-------
1. threshold_assignment_effects.png
   Changes in qualifying hits, assigned ASVs, unassigned ASVs, and overall
   assignment fraction.

2. rank_resolution_effects.png
   Changes in assigned ASV counts and assignment fractions across taxonomic
   ranks.

3. taxonomic_diversity_effects.png
   Changes in the number of unique taxa across taxonomic ranks.

Outputs
-------
figures/
    threshold_assignment_effects.png
    rank_resolution_effects.png
    taxonomic_diversity_effects.png

figure_manifest.tsv
visualization_report.txt

The script visualizes existing synthesis values. It does not rerun taxonomy
assignment, recalculate synthesis metrics, or select an optimal threshold.

All results describe the current test subset of samples.
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


# ============================================================
# CONSTANTS
# ============================================================

RANK_ORDER = [
    "domain",
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "species",
]

MARKER_ORDER = ["COI", "ND1"]

THRESHOLD_METRICS = [
    "asvs_with_qualifying_hits",
    "asvs_assigned",
    "asvs_unassigned",
    "assignment_fraction",
]

RANK_METRICS = [
    "asvs_assigned",
    "assignment_fraction",
    "unique_taxa",
]

COUNT_METRICS = {
    "asvs_with_qualifying_hits",
    "asvs_assigned",
    "asvs_unassigned",
    "unique_taxa",
}

METRIC_LABELS = {
    "asvs_with_qualifying_hits": "ASVs with qualifying hits",
    "asvs_assigned": "Assigned ASVs",
    "asvs_unassigned": "Unassigned ASVs",
    "assignment_fraction": "Assignment fraction",
    "unique_taxa": "Unique taxa",
}

PARAMETER_LABELS = {
    "min_identity": "Identity",
    "min_query_coverage": "Query coverage",
}

RANK_LABELS = {
    rank: rank.capitalize()
    for rank in RANK_ORDER
}


# ============================================================
# LOGGING
# ============================================================

def configure_logging() -> None:
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s | %(levelname)s | %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
        handlers=[logging.StreamHandler(sys.stdout)],
    )


# ============================================================
# INPUT VALIDATION
# ============================================================

def read_input_tables(
    synthesis_dir: Path,
) -> tuple[pd.DataFrame, pd.DataFrame]:

    threshold_path = synthesis_dir / "threshold_effects.tsv"
    rank_path = synthesis_dir / "rank_threshold_effects.tsv"

    missing = [
        path.name
        for path in [threshold_path, rank_path]
        if not path.exists()
    ]

    if missing:
        raise FileNotFoundError(
            "Missing required taxonomy synthesis input(s): "
            + ", ".join(missing)
        )

    logging.info("Reading %s", threshold_path)
    threshold = pd.read_csv(threshold_path, sep="\t")

    logging.info("Reading %s", rank_path)
    rank = pd.read_csv(rank_path, sep="\t")

    threshold_required = {
        "marker",
        "taxonomy_id",
        "threshold_group",
        "changed_parameter",
        "min_identity",
        "min_query_coverage",
        "metric",
        "metric_unit",
        "baseline_value",
        "treatment_value",
        "difference",
    }

    rank_required = threshold_required | {"rank"}

    missing_threshold = threshold_required - set(threshold.columns)
    missing_rank = rank_required - set(rank.columns)

    if missing_threshold:
        raise ValueError(
            "threshold_effects.tsv is missing required columns: "
            + ", ".join(sorted(missing_threshold))
        )

    if missing_rank:
        raise ValueError(
            "rank_threshold_effects.tsv is missing required columns: "
            + ", ".join(sorted(missing_rank))
        )

    if threshold.empty:
        raise ValueError("threshold_effects.tsv contains no records.")

    if rank.empty:
        raise ValueError("rank_threshold_effects.tsv contains no records.")

    for name, frame in [
        ("threshold_effects.tsv", threshold),
        ("rank_threshold_effects.tsv", rank),
    ]:
        for column in [
            "baseline_value",
            "treatment_value",
            "difference",
        ]:
            frame[column] = pd.to_numeric(
                frame[column],
                errors="coerce",
            )

        if frame["difference"].isna().all():
            raise ValueError(
                f"{name} contains no numeric difference values."
            )

    threshold["marker"] = threshold["marker"].astype(str)
    rank["marker"] = rank["marker"].astype(str)

    threshold["taxonomy_id"] = threshold["taxonomy_id"].astype(str)
    rank["taxonomy_id"] = rank["taxonomy_id"].astype(str)

    threshold["metric"] = threshold["metric"].astype(str)
    rank["metric"] = rank["metric"].astype(str)

    rank["rank"] = rank["rank"].astype(str).str.lower()

    logging.info(
        "Loaded %s threshold-effect records and %s rank-effect records.",
        f"{len(threshold):,}",
        f"{len(rank):,}",
    )

    return threshold, rank


def validate_inputs(
    threshold: pd.DataFrame,
    rank: pd.DataFrame,
) -> None:

    expected_threshold_metrics = set(THRESHOLD_METRICS)
    observed_threshold_metrics = set(threshold["metric"])

    missing_metrics = (
        expected_threshold_metrics - observed_threshold_metrics
    )

    if missing_metrics:
        raise ValueError(
            "threshold_effects.tsv is missing expected metrics: "
            + ", ".join(sorted(missing_metrics))
        )

    expected_rank_metrics = set(RANK_METRICS)
    observed_rank_metrics = set(rank["metric"])

    missing_rank_metrics = expected_rank_metrics - observed_rank_metrics

    if missing_rank_metrics:
        raise ValueError(
            "rank_threshold_effects.tsv is missing expected metrics: "
            + ", ".join(sorted(missing_rank_metrics))
        )

    observed_ranks = set(rank["rank"])
    missing_ranks = set(RANK_ORDER) - observed_ranks

    if missing_ranks:
        raise ValueError(
            "rank_threshold_effects.tsv is missing expected ranks: "
            + ", ".join(sorted(missing_ranks))
        )

    markers = set(threshold["marker"])

    if not markers:
        raise ValueError("No markers found in threshold-effect data.")

    if markers != set(rank["marker"]):
        raise ValueError(
            "Marker sets differ between threshold_effects.tsv and "
            "rank_threshold_effects.tsv."
        )

    if not set(threshold["taxonomy_id"]).issubset(
        set(rank["taxonomy_id"])
    ):
        raise ValueError(
            "Some taxonomy configurations in threshold_effects.tsv "
            "are absent from rank_threshold_effects.tsv."
        )

    # These visualizations assume the synthesis contains comparisons
    # against a single baseline configuration and fixed DADA2/filtering
    # contexts.
    for name, frame in [
        ("threshold_effects.tsv", threshold),
        ("rank_threshold_effects.tsv", rank),
    ]:
        for column in [
            "baseline_id",
            "dada2_id",
            "filtering_id",
        ]:
            if column in frame.columns:
                n_values = frame[column].dropna().nunique()

                if n_values > 1:
                    logging.warning(
                        "%s contains %s distinct values for %s. "
                        "Figures will display all supplied records.",
                        name,
                        n_values,
                        column,
                    )

    logging.info(
        "Input validation passed. Markers: %s",
        ", ".join(
            marker
            for marker in MARKER_ORDER
            if marker in markers
        ),
    )


# ============================================================
# PLOTTING HELPERS
# ============================================================

def ordered_markers(frame: pd.DataFrame) -> list[str]:
    observed = set(frame["marker"])

    ordered = [
        marker
        for marker in MARKER_ORDER
        if marker in observed
    ]

    ordered.extend(
        sorted(observed - set(ordered))
    )

    return ordered


def treatment_label(row: pd.Series) -> str:
    parameter = str(row["changed_parameter"])
    parameter_label = PARAMETER_LABELS.get(
        parameter,
        parameter.replace("_", " ").title(),
    )

    value_column = (
        "min_identity"
        if parameter == "min_identity"
        else "min_query_coverage"
    )

    value = row.get(value_column, np.nan)

    if pd.isna(value):
        return str(row["taxonomy_id"])

    return f"{parameter_label} {value:g}"


def treatment_sort_value(row: pd.Series) -> tuple:
    parameter = str(row["changed_parameter"])

    value_column = (
        "min_identity"
        if parameter == "min_identity"
        else "min_query_coverage"
    )

    value = pd.to_numeric(
        pd.Series([row.get(value_column, np.nan)]),
        errors="coerce",
    ).iloc[0]

    parameter_order = {
        "min_identity": 0,
        "min_query_coverage": 1,
    }.get(parameter, 2)

    return (
        parameter_order,
        float(value) if pd.notna(value) else np.inf,
        str(row["taxonomy_id"]),
    )


def ordered_treatments(frame: pd.DataFrame) -> list[str]:
    records = (
        frame[
            [
                "taxonomy_id",
                "changed_parameter",
                "min_identity",
                "min_query_coverage",
            ]
        ]
        .drop_duplicates(subset=["taxonomy_id"])
        .to_dict("records")
    )

    records.sort(key=treatment_sort_value)

    return [record["taxonomy_id"] for record in records]


def treatment_labels(
    frame: pd.DataFrame,
    treatment_ids: list[str],
) -> dict[str, str]:

    result = {}

    for taxonomy_id in treatment_ids:
        subset = frame.loc[
            frame["taxonomy_id"] == taxonomy_id
        ]

        if subset.empty:
            result[taxonomy_id] = taxonomy_id
        else:
            result[taxonomy_id] = treatment_label(
                subset.iloc[0]
            )

    return result


def format_difference(
    metric: str,
    value: float,
) -> float:

    if metric == "assignment_fraction":
        return value * 100

    return value


def difference_axis_label(metric: str) -> str:
    if metric == "assignment_fraction":
        return "Change in assignment fraction (percentage points)"

    return f"Change in {METRIC_LABELS.get(metric, metric)}"


def add_zero_line(ax: plt.Axes) -> None:
    ax.axhline(
        0,
        color="black",
        linewidth=0.8,
        alpha=0.65,
        zorder=1,
    )


def style_axis(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(
        axis="y",
        linestyle=":",
        linewidth=0.6,
        alpha=0.45,
    )
    ax.set_axisbelow(True)


def save_figure(
    fig: plt.Figure,
    path: Path,
) -> None:

    fig.savefig(
        path,
        dpi=300,
        bbox_inches="tight",
        facecolor="white",
    )

    plt.close(fig)

    logging.info("Created figure: %s", path)


# ============================================================
# FIGURE 1: OVERALL ASSIGNMENT EFFECTS
# ============================================================

def plot_threshold_assignment_effects(
    threshold: pd.DataFrame,
    figures_dir: Path,
) -> dict:

    metrics = [
        "asvs_with_qualifying_hits",
        "asvs_assigned",
        "asvs_unassigned",
        "assignment_fraction",
    ]

    markers = ordered_markers(threshold)

    fig, axes = plt.subplots(
        nrows=len(metrics),
        ncols=len(markers),
        figsize=(7.0 * len(markers), 12.5),
        squeeze=False,
    )

    for row_index, metric in enumerate(metrics):
        for col_index, marker in enumerate(markers):

            ax = axes[row_index, col_index]

            subset = threshold.loc[
                (threshold["marker"] == marker)
                & (threshold["metric"] == metric)
            ].copy()

            treatment_ids = ordered_treatments(subset)
            labels = treatment_labels(subset, treatment_ids)

            x = np.arange(len(treatment_ids))

            values = []

            for taxonomy_id in treatment_ids:
                records = subset.loc[
                    subset["taxonomy_id"] == taxonomy_id,
                    "difference",
                ]

                if records.empty:
                    values.append(np.nan)
                else:
                    values.append(
                        format_difference(
                            metric,
                            float(records.iloc[0]),
                        )
                    )

            ax.bar(
                x,
                values,
                width=0.68,
                edgecolor="black",
                linewidth=0.45,
                zorder=3,
            )

            add_zero_line(ax)
            style_axis(ax)

            ax.set_xticks(x)
            ax.set_xticklabels(
                [labels[item] for item in treatment_ids],
                rotation=35,
                ha="right",
            )

            ax.set_title(
                f"{marker}: {METRIC_LABELS[metric]}",
                loc="left",
                fontweight="bold",
            )

            ax.set_ylabel(
                difference_axis_label(metric)
            )

            if metric == "assignment_fraction":
                ax.yaxis.set_major_formatter(
                    plt.FuncFormatter(
                        lambda value, _: f"{value:.2f}"
                    )
                )

            if row_index == 0:
                ax.set_xlabel("Taxonomy threshold treatment")

    fig.suptitle(
        "Effects of Taxonomy Thresholds on Overall ASV Assignment",
        fontsize=15,
        fontweight="bold",
        y=1.005,
    )

    fig.text(
        0.5,
        0.005,
        "Bars show treatment minus baseline. "
        "Identity and query-coverage treatments are labeled separately. "
        "Assignment-fraction differences are shown in percentage points.",
        ha="center",
        fontsize=9,
    )

    fig.tight_layout(rect=[0, 0.035, 1, 0.985])

    path = figures_dir / "threshold_assignment_effects.png"
    save_figure(fig, path)

    return {
        "figure_file": path.name,
        "title": "Effects of taxonomy thresholds on overall ASV assignment",
        "description": (
            "Baseline-relative changes in qualifying hits, assigned ASVs, "
            "unassigned ASVs, and overall assignment fraction, shown "
            "separately for each marker."
        ),
        "source_tables": "threshold_effects.tsv",
        "records_used": int(
            threshold[
                threshold["metric"].isin(metrics)
            ].shape[0]
        ),
        "markers": ";".join(markers),
    }


# ============================================================
# FIGURE 2: TAXONOMIC RANK RESOLUTION
# ============================================================

def plot_rank_resolution_effects(
    rank: pd.DataFrame,
    figures_dir: Path,
) -> dict:

    metrics = [
        "asvs_assigned",
        "assignment_fraction",
    ]

    markers = ordered_markers(rank)

    fig, axes = plt.subplots(
        nrows=len(metrics),
        ncols=len(markers),
        figsize=(7.0 * len(markers), 9.0),
        squeeze=False,
    )

    treatment_ids = ordered_treatments(rank)
    labels = treatment_labels(rank, treatment_ids)

    # Use separate line styles for the two parameter groups.
    line_styles = {
        "min_identity": "-",
        "min_query_coverage": "--",
    }

    for row_index, metric in enumerate(metrics):
        for col_index, marker in enumerate(markers):

            ax = axes[row_index, col_index]

            subset = rank.loc[
                (rank["marker"] == marker)
                & (rank["metric"] == metric)
            ].copy()

            for taxonomy_id in treatment_ids:

                treatment = subset.loc[
                    subset["taxonomy_id"] == taxonomy_id
                ].copy()

                if treatment.empty:
                    continue

                display_ranks = ["family", "genus", "species"]

                treatment = treatment.loc[
                    treatment["rank"].isin(display_ranks)
                ].copy()

                treatment["rank"] = pd.Categorical(
                    treatment["rank"],
                    categories=display_ranks,
                    ordered=True,
                )

                treatment = treatment.sort_values("rank")

                parameter = str(
                    treatment["changed_parameter"].iloc[0]
                )

                values = treatment["difference"].to_numpy(
                    dtype=float
                )

                if metric == "assignment_fraction":
                    values = values * 100

                ax.plot(
                    treatment["rank"].astype(str),
                    values,
                    marker="o",
                    markersize=4,
                    linewidth=1.5,
                    linestyle=line_styles.get(parameter, "-"),
                    label=labels[taxonomy_id],
                )

            add_zero_line(ax)
            style_axis(ax)

            ax.set_xticks(range(3))
            
            ax.set_xticklabels(
                ["Family", "Genus", "Species"],
                rotation=0,
                ha="center",
            )

            ax.set_title(
                f"{marker}: {METRIC_LABELS[metric]}",
                loc="left",
                fontweight="bold",
            )

            if metric == "assignment_fraction":
                ax.set_ylabel(
                    "Change in assignment fraction (percentage points)"
                )
            else:
                ax.set_ylabel(
                    "Change in assigned ASVs"
                )

            ax.set_xlabel("Taxonomic rank")

            ax.legend(
                title="Threshold treatment",
                fontsize=7,
                title_fontsize=8,
                frameon=False,
                loc="best",
            )

    fig.suptitle(
        "Effects of Taxonomy Thresholds Across Taxonomic Ranks",
        fontsize=15,
        fontweight="bold",
        y=1.01,
    )

    fig.text(
        0.5,
        0.005,
        "Lines show treatment minus baseline. "
        "Solid lines represent identity treatments; dashed lines represent "
        "query-coverage treatments.",
        ha="center",
        fontsize=9,
    )

    fig.tight_layout(rect=[0, 0.04, 1, 0.98])

    path = figures_dir / "rank_resolution_effects.png"
    save_figure(fig, path)

    return {
        "figure_file": path.name,
        "title": "Effects of taxonomy thresholds across taxonomic ranks",
        "description": (
            "Baseline-relative changes in assigned ASV counts and "
            "assignment fractions across domain through species."
        ),
        "source_tables": "rank_threshold_effects.tsv",
        "records_used": int(
            rank[
                rank["metric"].isin(metrics)
            ].shape[0]
        ),
        "markers": ";".join(markers),
    }


# ============================================================
# FIGURE 3: UNIQUE TAXON COUNTS
# ============================================================

def plot_taxonomic_diversity_effects(
    rank: pd.DataFrame,
    figures_dir: Path,
) -> dict:

    markers = ordered_markers(rank)
    treatment_ids = ordered_treatments(rank)
    labels = treatment_labels(rank, treatment_ids)
    
    display_ranks = ["family", "genus", "species"]

    subset_all = rank.loc[
        (rank["metric"] == "unique_taxa")
        & (rank["rank"].isin(display_ranks))
    ].copy()

    fig, axes = plt.subplots(
        nrows=1,
        ncols=len(markers),
        figsize=(7.0 * len(markers), 5.8),
        squeeze=False,
    )

    line_styles = {
        "min_identity": "-",
        "min_query_coverage": "--",
    }

    for col_index, marker in enumerate(markers):

        ax = axes[0, col_index]

        subset = subset_all.loc[
            subset_all["marker"] == marker
        ].copy()

        for taxonomy_id in treatment_ids:

            treatment = subset.loc[
                subset["taxonomy_id"] == taxonomy_id
            ].copy()

            if treatment.empty:
                continue

            treatment["rank"] = pd.Categorical(
                treatment["rank"],
                categories=display_ranks,
                ordered=True,
            )

            treatment = treatment.sort_values("rank")

            parameter = str(
                treatment["changed_parameter"].iloc[0]
            )

            ax.plot(
                treatment["rank"].astype(str),
                treatment["difference"].to_numpy(dtype=float),
                marker="o",
                markersize=4,
                linewidth=1.5,
                linestyle=line_styles.get(parameter, "-"),
                label=labels[taxonomy_id],
            )

        add_zero_line(ax)
        style_axis(ax)

        ax.set_xticks(range(3))
        
        ax.set_xticklabels(
            ["Family", "Genus", "Species"],
            rotation=0,
            ha="center",
        )

        ax.set_title(
            marker,
            loc="left",
            fontweight="bold",
        )

        ax.set_xlabel("Taxonomic rank")
        ax.set_ylabel("Change in number of unique taxa")

        ax.legend(
            title="Threshold treatment",
            fontsize=7,
            title_fontsize=8,
            frameon=False,
            loc="best",
        )

    fig.suptitle(
        "Effects of Taxonomy Thresholds on Unique Taxa",
        fontsize=15,
        fontweight="bold",
        y=1.01,
    )

    fig.text(
        0.5,
        0.005,
        "Values show treatment minus baseline. "
        "A change in unique taxa is distinct from a change in the number "
        "of ASVs assigned at that rank.",
        ha="center",
        fontsize=9,
    )

    fig.tight_layout(rect=[0, 0.04, 1, 0.96])

    path = figures_dir / "taxonomic_diversity_effects.png"
    save_figure(fig, path)

    return {
        "figure_file": path.name,
        "title": "Effects of taxonomy thresholds on unique taxa",
        "description": (
            "Baseline-relative changes in the number of unique taxa "
            "identified at each taxonomic rank."
        ),
        "source_tables": "rank_threshold_effects.tsv",
        "records_used": int(len(subset_all)),
        "markers": ";".join(markers),
    }


# ============================================================
# FIGURE MANIFEST
# ============================================================

def write_manifest(
    records: list[dict],
    output_dir: Path,
) -> None:

    manifest = pd.DataFrame(records)

    columns = [
        "figure_file",
        "title",
        "description",
        "source_tables",
        "records_used",
        "markers",
    ]

    manifest = manifest[columns]

    path = output_dir / "figure_manifest.tsv"
    manifest.to_csv(path, sep="\t", index=False)

    logging.info("Wrote figure manifest: %s", path)


# ============================================================
# VISUALIZATION REPORT
# ============================================================

def write_report(
    threshold: pd.DataFrame,
    rank: pd.DataFrame,
    figures: list[dict],
    output_dir: Path,
) -> None:

    lines = []

    def add(text: str = "") -> None:
        lines.append(text)

    add("=" * 78)
    add("TAXONOMY THRESHOLD VISUALIZATION REPORT")
    add("=" * 78)
    add()

    add("PURPOSE")
    add("-" * 78)
    add(
        "This report summarizes visualizations of taxonomy assignment "
        "threshold effects using existing synthesis outputs."
    )
    add(
        "The figures describe consequences of parameter choices; they "
        "do not identify a universally optimal threshold or establish "
        "taxonomic truth."
    )
    add(
        "Results reflect the current test subset of available raw samples "
        "and should not automatically be interpreted as full-study estimates."
    )
    add()

    add("INPUT INVENTORY")
    add("-" * 78)
    add(
        f"threshold_effects.tsv: {len(threshold):,} records, "
        f"{threshold['metric'].nunique()} metrics"
    )
    add(
        f"rank_threshold_effects.tsv: {len(rank):,} records, "
        f"{rank['metric'].nunique()} metrics"
    )
    add(
        "Markers: "
        + ", ".join(ordered_markers(threshold))
    )
    add(
        "Taxonomy configurations: "
        + str(threshold["taxonomy_id"].nunique())
    )
    add()

    add("THRESHOLD CONFIGURATIONS")
    add("-" * 78)

    config_columns = [
        "taxonomy_id",
        "changed_parameter",
        "min_identity",
        "min_query_coverage",
    ]

    configurations = (
        threshold[config_columns]
        .drop_duplicates()
        .sort_values(
            ["changed_parameter", "min_identity", "min_query_coverage"]
        )
    )

    for _, row in configurations.iterrows():
        add(
            f"{row['taxonomy_id']}: "
            f"min_identity={row['min_identity']:g}; "
            f"min_query_coverage={row['min_query_coverage']:g}"
        )

    add()
    add("OVERALL ASSIGNMENT EFFECTS")
    add("-" * 78)

    report_metrics = [
        "asvs_with_qualifying_hits",
        "asvs_assigned",
        "asvs_unassigned",
        "assignment_fraction",
    ]

    for marker in ordered_markers(threshold):
        add(marker)

        marker_data = threshold.loc[
            threshold["marker"] == marker
        ]

        for taxonomy_id in ordered_treatments(marker_data):
            treatment = marker_data.loc[
                marker_data["taxonomy_id"] == taxonomy_id
            ]

            if treatment.empty:
                continue

            parameter = treatment["changed_parameter"].iloc[0]
            label = treatment_label(treatment.iloc[0])

            add(f"  {taxonomy_id} ({label}; {parameter})")

            for metric in report_metrics:
                values = treatment.loc[
                    treatment["metric"] == metric,
                    "difference",
                ]

                if values.empty:
                    continue

                difference = float(values.iloc[0])

                if metric == "assignment_fraction":
                    formatted = (
                        f"{difference * 100:+.4f} percentage points"
                    )
                else:
                    formatted = f"{difference:+,.0f} ASVs"

                add(
                    f"    {METRIC_LABELS[metric]}: {formatted}"
                )

        add()

    add("RANK-LEVEL EFFECTS")
    add("-" * 78)
    add(
        "Rank-level figures use the existing rank_threshold_effects.tsv "
        "difference values. Assignment counts, assignment fractions, "
        "and unique-taxon counts are displayed as separate measures."
    )
    add()

    add("FIGURES")
    add("-" * 78)

    for figure in figures:
        add(f"{figure['figure_file']}")
        add(f"  Title: {figure['title']}")
        add(f"  Description: {figure['description']}")
        add(f"  Source: {figure['source_tables']}")
        add(f"  Records represented: {figure['records_used']:,}")
        add()

    add("INTERPRETATION NOTES")
    add("-" * 78)
    add(
        "1. Positive differences indicate larger values under the treatment "
        "than under the baseline; negative differences indicate smaller values."
    )
    add(
        "2. Assignment-fraction differences are displayed in percentage "
        "points in the figures."
    )
    add(
        "3. More qualifying hits or assigned ASVs do not independently "
        "establish greater taxonomic accuracy."
    )
    add(
        "4. Unique-taxon counts describe the diversity of assigned labels "
        "at a rank and should not be conflated with the number of ASVs assigned."
    )
    add(
        "5. The reference database and tested sample subset constrain the "
        "interpretation of observed taxonomic assignments."
    )
    add(
        "6. Zero differences are retained as meaningful unchanged outcomes."
    )
    add()

    add("=" * 78)
    add("END OF REPORT")
    add("=" * 78)

    path = output_dir / "visualization_report.txt"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    logging.info("Wrote visualization report: %s", path)


# ============================================================
# MAIN
# ============================================================

def parse_args() -> argparse.Namespace:

    parser = argparse.ArgumentParser(
        description=(
            "Create taxonomy threshold visualization figures "
            "from existing taxonomy synthesis outputs."
        )
    )

    parser.add_argument(
        "--synthesis-dir",
        type=Path,
        required=True,
        help="Directory containing taxonomy synthesis TSV files.",
    )

    parser.add_argument(
        "--output-dir",
        type=Path,
        required=True,
        help="Directory for taxonomy visualization outputs.",
    )

    return parser.parse_args()


def main() -> None:

    configure_logging()
    args = parse_args()

    synthesis_dir = args.synthesis_dir.resolve()
    output_dir = args.output_dir.resolve()
    figures_dir = output_dir / "figures"

    logging.info("Taxonomy visualization started.")
    logging.info("Synthesis directory: %s", synthesis_dir)
    logging.info("Output directory: %s", output_dir)

    if not synthesis_dir.is_dir():
        raise NotADirectoryError(
            f"Synthesis directory does not exist: {synthesis_dir}"
        )

    output_dir.mkdir(parents=True, exist_ok=True)
    figures_dir.mkdir(parents=True, exist_ok=True)

    threshold, rank = read_input_tables(synthesis_dir)

    validate_inputs(threshold, rank)

    # Use a consistent, readable plotting style.
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.labelsize": 9,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 8,
        "figure.titlesize": 15,
        "savefig.dpi": 300,
    })

    figure_records = []

    figure_records.append(
        plot_threshold_assignment_effects(
            threshold,
            figures_dir,
        )
    )

    figure_records.append(
        plot_rank_resolution_effects(
            rank,
            figures_dir,
        )
    )

    figure_records.append(
        plot_taxonomic_diversity_effects(
            rank,
            figures_dir,
        )
    )

    write_manifest(
        figure_records,
        output_dir,
    )

    write_report(
        threshold,
        rank,
        figure_records,
        output_dir,
    )

    logging.info(
        "Taxonomy visualization completed successfully. "
        "Created %s figures.",
        len(figure_records),
    )


if __name__ == "__main__":
    try:
        main()
    except Exception:
        logging.exception("Taxonomy visualization failed.")
        raise
