
#!/usr/bin/env python3
"""
Visualize ASV filtering synthesis results.

Creates three figures:

1. Immediate filtering effects
   - Configuration-level ASV retention
   - Environmental sample read retention
   - Environmental sample ASV richness retention
   - Filtering treatment effects relative to the within-DADA2 baseline

2. Downstream taxonomic effects
   - Genus-level taxon retention effects
   - Species-level taxon retention effects
   - Shared-ASV taxonomy assignment stability summary

3. DADA2 x filtering interactions
   - Configuration-level ASV retention interaction
   - Environmental sample read-retention interaction
   - Environmental sample ASV-richness-retention interaction
   - Difference-in-differences, excluding unmatched and zero-imputed references

The script is strictly non-mutating with respect to analytical outputs.
It reads synthesis tables and writes figures, a manifest, and a report.

Expected input directory:
    results/synthesis/asv_filtering/

Output directory:
    results/visualization/asv_filtering/
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import TwoSlopeNorm


# ============================================================
# CONSTANTS
# ============================================================

MARKERS = ["COI", "ND1"]

DADA2_ORDER = [
    "baseline",
    "max_ee_f_001",
    "max_ee_f_003",
    "max_ee_f_005",
    "max_ee_r_002",
    "max_ee_r_003",
    "max_ee_r_005",
    "trunc_q_005",
    "trunc_q_010",
]

ENVIRONMENTAL_SAMPLES = [
    "3-SPU1A",
    "4-SPU1B",
    "5-FLD1A",
    "6-FLD1B",
    "8-SPD2A",
    "9-SPD2B",
    "10-SPU2",
    "11-FLD2",
    "12-FLU2",
]

TAXONOMIC_RANKS = ["genus", "species"]

FIGURE_DPI = 300

FIGURE_FILES = {
    "immediate": "immediate_filtering_effects.png",
    "taxonomy": "downstream_taxonomic_effects.png",
    "interactions": "filtering_dada2_interactions.png",
}


# ============================================================
# LOGGING
# ============================================================

def configure_logging() -> None:
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s | %(levelname)s | %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )


# ============================================================
# INPUT VALIDATION AND LOADING
# ============================================================

def require_columns(
    df: pd.DataFrame,
    required: list[str],
    filename: str,
) -> None:
    """Raise a useful error if expected columns are missing."""

    missing = sorted(set(required) - set(df.columns))

    if missing:
        raise ValueError(
            f"{filename} is missing required columns: {missing}"
        )


def read_tsv(
    path: Path,
    required_columns: list[str] | None = None,
) -> pd.DataFrame:
    """Read a TSV and optionally validate its schema."""

    if not path.exists():
        raise FileNotFoundError(
            f"Required synthesis input does not exist: {path}"
        )

    df = pd.read_csv(
        path,
        sep="\t",
        low_memory=False,
    )

    if required_columns:
        require_columns(
            df,
            required_columns,
            path.name,
        )

    logging.info(
        "Loaded %-42s %10s rows",
        path.name,
        f"{len(df):,}",
    )

    return df


def load_inputs(
    synthesis_dir: Path,
) -> dict[str, pd.DataFrame]:
    """Load and validate the synthesis tables required by the figures."""

    inputs: dict[str, pd.DataFrame] = {}

    # --------------------------------------------------------
    # Configuration metadata
    # Schema uses dada2_id.
    # --------------------------------------------------------

    inputs["configuration_metadata"] = read_tsv(
        synthesis_dir / "configuration_metadata.tsv",
        [
            "marker",
            "dada2_id",
            "filtering_id",
        ],
    )

    # --------------------------------------------------------
    # Filtering baseline effects
    # Schema uses dada2_id.
    # --------------------------------------------------------

    inputs["filtering_baseline_effects"] = read_tsv(
        synthesis_dir / "filtering_baseline_effects.tsv",
        [
            "marker",
            "dada2_id",
            "filtering_id",
            "source_table",
            "metric_level",
            "metric",
            "difference",
            "baseline_match",
            "baseline_absence_zero_imputed",
        ],
    )

    # --------------------------------------------------------
    # Sample baseline effects
    # Schema uses dada2_id.
    # --------------------------------------------------------

    inputs["sample_baseline_effects"] = read_tsv(
        synthesis_dir / "sample_baseline_effects.tsv",
        [
            "marker",
            "dada2_id",
            "filtering_id",
            "sample_id",
            "metric",
            "difference",
            "baseline_match",
            "baseline_absence_zero_imputed",
        ],
    )

    # --------------------------------------------------------
    # Taxonomy baseline effects
    # Schema uses dada2_id.
    # --------------------------------------------------------

    inputs["taxonomy_baseline_effects"] = read_tsv(
        synthesis_dir / "taxonomy_baseline_effects.tsv",
        [
            "marker",
            "dada2_id",
            "filtering_id",
            "rank",
            "taxon",
            "metric",
            "difference",
            "baseline_match",
            "baseline_absence_zero_imputed",
        ],
    )

    # --------------------------------------------------------
    # Taxonomy comparison diagnostics
    # Schema uses dada2_id.
    # --------------------------------------------------------

    inputs["taxonomy_comparison_diagnostics"] = read_tsv(
        synthesis_dir / "taxonomy_comparison_diagnostics.tsv",
        [
            "marker",
            "dada2_id",
            "filtering_id",
            "source_table",
            "rank",
            "lineage_changed",
            "genus_changed",
            "species_changed",
            "baseline_assignment_status",
            "treatment_assignment_status",
            "baseline_only_asvs",
            "treatment_only_asvs",
            "both_assigned",
            "same_assigned_taxon",
            "different_assigned_taxon",
            "assignment_agreement_among_both_assigned",
            "same_rank_value_among_all_shared_asvs",
            "matches_expected_asvs",
        ],
    )

    # --------------------------------------------------------
    # Filtering interaction details
    #
    # IMPORTANT:
    # This is the only input table that uses treatment_dada2_id.
    # --------------------------------------------------------

    inputs["filtering_interaction_details"] = read_tsv(
        synthesis_dir / "filtering_interaction_details.tsv",
        [
            "marker",
            "treatment_dada2_id",
            "filtering_id",
            "source_table",
            "metric_level",
            "metric",
            "sample_id",
            "difference_in_differences",
            "interaction_reference_match",
            "interaction_reference_zero_imputed",
        ],
    )

    return inputs


# ============================================================
# CONFIGURATION ORDERING
# ============================================================

def ordered_values(
    observed: pd.Series,
    preferred: list[str] | None = None,
) -> list[str]:
    """Return stable configuration ordering."""

    values = (
        observed.dropna()
        .astype(str)
        .unique()
        .tolist()
    )

    if preferred is None:
        return values

    preferred_values = [
        value for value in preferred
        if value in values
    ]

    remaining = [
        value for value in values
        if value not in preferred_values
    ]

    return preferred_values + remaining


def get_configuration_orders(
    metadata: pd.DataFrame,
) -> tuple[list[str], list[str]]:
    """Determine filtering and DADA2 configuration ordering."""

    filtering_order = ordered_values(
        metadata["filtering_id"],
        ["baseline"],
    )

    dada2_order = ordered_values(
        metadata["dada2_id"],
        DADA2_ORDER,
    )

    return filtering_order, dada2_order


# ============================================================
# DATA PREPARATION HELPERS
# ============================================================

def as_boolean(series: pd.Series) -> pd.Series:
    """Normalize boolean-like TSV values."""

    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False)

    return (
        series.astype(str)
        .str.strip()
        .str.lower()
        .isin(["true", "1", "yes"])
    )


def matched_baseline_effects(
    df: pd.DataFrame,
) -> pd.DataFrame:
    """Retain matched baseline comparisons."""

    result = df.copy()

    result = result.loc[
        as_boolean(result["baseline_match"])
    ].copy()

    return result


def matched_observed_interactions(
    df: pd.DataFrame,
) -> pd.DataFrame:
    """
    Retain interactions with matched, non-imputed references.

    Unmatched and zero-imputed reference comparisons are excluded
    from plotted interaction effects.
    """

    result = df.copy()

    matched = as_boolean(
        result["interaction_reference_match"]
    )

    zero_imputed = as_boolean(
        result["interaction_reference_zero_imputed"]
    )

    return result.loc[
        matched & ~zero_imputed
    ].copy()


def filter_metric(
    df: pd.DataFrame,
    *,
    source_table: str | None = None,
    metric_level: str | None = None,
    metric: str,
) -> pd.DataFrame:
    """Select a specific source-table metric."""

    result = df.loc[
        df["metric"] == metric
    ].copy()

    if source_table is not None and "source_table" in result.columns:
        result = result.loc[
            result["source_table"] == source_table
        ].copy()

    if metric_level is not None and "metric_level" in result.columns:
        result = result.loc[
            result["metric_level"] == metric_level
        ].copy()

    return result


def aggregate_sample_effects(
    df: pd.DataFrame,
    metric: str,
    environmental_only: bool = True,
) -> pd.DataFrame:
    """
    Aggregate sample-level baseline effects by their median.

    The environmental-only option explicitly excludes mock and NTC
    samples from the visualization.

    Baseline-effect tables use dada2_id.
    """

    result = filter_metric(
        df,
        metric=metric,
    )

    if environmental_only:
        result = result.loc[
            result["sample_id"].isin(ENVIRONMENTAL_SAMPLES)
        ].copy()

    if result.empty:
        return pd.DataFrame(
            columns=[
                "marker",
                "dada2_id",
                "filtering_id",
                "difference",
                "n_samples",
            ]
        )

    return (
        result.groupby(
            [
                "marker",
                "dada2_id",
                "filtering_id",
            ],
            dropna=False,
        )
        .agg(
            difference=("difference", "median"),
            n_samples=("sample_id", "nunique"),
        )
        .reset_index()
    )


def aggregate_interaction_samples(
    df: pd.DataFrame,
    metric: str,
) -> pd.DataFrame:
    """
    Aggregate environmental sample interaction effects by median.

    Interaction-detail tables use treatment_dada2_id, not dada2_id.
    Only matched, non-imputed reference comparisons are included.
    """

    result = filter_metric(
        df,
        source_table="sample_metrics.tsv",
        metric_level="sample",
        metric=metric,
    )

    result = result.loc[
        result["sample_id"].isin(ENVIRONMENTAL_SAMPLES)
    ].copy()

    if result.empty:
        return pd.DataFrame(
            columns=[
                "marker",
                "treatment_dada2_id",
                "filtering_id",
                "difference_in_differences",
                "n_samples",
            ]
        )

    return (
        result.groupby(
            [
                "marker",
                "treatment_dada2_id",
                "filtering_id",
            ],
            dropna=False,
        )
        .agg(
            difference_in_differences=(
                "difference_in_differences",
                "median",
            ),
            n_samples=("sample_id", "nunique"),
        )
        .reset_index()
    )


# ============================================================
# HEATMAP HELPERS
# ============================================================

def symmetric_limit(
    arrays: list[np.ndarray],
    percentile: float = 98,
) -> float:
    """Determine a robust symmetric color limit around zero."""

    values = []

    for array in arrays:
        finite = array[np.isfinite(array)]

        if finite.size:
            values.extend(
                np.abs(finite).tolist()
            )

    if not values:
        return 1.0

    limit = float(
        np.nanpercentile(values, percentile)
    )

    if not np.isfinite(limit) or limit <= 0:
        limit = float(np.nanmax(values))

    if not np.isfinite(limit) or limit <= 0:
        limit = 1.0

    return limit


def make_matrix(
    df: pd.DataFrame,
    value_column: str,
    dada2_order: list[str],
    filtering_order: list[str],
    marker: str,
    dada2_column: str = "dada2_id",
) -> pd.DataFrame:
    """
    Create a DADA2-by-filtering matrix.

    The default index column is dada2_id, which is used by baseline
    effect tables.

    Interaction tables pass treatment_dada2_id explicitly.
    """

    require_columns(
        df,
        [
            "marker",
            dada2_column,
            "filtering_id",
            value_column,
        ],
        "matrix input",
    )

    subset = df.loc[
        df["marker"] == marker
    ].copy()

    if subset.empty:
        return pd.DataFrame(
            index=dada2_order,
            columns=filtering_order,
            dtype=float,
        )

    matrix = subset.pivot_table(
        index=dada2_column,
        columns="filtering_id",
        values=value_column,
        aggfunc="median",
    )

    return matrix.reindex(
        index=dada2_order,
        columns=filtering_order,
    )


def draw_heatmap(
    ax: plt.Axes,
    matrix: pd.DataFrame,
    *,
    title: str,
    color_limit: float,
    colorbar_label: str,
    cmap: str = "RdBu_r",
    annotate: bool = False,
) -> Any:
    """Draw a heatmap centered at zero."""

    values = matrix.to_numpy(dtype=float)

    norm = TwoSlopeNorm(
        vmin=-color_limit,
        vcenter=0,
        vmax=color_limit,
    )

    image = ax.imshow(
        values,
        aspect="auto",
        interpolation="nearest",
        cmap=cmap,
        norm=norm,
    )

    ax.set_title(
        title,
        fontsize=10,
        fontweight="bold",
        pad=9,
    )

    ax.set_xticks(
        np.arange(len(matrix.columns))
    )

    ax.set_xticklabels(
        matrix.columns,
        rotation=55,
        ha="right",
        fontsize=7,
    )

    ax.set_yticks(
        np.arange(len(matrix.index))
    )

    ax.set_yticklabels(
        matrix.index,
        fontsize=8,
    )

    ax.set_xlabel(
        "Filtering configuration",
        fontsize=8,
    )

    ax.set_ylabel(
        "DADA2 configuration",
        fontsize=8,
    )

    ax.set_xticks(
        np.arange(-0.5, len(matrix.columns), 1),
        minor=True,
    )

    ax.set_yticks(
        np.arange(-0.5, len(matrix.index), 1),
        minor=True,
    )

    ax.grid(
        which="minor",
        color="white",
        linewidth=0.5,
    )

    ax.tick_params(
        which="minor",
        bottom=False,
        left=False,
    )

    if annotate:
        for row in range(values.shape[0]):
            for column in range(values.shape[1]):
                value = values[row, column]

                if np.isfinite(value):
                    ax.text(
                        column,
                        row,
                        f"{value:.2f}",
                        ha="center",
                        va="center",
                        fontsize=6,
                    )

    colorbar = plt.colorbar(
        image,
        ax=ax,
        fraction=0.045,
        pad=0.025,
    )

    colorbar.set_label(
        colorbar_label,
        fontsize=8,
    )

    colorbar.ax.tick_params(
        labelsize=7,
    )

    return image


# ============================================================
# FIGURE 1: IMMEDIATE FILTERING EFFECTS
# ============================================================

def plot_immediate_filtering_effects(
    inputs: dict[str, pd.DataFrame],
    output_path: Path,
    filtering_order: list[str],
    dada2_order: list[str],
) -> dict[str, Any]:
    """
    Plot immediate filtering effects.

    Three metrics:
        - Configuration-level ASV retention
        - Environmental sample read retention
        - Environmental sample ASV richness retention

    Values are percentage-point differences from the within-DADA2
    baseline.
    """

    logging.info(
        "Creating immediate filtering effects figure"
    )

    # --------------------------------------------------------
    # Configuration-level ASV retention
    # --------------------------------------------------------

    configuration_effects = matched_baseline_effects(
        inputs["filtering_baseline_effects"]
    )

    configuration_effects = configuration_effects.loc[
        (
            configuration_effects["source_table"]
            == "filtering_summary.tsv"
        )
        & (
            configuration_effects["metric_level"]
            == "configuration"
        )
        & (
            configuration_effects["filtering_id"]
            != "baseline"
        )
    ].copy()

    asv_retention = filter_metric(
        configuration_effects,
        metric="asv_retention",
    )

    # --------------------------------------------------------
    # Environmental sample read retention
    #
    # read_retention is obtained from sample_metrics.tsv,
    # not filtering_summary.tsv.
    # --------------------------------------------------------

    sample_effects = matched_baseline_effects(
        inputs["sample_baseline_effects"]
    )

    sample_read_retention = aggregate_sample_effects(
        sample_effects,
        metric="read_retention",
        environmental_only=True,
    )

    sample_read_retention = sample_read_retention.loc[
        sample_read_retention["filtering_id"] != "baseline"
    ].copy()

    # --------------------------------------------------------
    # Environmental sample ASV richness retention
    # --------------------------------------------------------

    sample_richness = aggregate_sample_effects(
        sample_effects,
        metric="asv_richness_retention",
        environmental_only=True,
    )

    sample_richness = sample_richness.loc[
        sample_richness["filtering_id"] != "baseline"
    ].copy()

    # --------------------------------------------------------
    # Convert proportions to percentage-point differences
    # --------------------------------------------------------

    asv_retention["plot_value"] = (
        pd.to_numeric(
            asv_retention["difference"],
            errors="coerce",
        ) * 100
    )

    sample_read_retention["plot_value"] = (
        pd.to_numeric(
            sample_read_retention["difference"],
            errors="coerce",
        ) * 100
    )

    sample_richness["plot_value"] = (
        pd.to_numeric(
            sample_richness["difference"],
            errors="coerce",
        ) * 100
    )

    treatment_filtering_order = [
        value for value in filtering_order
        if value != "baseline"
    ]

    datasets = [
        (
            "ASV retention",
            asv_retention,
            "plot_value",
        ),
        (
            "Environmental sample read retention",
            sample_read_retention,
            "plot_value",
        ),
        (
            "Environmental sample ASV richness retention",
            sample_richness,
            "plot_value",
        ),
    ]

    matrices = {}

    for marker in MARKERS:
        for title, data, value_column in datasets:
            matrices[(marker, title)] = make_matrix(
                data,
                value_column,
                dada2_order,
                treatment_filtering_order,
                marker,
            )

    color_limits = {}

    for title, _, _ in datasets:
        color_limits[title] = symmetric_limit(
            [
                matrices[(marker, title)].to_numpy(
                    dtype=float
                )
                for marker in MARKERS
            ]
        )

    # --------------------------------------------------------
    # Draw figure
    # --------------------------------------------------------

    fig, axes = plt.subplots(
        nrows=2,
        ncols=3,
        figsize=(19, 10),
        constrained_layout=False,
    )

    for row, marker in enumerate(MARKERS):
        for column, (title, _, _) in enumerate(datasets):
            ax = axes[row, column]

            matrix = matrices[(marker, title)]

            draw_heatmap(
                ax,
                matrix,
                title=f"{marker}: {title}",
                color_limit=color_limits[title],
                colorbar_label=(
                    "Difference from baseline "
                    "(percentage points)"
                ),
            )

    fig.suptitle(
        "Immediate effects of ASV filtering",
        fontsize=16,
        fontweight="bold",
        y=0.985,
    )

    fig.text(
        0.5,
        0.015,
        (
            "Cells show filtering-treatment effects relative to the "
            "baseline filtering configuration within each DADA2 run. "
            "Sample-level read retention and ASV richness retention "
            "are medians across the nine environmental samples. "
            "Mock and NTC samples are excluded."
        ),
        ha="center",
        fontsize=9,
        wrap=True,
    )

    fig.tight_layout(
        rect=[0.01, 0.055, 0.99, 0.95],
        h_pad=2.2,
        w_pad=1.6,
    )

    fig.savefig(
        output_path,
        dpi=FIGURE_DPI,
        bbox_inches="tight",
    )

    plt.close(fig)

    return {
        "rows": (
            len(asv_retention)
            + len(sample_read_retention)
            + len(sample_richness)
        ),
        "asv_retention_rows": len(asv_retention),
        "read_retention_rows": len(sample_read_retention),
        "sample_richness_rows": len(sample_richness),
        "sample_read_retention_aggregation": (
            "Median across environmental samples"
        ),
        "sample_richness_aggregation": (
            "Median across environmental samples"
        ),
    }


# ============================================================
# FIGURE 2: DOWNSTREAM TAXONOMIC EFFECTS
# ============================================================

def prepare_taxon_effects(
    taxonomy_effects: pd.DataFrame,
    marker: str,
    rank: str,
    filtering_order: list[str],
) -> tuple[pd.DataFrame, list[str]]:
    """
    Prepare taxon-specific ASV-retention effects.

    Effects are median differences across DADA2 configurations.
    Taxa are ranked by their maximum absolute median effect across
    filtering configurations.

    Zero-imputed baseline absences are retained because they can
    represent taxa appearing in a treatment relative to baseline.
    """

    data = taxonomy_effects.loc[
        (taxonomy_effects["marker"] == marker)
        & (taxonomy_effects["rank"] == rank)
        & (taxonomy_effects["metric"] == "asvs_retained")
    ].copy()

    data = matched_baseline_effects(data)

    data["difference"] = pd.to_numeric(
        data["difference"],
        errors="coerce",
    )

    data["taxon"] = (
        data["taxon"]
        .fillna("UNASSIGNED")
        .astype(str)
    )

    # Retain only actual filtering treatments.
    data = data.loc[
        data["filtering_id"] != "baseline"
    ].copy()

    if data.empty:
        return pd.DataFrame(), []

    # Summarize across DADA2 configurations using the median.
    summarized = (
        data.groupby(
            [
                "taxon",
                "filtering_id",
            ],
            dropna=False,
        )["difference"]
        .median()
        .reset_index()
    )

    wide = summarized.pivot(
        index="taxon",
        columns="filtering_id",
        values="difference",
    )

    wide = wide.reindex(
        columns=[
            value for value in filtering_order
            if value != "baseline"
        ]
    )

    # Select taxa with the largest absolute observed effects.
    magnitude = (
        wide.abs()
        .max(axis=1)
        .sort_values(
            ascending=False,
            kind="stable",
        )
    )

    selected_taxa = magnitude.head(12).index.tolist()

    wide = wide.reindex(
        index=selected_taxa,
    )

    return wide, selected_taxa


def get_assignment_stability_summary(
    diagnostics: pd.DataFrame,
) -> dict[str, Any]:
    """Summarize shared-ASV assignment stability."""

    asv_changes = diagnostics.loc[
        diagnostics["source_table"]
        == "taxonomy_assignment_changes.tsv"
    ].copy()

    comparisons = diagnostics.loc[
        diagnostics["source_table"]
        == "taxonomy_assignment_comparison.tsv"
    ].copy()

    validation = diagnostics.loc[
        diagnostics["source_table"]
        == "taxonomy_validation.tsv"
    ].copy()

    summary = {
        "asv_comparison_records": len(asv_changes),
        "lineage_changes": int(
            as_boolean(
                asv_changes["lineage_changed"]
            ).sum()
        ),
        "genus_changes": int(
            as_boolean(
                asv_changes["genus_changed"]
            ).sum()
        ),
        "species_changes": int(
            as_boolean(
                asv_changes["species_changed"]
            ).sum()
        ),
        "assignment_status_changes": 0,
        "aggregate_comparison_records": len(comparisons),
        "validation_records": len(validation),
        "validation_passed": int(
            as_boolean(
                validation["matches_expected_asvs"]
            ).sum()
        ),
        "validation_failed": int(
            (~as_boolean(
                validation["matches_expected_asvs"]
            )).sum()
        ),
    }

    if not asv_changes.empty:
        summary["assignment_status_changes"] = int(
            (
                asv_changes["baseline_assignment_status"].fillna("")
                != asv_changes["treatment_assignment_status"].fillna("")
            ).sum()
        )

    valid_agreement = pd.to_numeric(
        comparisons.loc[
            comparisons["rank"].isin(TAXONOMIC_RANKS),
            "assignment_agreement_among_both_assigned",
        ],
        errors="coerce",
    ).dropna()

    summary["shared_assigned_agreement_n"] = len(
        valid_agreement
    )

    summary["shared_assigned_agreement_min"] = (
        float(valid_agreement.min())
        if not valid_agreement.empty
        else np.nan
    )

    summary["shared_assigned_agreement_max"] = (
        float(valid_agreement.max())
        if not valid_agreement.empty
        else np.nan
    )

    return summary


def plot_downstream_taxonomic_effects(
    inputs: dict[str, pd.DataFrame],
    output_path: Path,
    filtering_order: list[str],
) -> dict[str, Any]:
    """
    Plot taxon-specific ASV retention effects and assignment stability.

    Four heatmaps:
        COI genus
        COI species
        ND1 genus
        ND1 species

    Each cell is the median difference in retained ASV count for that
    taxon across DADA2 configurations.

    A shared-ASV assignment stability summary is included beneath
    the heatmaps.
    """

    logging.info(
        "Creating downstream taxonomic effects figure"
    )

    taxonomy_effects = inputs[
        "taxonomy_baseline_effects"
    ]

    diagnostics = inputs[
        "taxonomy_comparison_diagnostics"
    ]

    prepared = {}
    selected = {}

    for marker in MARKERS:
        for rank in TAXONOMIC_RANKS:
            matrix, taxa = prepare_taxon_effects(
                taxonomy_effects,
                marker,
                rank,
                filtering_order,
            )

            prepared[(marker, rank)] = matrix
            selected[(marker, rank)] = taxa

    color_limit = symmetric_limit(
        [
            matrix.to_numpy(dtype=float)
            for matrix in prepared.values()
            if not matrix.empty
        ]
    )

    fig, axes = plt.subplots(
        nrows=2,
        ncols=2,
        figsize=(17, 10),
        constrained_layout=False,
    )

    for row, marker in enumerate(MARKERS):
        for column, rank in enumerate(TAXONOMIC_RANKS):
            ax = axes[row, column]
            matrix = prepared[(marker, rank)]

            if matrix.empty:
                ax.text(
                    0.5,
                    0.5,
                    "No qualifying taxon effects",
                    ha="center",
                    va="center",
                    transform=ax.transAxes,
                )

                ax.set_title(
                    f"{marker}: {rank.title()}",
                    fontsize=10,
                    fontweight="bold",
                )

                ax.set_axis_off()
                continue

            draw_heatmap(
                ax,
                matrix,
                title=(
                    f"{marker}: {rank.title()}-level taxon retention"
                ),
                color_limit=color_limit,
                colorbar_label=(
                    "Difference in retained ASVs"
                ),
            )

            ax.set_ylabel(
                f"{rank.title()} taxon",
                fontsize=8,
            )

    stability = get_assignment_stability_summary(
        diagnostics
    )

    fig.suptitle(
        "Downstream taxonomic effects of ASV filtering",
        fontsize=16,
        fontweight="bold",
        y=0.985,
    )

    agreement_min = stability[
        "shared_assigned_agreement_min"
    ]

    agreement_max = stability[
        "shared_assigned_agreement_max"
    ]

    if np.isfinite(agreement_min) and np.isfinite(agreement_max):
        agreement_text = (
            f"Assignment agreement among shared ASVs assigned at "
            f"both sides (genus/species): "
            f"{agreement_min:.3f}–{agreement_max:.3f}"
        )
    else:
        agreement_text = (
            "Assignment agreement among shared ASVs assigned at "
            "both sides: not available"
        )

    stability_text = (
        "Shared-ASV assignment stability\n"
        f"{stability['asv_comparison_records']:,} ASV-level comparison records | "
        f"{stability['assignment_status_changes']:,} assignment-status changes | "
        f"{stability['lineage_changes']:,} lineage changes | "
        f"{stability['genus_changes']:,} genus changes | "
        f"{stability['species_changes']:,} species changes\n"
        f"{agreement_text} | "
        f"Taxonomy validation: {stability['validation_passed']:,}/"
        f"{stability['validation_records']:,} passed"
    )

    fig.text(
        0.5,
        0.025,
        stability_text,
        ha="center",
        va="bottom",
        fontsize=8.5,
        wrap=True,
        bbox={
            "boxstyle": "round,pad=0.5",
            "facecolor": "white",
            "edgecolor": "0.7",
            "linewidth": 0.8,
        },
    )

    fig.text(
        0.5,
        0.085,
        (
            "Taxon-level effects are median differences in retained ASV "
            "counts across DADA2 configurations. Taxa are selected by "
            "maximum absolute effect. Baseline-absent taxa are retained."
        ),
        ha="center",
        fontsize=8,
        wrap=True,
    )

    fig.tight_layout(
        rect=[0.01, 0.14, 0.99, 0.95],
        h_pad=2.4,
        w_pad=1.7,
    )

    fig.savefig(
        output_path,
        dpi=FIGURE_DPI,
        bbox_inches="tight",
    )

    plt.close(fig)

    return {
        "taxonomy_effect_rows": int(
            len(taxonomy_effects)
        ),
        "selected_taxa": {
            f"{marker}_{rank}": taxa
            for (marker, rank), taxa in selected.items()
        },
        "assignment_stability": stability,
    }


# ============================================================
# FIGURE 3: FILTERING x DADA2 INTERACTIONS
# ============================================================

def prepare_configuration_interactions(
    interactions: pd.DataFrame,
) -> pd.DataFrame:
    """Select configuration-level ASV retention interactions."""

    data = interactions.loc[
        (interactions["source_table"] == "filtering_summary.tsv")
        & (interactions["metric_level"] == "configuration")
        & (interactions["metric"] == "asv_retention")
    ].copy()

    return data


def plot_filtering_dada2_interactions(
    inputs: dict[str, pd.DataFrame],
    output_path: Path,
    filtering_order: list[str],
    dada2_order: list[str],
) -> dict[str, Any]:
    """
    Plot filtering x DADA2 interaction effects.

    Panels:
        - Configuration-level ASV retention
        - Environmental sample read retention
        - Environmental sample ASV richness retention

    Values are difference-in-differences in percentage points.

    Only matched, non-zero-imputed interaction references are plotted.
    """

    logging.info(
        "Creating filtering x DADA2 interaction figure"
    )

    all_interactions = inputs[
        "filtering_interaction_details"
    ]

    observed = matched_observed_interactions(
        all_interactions
    )

    configuration = prepare_configuration_interactions(
        observed
    )

    configuration["plot_value"] = (
        pd.to_numeric(
            configuration["difference_in_differences"],
            errors="coerce",
        ) * 100
    )

    read_retention = aggregate_interaction_samples(
        observed,
        metric="read_retention",
    )

    read_retention["plot_value"] = (
        pd.to_numeric(
            read_retention["difference_in_differences"],
            errors="coerce",
        ) * 100
    )

    richness_retention = aggregate_interaction_samples(
        observed,
        metric="asv_richness_retention",
    )

    richness_retention["plot_value"] = (
        pd.to_numeric(
            richness_retention["difference_in_differences"],
            errors="coerce",
        ) * 100
    )

    datasets = [
        (
            "ASV retention",
            configuration,
        ),
        (
            "Environmental sample read retention",
            read_retention,
        ),
        (
            "Environmental sample ASV richness retention",
            richness_retention,
        ),
    ]

    matrices = {}

    for marker in MARKERS:
        for title, data in datasets:
            matrices[(marker, title)] = make_matrix(
                data,
                "plot_value",
                dada2_order,
                filtering_order,
                marker,
                dada2_column="treatment_dada2_id",
            )

    color_limits = {}

    for title, _ in datasets:
        color_limits[title] = symmetric_limit(
            [
                matrices[(marker, title)].to_numpy(
                    dtype=float
                )
                for marker in MARKERS
            ]
        )

    fig, axes = plt.subplots(
        nrows=2,
        ncols=3,
        figsize=(19, 10),
        constrained_layout=False,
    )

    for row, marker in enumerate(MARKERS):
        for column, (title, _) in enumerate(datasets):
            ax = axes[row, column]

            matrix = matrices[(marker, title)]

            draw_heatmap(
                ax,
                matrix,
                title=f"{marker}: {title}",
                color_limit=color_limits[title],
                colorbar_label=(
                    "Difference-in-differences "
                    "(percentage points)"
                ),
            )

    # --------------------------------------------------------
    # Count records excluded by reference criteria.
    # --------------------------------------------------------

    reference_match = as_boolean(
        all_interactions["interaction_reference_match"]
    )

    zero_imputed = as_boolean(
        all_interactions["interaction_reference_zero_imputed"]
    )

    unmatched_count = int(
        (~reference_match).sum()
    )

    zero_imputed_count = int(
        (reference_match & zero_imputed).sum()
    )

    plotted_reference_count = len(observed)

    fig.suptitle(
        "Interactions between DADA2 and ASV filtering",
        fontsize=16,
        fontweight="bold",
        y=0.985,
    )

    fig.text(
        0.5,
        0.015,
        (
            "Cells show difference-in-differences: the filtering effect "
            "under a treatment DADA2 configuration minus the filtering "
            "effect under baseline DADA2. Sample-level values are medians "
            "across the nine environmental samples. Only matched, "
            "non-zero-imputed references are plotted. "
            f"Excluded: {unmatched_count:,} unmatched and "
            f"{zero_imputed_count:,} zero-imputed records; "
            f"{plotted_reference_count:,} records retained."
        ),
        ha="center",
        fontsize=8.5,
        wrap=True,
    )

    fig.tight_layout(
        rect=[0.01, 0.065, 0.99, 0.95],
        h_pad=2.2,
        w_pad=1.6,
    )

    fig.savefig(
        output_path,
        dpi=FIGURE_DPI,
        bbox_inches="tight",
    )

    plt.close(fig)

    return {
        "all_interaction_rows": len(all_interactions),
        "matched_non_imputed_rows": plotted_reference_count,
        "unmatched_rows_excluded": unmatched_count,
        "zero_imputed_rows_excluded": zero_imputed_count,
        "configuration_asv_retention_rows": len(configuration),
        "environmental_read_retention_rows": len(read_retention),
        "environmental_richness_retention_rows": len(richness_retention),
    }


# ============================================================
# REPORTING
# ============================================================

def format_number(value: Any) -> str:
    """Format report values safely."""

    if value is None:
        return "NA"

    if isinstance(value, (float, np.floating)):
        if not np.isfinite(value):
            return "NA"

        return f"{value:,.3f}"

    if isinstance(value, (int, np.integer)):
        return f"{value:,}"

    return str(value)


def write_visualization_report(
    output_path: Path,
    figure_results: dict[str, dict[str, Any]],
    input_rows: dict[str, int],
    filtering_order: list[str],
    dada2_order: list[str],
) -> None:
    """Write a concise report documenting the figures and exclusions."""

    immediate = figure_results["immediate"]
    taxonomy = figure_results["taxonomy"]
    interactions = figure_results["interactions"]

    stability = taxonomy["assignment_stability"]

    lines = [
        "# ASV Filtering Visualization Report",
        "",
        "## Overview",
        "",
        "This report documents the figures generated from the ASV "
        "filtering synthesis outputs.",
        "",
        "The visualization module is descriptive. It presents the "
        "consequences of filtering and parameter choices and does not "
        "select an optimal filtering configuration or establish "
        "taxonomic truth.",
        "",
        "No analytical synthesis tables are modified.",
        "",
        "## Figures",
        "",
        "### Figure 1: Immediate filtering effects",
        "",
        f"- Output: `{FIGURE_FILES['immediate']}`",
        "- Configuration-level ASV retention is shown as a "
        "percentage-point difference relative to the within-DADA2 "
        "baseline filtering configuration.",
        "- Environmental sample read retention and ASV richness "
        "retention are summarized using medians across the nine "
        "environmental samples.",
        "- Mock and negative-control samples are excluded from the "
        "sample-level visualizations.",
        f"- ASV-retention observations: "
        f"{immediate['asv_retention_rows']:,}",
        f"- Environmental read-retention observations: "
        f"{immediate['read_retention_rows']:,}",
        f"- Environmental sample-richness observations: "
        f"{immediate['sample_richness_rows']:,}",
        "",
        "### Figure 2: Downstream taxonomic effects",
        "",
        f"- Output: `{FIGURE_FILES['taxonomy']}`",
        "- Genus- and species-level taxon retention effects are shown "
        "as differences in retained ASV counts relative to the "
        "within-DADA2 baseline.",
        "- Taxon effects are summarized using the median across "
        "DADA2 configurations.",
        "- The plotted taxa are selected by their maximum absolute "
        "median effect across filtering configurations.",
        "- Baseline-absent taxa are retained in the analysis; their "
        "zero-imputation status is not silently discarded.",
        "",
        "#### Shared-ASV assignment stability",
        "",
        f"- ASV-level comparison records: "
        f"{stability['asv_comparison_records']:,}",
        f"- Assignment-status changes: "
        f"{stability['assignment_status_changes']:,}",
        f"- Lineage changes: {stability['lineage_changes']:,}",
        f"- Genus changes: {stability['genus_changes']:,}",
        f"- Species changes: {stability['species_changes']:,}",
        f"- Aggregate comparison records: "
        f"{stability['aggregate_comparison_records']:,}",
        f"- Taxonomy validation records: "
        f"{stability['validation_records']:,}",
        f"- Validation records passing expected-ASV-count checks: "
        f"{stability['validation_passed']:,}",
        f"- Validation records failing expected-ASV-count checks: "
        f"{stability['validation_failed']:,}",
        "",
        "The assignment comparison results describe consistency among "
        "shared ASVs. They do not imply that every retained ASV received "
        "a taxonomic assignment.",
        "",
        "### Figure 3: DADA2 × filtering interactions",
        "",
        f"- Output: `{FIGURE_FILES['interactions']}`",
        "- Interaction values are difference-in-differences: the "
        "filtering effect under a treatment DADA2 configuration minus "
        "the filtering effect under baseline DADA2.",
        "- ASV retention is evaluated at the configuration level.",
        "- Read retention and ASV richness retention are summarized "
        "across the nine environmental samples using their medians.",
        f"- Total interaction records: "
        f"{interactions['all_interaction_rows']:,}",
        f"- Matched, non-zero-imputed records retained: "
        f"{interactions['matched_non_imputed_rows']:,}",
        f"- Unmatched records excluded: "
        f"{interactions['unmatched_rows_excluded']:,}",
        f"- Zero-imputed records excluded: "
        f"{interactions['zero_imputed_rows_excluded']:,}",
        "",
        "Unmatched and zero-imputed reference comparisons are excluded "
        "from the plotted interaction effects rather than being treated "
        "as observed differences.",
        "",
        "## Configurations represented",
        "",
        "### Filtering configurations",
        "",
    ]

    lines.extend(
        f"- `{value}`"
        for value in filtering_order
    )

    lines.extend(
        [
            "",
            "### DADA2 configurations",
            "",
        ]
    )

    lines.extend(
        f"- `{value}`"
        for value in dada2_order
    )

    lines.extend(
        [
            "",
            "## Input table inventory",
            "",
            "| Input table | Rows loaded |",
            "|---|---:|",
        ]
    )

    for filename, count in input_rows.items():
        lines.append(
            f"| `{filename}` | {count:,} |"
        )

    lines.extend(
        [
            "",
            "## Interpretation",
            "",
            "The figures distinguish immediate ASV and read retention "
            "effects from downstream taxonomic retention and assignment "
            "stability. The interaction figure evaluates whether the "
            "effect of a filtering treatment depends on the DADA2 "
            "configuration.",
            "",
            "These results quantify sensitivity to pipeline choices. "
            "They should not be interpreted as identifying a single "
            "correct filtering threshold or as independently validating "
            "the biological identity of every ASV.",
            "",
        ]
    )

    output_path.write_text(
        "\n".join(lines),
        encoding="utf-8",
    )


def write_manifest(
    output_path: Path,
    figure_results: dict[str, dict[str, Any]],
) -> None:
    """Write a TSV manifest of generated figures."""

    records = [
        {
            "figure_id": "immediate_filtering_effects",
            "filename": FIGURE_FILES["immediate"],
            "title": "Immediate filtering effects",
            "description": (
                "ASV retention, environmental sample read retention, "
                "and environmental sample ASV richness retention "
                "relative to the within-DADA2 filtering baseline"
            ),
            "source_tables": (
                "filtering_baseline_effects.tsv;"
                "sample_baseline_effects.tsv"
            ),
            "observations_used": (
                figure_results["immediate"]["rows"]
            ),
        },
        {
            "figure_id": "downstream_taxonomic_effects",
            "filename": FIGURE_FILES["taxonomy"],
            "title": "Downstream taxonomic effects",
            "description": (
                "Genus- and species-level taxon retention effects "
                "and shared-ASV assignment stability"
            ),
            "source_tables": (
                "taxonomy_baseline_effects.tsv;"
                "taxonomy_comparison_diagnostics.tsv"
            ),
            "observations_used": (
                figure_results["taxonomy"]["taxonomy_effect_rows"]
            ),
        },
        {
            "figure_id": "filtering_dada2_interactions",
            "filename": FIGURE_FILES["interactions"],
            "title": "DADA2 by filtering interactions",
            "description": (
                "Difference-in-differences for ASV retention, "
                "environmental sample read retention, and "
                "environmental sample ASV richness retention"
            ),
            "source_tables": (
                "filtering_interaction_details.tsv"
            ),
            "observations_used": (
                figure_results["interactions"][
                    "matched_non_imputed_rows"
                ]
            ),
        },
    ]

    pd.DataFrame(records).to_csv(
        output_path,
        sep="\t",
        index=False,
    )


# ============================================================
# MAIN
# ============================================================

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Visualize ASV filtering synthesis outputs."
        )
    )

    parser.add_argument(
        "--synthesis-dir",
        type=Path,
        required=True,
        help="Directory containing ASV filtering synthesis TSV files.",
    )

    parser.add_argument(
        "--output-dir",
        type=Path,
        required=True,
        help="Directory for visualization figures and documentation.",
    )

    return parser.parse_args()


def main() -> int:
    configure_logging()

    args = parse_args()

    synthesis_dir = args.synthesis_dir.resolve()
    output_dir = args.output_dir.resolve()

    figures_dir = output_dir / "figures"

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    figures_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    logging.info(
        "ASV filtering visualization started"
    )

    logging.info(
        "Synthesis directory: %s",
        synthesis_dir,
    )

    logging.info(
        "Output directory: %s",
        output_dir,
    )

    try:
        inputs = load_inputs(
            synthesis_dir
        )

        input_rows = {
            filename: len(df)
            for filename, df in inputs.items()
        }

        metadata = inputs[
            "configuration_metadata"
        ]

        filtering_order, dada2_order = (
            get_configuration_orders(metadata)
        )

        logging.info(
            "Filtering configurations: %s",
            len(filtering_order),
        )

        logging.info(
            "DADA2 configurations: %s",
            len(dada2_order),
        )

        logging.info(
            "Environmental samples included: %s",
            len(ENVIRONMENTAL_SAMPLES),
        )

        figure_results = {}

        # ----------------------------------------------------
        # Figure 1
        # ----------------------------------------------------

        figure_results["immediate"] = (
            plot_immediate_filtering_effects(
                inputs,
                figures_dir / FIGURE_FILES["immediate"],
                filtering_order,
                dada2_order,
            )
        )

        # ----------------------------------------------------
        # Figure 2
        # ----------------------------------------------------

        figure_results["taxonomy"] = (
            plot_downstream_taxonomic_effects(
                inputs,
                figures_dir / FIGURE_FILES["taxonomy"],
                filtering_order,
            )
        )

        # ----------------------------------------------------
        # Figure 3
        # ----------------------------------------------------

        figure_results["interactions"] = (
            plot_filtering_dada2_interactions(
                inputs,
                figures_dir / FIGURE_FILES["interactions"],
                filtering_order,
                dada2_order,
            )
        )

        # ----------------------------------------------------
        # Documentation
        # ----------------------------------------------------

        write_manifest(
            output_dir / "visualization_manifest.tsv",
            figure_results,
        )

        write_visualization_report(
            output_dir / "visualization_report.md",
            figure_results,
            input_rows,
            filtering_order,
            dada2_order,
        )

        # ----------------------------------------------------
        # Final inventory
        # ----------------------------------------------------

        logging.info("=" * 80)
        logging.info("ASV FILTERING VISUALIZATION COMPLETE")
        logging.info("=" * 80)

        for figure_id, filename in FIGURE_FILES.items():
            path = figures_dir / filename

            logging.info(
                "%-24s %s (%s bytes)",
                figure_id,
                filename,
                f"{path.stat().st_size:,}",
            )

        logging.info(
            "Manifest: %s",
            output_dir / "visualization_manifest.tsv",
        )

        logging.info(
            "Report:   %s",
            output_dir / "visualization_report.md",
        )

        return 0

    except Exception:
        logging.exception(
            "ASV filtering visualization failed"
        )

        return 1


if __name__ == "__main__":
    sys.exit(main())
