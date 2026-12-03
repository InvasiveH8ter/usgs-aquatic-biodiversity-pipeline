
#!/usr/bin/env python3
"""
DADA2 effects visualization
===========================

Creates visualizations of the immediate and downstream effects of DADA2
parameter configurations.

Inputs
------
    configuration_metadata.tsv
    integrated_metrics.tsv
    baseline_effects.tsv

All inputs are existing DADA2 synthesis outputs. This script does not rerun
DADA2, taxonomy assignment, or evaluation, and does not calculate new
experimental metrics.

Figures
-------
1. immediate_dada2_effects.png
   - Biological-sample ASV counts
   - Biological-sample read counts
   - Mean non-chimeric read retention
   - Environmental-sample ASV richness
   - Environmental-sample retained-read percentage

2. downstream_taxonomic_effects.png
   - ASV Jaccard similarity
   - ASVs lost and newly detected
   - Taxonomically assigned ASV counts
   - Assignment gains, losses, and taxonomy differences
   - Rank agreement across all shared ASVs
   - Rank agreement among ASVs assigned in both configurations

Design principles
-----------------
- COI and ND1 are displayed separately.
- max_ee_f, max_ee_r, and trunc_q are displayed as separate parameter families.
- Effects are shown relative to the baseline where applicable.
- Environmental samples are displayed individually in sample-level panels.
- Mock and NTC samples are excluded from sample-level visualizations.
- No missing values are imputed.
- No configurations are ranked or designated as optimal.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Iterable

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


# ---------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------

MARKERS = ["COI", "ND1"]

PARAMETER_ORDER = [
    "max_ee_f",
    "max_ee_r",
    "trunc_q",
]

PARAMETER_LABELS = {
    "max_ee_f": "Forward max EE",
    "max_ee_r": "Reverse max EE",
    "trunc_q": "Truncation quality",
}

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

EXCLUDED_SAMPLES = {
    "25-MOCK-A",
    "26-MOCK-B",
    "29-NTC",
}

# These are the configuration-level metrics used in Figure 1.
CONFIGURATION_METRICS = [
    {
        "metric": "asvs_in_biological_samples",
        "title": "Biological-sample ASVs",
        "ylabel": "Difference from baseline (ASVs)",
        "effect_column": "difference",
        "source_table": "run_summary",
    },
    {
        "metric": "biological_table_reads",
        "title": "Biological-sample reads",
        "ylabel": "Difference from baseline (reads)",
        "effect_column": "difference",
        "source_table": "run_summary",
    },
    {
        "metric": "mean_pct_input_non_chimeric",
        "title": "Mean non-chimeric read retention",
        "ylabel": "Difference from baseline (percentage points)",
        "effect_column": "difference_percentage_points",
        "source_table": "run_summary",
    },
]

# These are the sample-level metrics used in Figure 1.
SAMPLE_METRICS = [
    {
        "metric": "table_asvs",
        "title": "Environmental-sample ASV richness",
        "ylabel": "Difference from baseline (ASVs)",
        "effect_column": "difference",
        "source_table": "sample_metrics",
    },
    {
        "metric": "pct_table_reads_of_input",
        "title": "Environmental-sample retained reads",
        "ylabel": "Difference from baseline (percentage points)",
        "effect_column": "difference_percentage_points",
        "source_table": "sample_metrics",
    },
]

TAXONOMY_SUMMARY_METRICS = [
    "asv_jaccard_similarity",
    "baseline_only_asvs_lost",
    "treatment_only_asvs_new",
    "baseline_total_assigned_asvs",
    "treatment_total_assigned_asvs",
    "shared_asvs_assignment_gained",
    "shared_asvs_assignment_lost",
    "shared_asvs_different_taxonomy",
]

RANK_METRICS = [
    "agreement_fraction_all_shared",
    "agreement_fraction_assigned_both",
]

FIGURE_DPI = 300
FIGURE_FORMAT = "png"


# ---------------------------------------------------------------------
# Input handling
# ---------------------------------------------------------------------

def read_tsv(path: Path, required_columns: Iterable[str]) -> pd.DataFrame:
    """Read a TSV and verify that its required columns are present."""

    if not path.exists():
        raise FileNotFoundError(f"Required input file does not exist: {path}")

    frame = pd.read_csv(path, sep="\t", low_memory=False)

    missing = sorted(set(required_columns) - set(frame.columns))

    if missing:
        raise ValueError(
            f"Missing required columns in {path.name}: {missing}"
        )

    return frame


def load_inputs(synthesis_dir: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:

    metadata = read_tsv(
        synthesis_dir / "configuration_metadata.tsv",
        [
            "marker",
            "dada2_id",
            "parameter_name",
            "parameter_value",
            "is_baseline",
        ],
    )

    integrated = read_tsv(
        synthesis_dir / "integrated_metrics.tsv",
        [
            "source_table",
            "metric_level",
            "marker",
            "dada2_id",
            "rank",
            "metric",
            "metric_value",
        ],
    )

    effects = read_tsv(
        synthesis_dir / "baseline_effects.tsv",
        [
            "source_table",
            "metric_level",
            "marker",
            "treatment_dada2_id",
            "sample_id",
            "metric",
            "metric_unit",
            "difference",
            "difference_percentage_points",
            "relative_change_pct",
        ],
    )

    return metadata, integrated, effects


# ---------------------------------------------------------------------
# Configuration metadata and ordering
# ---------------------------------------------------------------------

def prepare_metadata(metadata: pd.DataFrame) -> pd.DataFrame:
    """Prepare parameter metadata for plotting."""

    result = metadata.copy()

    result["parameter_name"] = result["parameter_name"].astype(str)
    result["parameter_value_numeric"] = pd.to_numeric(
        result["parameter_value"],
        errors="coerce",
    )

    result["parameter_order"] = result["parameter_name"].map(
        {name: i for i, name in enumerate(PARAMETER_ORDER)}
    )

    result["is_baseline"] = (
        result["is_baseline"]
        .astype(str)
        .str.lower()
        .isin(["true", "1", "yes"])
    )

    return result


def get_treatment_metadata(
    metadata: pd.DataFrame,
    marker: str,
) -> pd.DataFrame:
    """Return ordered non-baseline configurations for one marker."""

    result = metadata.loc[
        (metadata["marker"] == marker)
        & (~metadata["is_baseline"])
    ].copy()

    result = result.sort_values(
        [
            "parameter_order",
            "parameter_value_numeric",
            "dada2_id",
        ],
        na_position="last",
    )

    return result.reset_index(drop=True)


def treatment_labels(treatments: pd.DataFrame) -> list[str]:
    """Create readable parameter/value labels for the x-axis."""

    labels = []

    for _, row in treatments.iterrows():

        parameter = row["parameter_name"]
        value = row["parameter_value"]

        labels.append(f"{parameter}={value}")

    return labels


def parameter_boundaries(treatments: pd.DataFrame) -> list[int]:
    """Return x-axis boundaries between parameter families."""

    boundaries = []

    previous = None

    for index, parameter in enumerate(treatments["parameter_name"]):

        if previous is not None and parameter != previous:
            boundaries.append(index - 0.5)

        previous = parameter

    return boundaries


def format_treatment_axis(
    ax: plt.Axes,
    treatments: pd.DataFrame,
) -> None:
    """Apply consistent treatment labels and parameter-family separators."""

    labels = treatment_labels(treatments)

    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(
        labels,
        rotation=45,
        ha="right",
        fontsize=7,
    )

    for boundary in parameter_boundaries(treatments):
        ax.axvline(
            boundary,
            color="0.75",
            linewidth=0.8,
            linestyle="--",
            zorder=0,
        )


# ---------------------------------------------------------------------
# Baseline-effect data
# ---------------------------------------------------------------------

def get_configuration_effects(
    effects: pd.DataFrame,
    marker: str,
    metric: str,
    source_table: str,
    effect_column: str,
    treatments: pd.DataFrame,
) -> pd.DataFrame:
    """Retrieve one configuration-level baseline-effect metric."""

    result = effects.loc[
        (effects["marker"] == marker)
        & (effects["source_table"] == source_table)
        & (effects["metric"] == metric)
        & (effects["metric_level"] == "configuration")
    ].copy()

    result = result.rename(
        columns={"treatment_dada2_id": "dada2_id"}
    )

    result = result.merge(
        treatments[["dada2_id", "parameter_name", "parameter_value"]],
        on="dada2_id",
        how="inner",
    )

    result[effect_column] = pd.to_numeric(
        result[effect_column],
        errors="coerce",
    )

    return result


def get_sample_effects(
    effects: pd.DataFrame,
    marker: str,
    metric: str,
    source_table: str,
    effect_column: str,
    treatments: pd.DataFrame,
) -> pd.DataFrame:
    """Retrieve environmental-sample baseline effects for one metric."""

    result = effects.loc[
        (effects["marker"] == marker)
        & (effects["source_table"] == source_table)
        & (effects["metric"] == metric)
        & (effects["metric_level"] == "sample")
    ].copy()

    result = result.rename(
        columns={"treatment_dada2_id": "dada2_id"}
    )

    # Explicitly retain only the nine environmental samples.
    result = result.loc[
        result["sample_id"].isin(ENVIRONMENTAL_SAMPLES)
    ].copy()

    # Explicitly exclude controls as a second safeguard.
    result = result.loc[
        ~result["sample_id"].isin(EXCLUDED_SAMPLES)
    ].copy()

    result = result.merge(
        treatments[["dada2_id", "parameter_name", "parameter_value"]],
        on="dada2_id",
        how="inner",
    )

    result[effect_column] = pd.to_numeric(
        result[effect_column],
        errors="coerce",
    )

    return result


# ---------------------------------------------------------------------
# Figure 1: Immediate DADA2 effects
# ---------------------------------------------------------------------

def plot_configuration_effect(
    ax: plt.Axes,
    data: pd.DataFrame,
    treatments: pd.DataFrame,
    metric_definition: dict,
) -> None:
    """Plot a configuration-level effect relative to baseline."""

    column = metric_definition["effect_column"]

    values = (
        data.set_index("dada2_id")[column]
        .reindex(treatments["dada2_id"])
    )

    x = np.arange(len(treatments))

    ax.axhline(
        0,
        color="black",
        linewidth=0.8,
        linestyle="-",
        zorder=1,
    )

    ax.scatter(
        x,
        values.to_numpy(dtype=float),
        s=32,
        color="black",
        zorder=3,
    )

    ax.plot(
        x,
        values.to_numpy(dtype=float),
        color="0.45",
        linewidth=0.9,
        zorder=2,
    )

    format_treatment_axis(ax, treatments)

    ax.set_title(
        metric_definition["title"],
        loc="left",
        fontsize=10,
        fontweight="bold",
    )

    ax.set_ylabel(
        metric_definition["ylabel"],
        fontsize=8,
    )

    ax.grid(
        axis="y",
        color="0.88",
        linewidth=0.6,
    )


def plot_sample_effect(
    ax: plt.Axes,
    data: pd.DataFrame,
    treatments: pd.DataFrame,
    metric_definition: dict,
) -> None:
    """Plot environmental-sample effects, retaining individual observations."""

    column = metric_definition["effect_column"]

    values = []

    for treatment_id in treatments["dada2_id"]:

        subset = data.loc[
            data["dada2_id"] == treatment_id,
            column,
        ].dropna()

        values.append(subset.to_numpy(dtype=float))

    x = np.arange(len(treatments))

    ax.axhline(
        0,
        color="black",
        linewidth=0.8,
        linestyle="-",
        zorder=1,
    )

    # Boxplots summarize the sample-level distribution. Individual
    # observations are overlaid so no sample-level information is hidden.
    nonempty_positions = [
        index
        for index, array in enumerate(values)
        if len(array) > 0
    ]

    nonempty_values = [
        values[index]
        for index in nonempty_positions
    ]

    if nonempty_values:

        ax.boxplot(
            nonempty_values,
            positions=nonempty_positions,
            widths=0.48,
            showfliers=False,
            patch_artist=False,
            medianprops={"color": "black", "linewidth": 1.2},
            whiskerprops={"color": "0.45", "linewidth": 0.8},
            capprops={"color": "0.45", "linewidth": 0.8},
            boxprops={"color": "0.45", "linewidth": 0.8},
        )

    for position, array in enumerate(values):

        if len(array) == 0:
            continue

        # Deterministic offsets keep the display reproducible.
        offsets = np.linspace(-0.12, 0.12, len(array))

        ax.scatter(
            np.full(len(array), position) + offsets,
            array,
            s=17,
            color="black",
            alpha=0.7,
            zorder=3,
        )

    format_treatment_axis(ax, treatments)

    ax.set_title(
        metric_definition["title"],
        loc="left",
        fontsize=10,
        fontweight="bold",
    )

    ax.set_ylabel(
        metric_definition["ylabel"],
        fontsize=8,
    )

    ax.grid(
        axis="y",
        color="0.88",
        linewidth=0.6,
    )


def create_immediate_effects_figure(
    metadata: pd.DataFrame,
    effects: pd.DataFrame,
    output_path: Path,
) -> dict:
    """Create Figure 1: immediate effects of DADA2 configurations."""

    fig, axes = plt.subplots(
        nrows=5,
        ncols=2,
        figsize=(17, 19),
        constrained_layout=False,
    )

    plotted_rows = 0

    for column, marker in enumerate(MARKERS):

        treatments = get_treatment_metadata(metadata, marker)

        if treatments.empty:
            raise ValueError(
                f"No DADA2 treatment configurations found for {marker}"
            )

        for row, definition in enumerate(CONFIGURATION_METRICS):

            ax = axes[row, column]

            data = get_configuration_effects(
                effects=effects,
                marker=marker,
                metric=definition["metric"],
                source_table=definition["source_table"],
                effect_column=definition["effect_column"],
                treatments=treatments,
            )

            plot_configuration_effect(
                ax,
                data,
                treatments,
                definition,
            )

            plotted_rows += len(data)

        for offset, definition in enumerate(SAMPLE_METRICS):

            row = len(CONFIGURATION_METRICS) + offset
            ax = axes[row, column]

            data = get_sample_effects(
                effects=effects,
                marker=marker,
                metric=definition["metric"],
                source_table=definition["source_table"],
                effect_column=definition["effect_column"],
                treatments=treatments,
            )

            plot_sample_effect(
                ax,
                data,
                treatments,
                definition,
            )

            plotted_rows += len(data)

        axes[0, column].set_title(
            f"{marker} — {axes[0, column].get_title()}",
            loc="left",
            fontsize=11,
            fontweight="bold",
        )

    fig.suptitle(
        "Immediate effects of DADA2 parameter configurations",
        fontsize=15,
        fontweight="bold",
        y=0.995,
    )

    fig.text(
        0.5,
        0.008,
        (
            "All values are differences from the marker-specific baseline. "
            "Sample-level panels include environmental samples only. "
            "Vertical separators distinguish parameter families."
        ),
        ha="center",
        fontsize=9,
    )

    fig.tight_layout(
        rect=[0.025, 0.025, 0.99, 0.975],
        h_pad=2.0,
        w_pad=2.0,
    )

    fig.savefig(
        output_path,
        dpi=FIGURE_DPI,
        bbox_inches="tight",
    )

    plt.close(fig)

    return {
        "figure": output_path.name,
        "title": "Immediate DADA2 effects",
        "description": (
            "Configuration-level and environmental-sample-level "
            "baseline effects on ASV counts and read retention."
        ),
        "source_tables": "baseline_effects.tsv",
        "plotted_rows": plotted_rows,
    }


# ---------------------------------------------------------------------
# Taxonomy data
# ---------------------------------------------------------------------

def get_taxonomy_summary(
    integrated: pd.DataFrame,
    marker: str,
    metric: str,
    treatments: pd.DataFrame,
) -> pd.DataFrame:
    """Retrieve a taxonomy-run summary metric for one marker."""

    result = integrated.loc[
        (integrated["marker"] == marker)
        & (integrated["source_table"] == "taxonomy_run_summary")
        & (integrated["metric"] == metric)
    ].copy()

    result = result.merge(
        treatments[["dada2_id", "parameter_name", "parameter_value"]],
        on="dada2_id",
        how="inner",
    )

    result["metric_value"] = pd.to_numeric(
        result["metric_value"],
        errors="coerce",
    )

    return result


def plot_taxonomy_metric(
    ax: plt.Axes,
    integrated: pd.DataFrame,
    marker: str,
    metric: str,
    treatments: pd.DataFrame,
    title: str,
    ylabel: str,
    ylim: tuple[float, float] | None = None,
) -> int:
    """Plot one taxonomy-run summary metric."""

    data = get_taxonomy_summary(
        integrated,
        marker,
        metric,
        treatments,
    )

    values = (
        data.set_index("dada2_id")["metric_value"]
        .reindex(treatments["dada2_id"])
    )

    x = np.arange(len(treatments))

    ax.scatter(
        x,
        values.to_numpy(dtype=float),
        s=30,
        color="black",
        zorder=3,
    )

    ax.plot(
        x,
        values.to_numpy(dtype=float),
        color="0.45",
        linewidth=0.9,
        zorder=2,
    )

    format_treatment_axis(ax, treatments)

    ax.set_title(
        title,
        loc="left",
        fontsize=10,
        fontweight="bold",
    )

    ax.set_ylabel(ylabel, fontsize=8)

    if ylim is not None:
        ax.set_ylim(*ylim)

    ax.grid(
        axis="y",
        color="0.88",
        linewidth=0.6,
    )

    return len(data)


def plot_assignment_changes(
    ax: plt.Axes,
    integrated: pd.DataFrame,
    marker: str,
    treatments: pd.DataFrame,
) -> int:
    """Plot gains, losses, and different assignments among shared ASVs."""

    metrics = [
        (
            "shared_asvs_assignment_gained",
            "Gained",
            "tab:green",
        ),
        (
            "shared_asvs_assignment_lost",
            "Lost",
            "tab:red",
        ),
        (
            "shared_asvs_different_taxonomy",
            "Different",
            "tab:blue",
        ),
    ]

    x = np.arange(len(treatments))
    offsets = [-0.20, 0.0, 0.20]

    plotted_rows = 0

    for (metric, label, color), offset in zip(metrics, offsets):

        data = get_taxonomy_summary(
            integrated,
            marker,
            metric,
            treatments,
        )

        values = (
            data.set_index("dada2_id")["metric_value"]
            .reindex(treatments["dada2_id"])
        )

        ax.scatter(
            x + offset,
            values.to_numpy(dtype=float),
            s=25,
            label=label,
            color=color,
            zorder=3,
        )

        plotted_rows += len(data)

    ax.axhline(
        0,
        color="black",
        linewidth=0.8,
    )

    format_treatment_axis(ax, treatments)

    ax.set_title(
        "Taxonomic changes among shared ASVs",
        loc="left",
        fontsize=10,
        fontweight="bold",
    )

    ax.set_ylabel(
        "Number of shared ASVs",
        fontsize=8,
    )

    ax.legend(
        frameon=False,
        fontsize=7,
        ncol=3,
        loc="upper right",
    )

    ax.grid(
        axis="y",
        color="0.88",
        linewidth=0.6,
    )

    return plotted_rows



def plot_rank_agreement(
    ax: plt.Axes,
    integrated: pd.DataFrame,
    marker: str,
    metric: str,
    treatments: pd.DataFrame,
    title: str,
) -> int:
    """Plot genus- and species-level agreement as a treatment-by-rank heatmap."""

    data = integrated.loc[
        (integrated["marker"] == marker)
        & (integrated["source_table"] == "taxonomy_rank_comparison")
        & (integrated["metric"] == metric)
    ].copy()

    data = data.merge(
        treatments[["dada2_id", "parameter_name", "parameter_value"]],
        on="dada2_id",
        how="inner",
    )

    data["metric_value"] = pd.to_numeric(
        data["metric_value"],
        errors="coerce",
    )

    # Normalize rank names and retain only genus and species.
    data["rank"] = (
        data["rank"]
        .astype("string")
        .str.strip()
        .str.lower()
    )

    rank_order = ["genus", "species"]

    data = data.loc[
        data["rank"].isin(rank_order)
    ].copy()

    # Check whether genus- and species-level data are available.
    available_ranks = [
        rank
        for rank in rank_order
        if rank in data["rank"].dropna().unique()
    ]

    if not available_ranks:
        ax.text(
            0.5,
            0.5,
            "No genus or species rank data available",
            ha="center",
            va="center",
            transform=ax.transAxes,
            fontsize=9,
        )

        ax.set_title(
            title,
            loc="left",
            fontsize=10,
            fontweight="bold",
        )

        return len(data)

    # Construct treatment-by-rank matrix.
    matrix = (
        data.pivot_table(
            index="rank",
            columns="dada2_id",
            values="metric_value",
            aggfunc="first",
        )
        .reindex(index=available_ranks)
        .reindex(columns=treatments["dada2_id"])
    )

    image = ax.imshow(
        matrix.to_numpy(dtype=float),
        aspect="auto",
        interpolation="nearest",
        vmin=0,
        vmax=1,
        cmap="viridis",
    )

    ax.set_yticks(range(len(available_ranks)))
    ax.set_yticklabels(
        [rank.capitalize() for rank in available_ranks],
        fontsize=7,
    )

    format_treatment_axis(ax, treatments)

    ax.set_title(
        title,
        loc="left",
        fontsize=10,
        fontweight="bold",
    )

    ax.set_xlabel(
        "DADA2 treatment configuration",
        fontsize=8,
    )

    colorbar = plt.colorbar(
        image,
        ax=ax,
        fraction=0.035,
        pad=0.02,
    )

    colorbar.set_label(
        "Agreement fraction",
        fontsize=7,
    )

    colorbar.ax.tick_params(labelsize=7)

    return len(data)



# ---------------------------------------------------------------------
# Figure 2: Downstream taxonomic effects
# ---------------------------------------------------------------------

def create_taxonomic_effects_figure(
    metadata: pd.DataFrame,
    integrated: pd.DataFrame,
    output_path: Path,
) -> dict:
    """Create Figure 2: downstream taxonomic effects."""

    fig, axes = plt.subplots(
        nrows=6,
        ncols=2,
        figsize=(17, 22),
        constrained_layout=False,
    )

    plotted_rows = 0

    for column, marker in enumerate(MARKERS):

        treatments = get_treatment_metadata(metadata, marker)

        if treatments.empty:
            raise ValueError(
                f"No DADA2 treatment configurations found for {marker}"
            )

        plotted_rows += plot_taxonomy_metric(
            axes[0, column],
            integrated,
            marker,
            "asv_jaccard_similarity",
            treatments,
            "ASV overlap with baseline",
            "Jaccard similarity",
            ylim=(0, 1.05),
        )

        axes[0, column].axhline(
            1,
            color="0.5",
            linewidth=0.8,
            linestyle="--",
        )

        # ASVs lost from baseline and newly detected in the treatment.
        lost = get_taxonomy_summary(
            integrated,
            marker,
            "baseline_only_asvs_lost",
            treatments,
        )

        new = get_taxonomy_summary(
            integrated,
            marker,
            "treatment_only_asvs_new",
            treatments,
        )

        ax = axes[1, column]

        x = np.arange(len(treatments))

        lost_values = (
            lost.set_index("dada2_id")["metric_value"]
            .reindex(treatments["dada2_id"])
        )

        new_values = (
            new.set_index("dada2_id")["metric_value"]
            .reindex(treatments["dada2_id"])
        )

        ax.scatter(
            x - 0.12,
            lost_values.to_numpy(dtype=float),
            s=28,
            color="tab:red",
            label="Baseline ASVs lost",
            zorder=3,
        )

        ax.scatter(
            x + 0.12,
            new_values.to_numpy(dtype=float),
            s=28,
            color="tab:blue",
            label="Treatment-only ASVs",
            zorder=3,
        )

        format_treatment_axis(ax, treatments)

        ax.set_title(
            "ASV turnover relative to baseline",
            loc="left",
            fontsize=10,
            fontweight="bold",
        )

        ax.set_ylabel("Number of ASVs", fontsize=8)

        ax.legend(
            frameon=False,
            fontsize=7,
        )

        ax.grid(
            axis="y",
            color="0.88",
            linewidth=0.6,
        )

        plotted_rows += len(lost) + len(new)

        # Baseline and treatment total assigned ASV counts.
        baseline_assigned = get_taxonomy_summary(
            integrated,
            marker,
            "baseline_total_assigned_asvs",
            treatments,
        )

        treatment_assigned = get_taxonomy_summary(
            integrated,
            marker,
            "treatment_total_assigned_asvs",
            treatments,
        )

        ax = axes[2, column]

        baseline_values = (
            baseline_assigned.set_index("dada2_id")["metric_value"]
            .reindex(treatments["dada2_id"])
        )

        treatment_values = (
            treatment_assigned.set_index("dada2_id")["metric_value"]
            .reindex(treatments["dada2_id"])
        )

        ax.plot(
            x,
            baseline_values.to_numpy(dtype=float),
            marker="o",
            markersize=4,
            linewidth=1,
            color="0.35",
            label="Baseline assigned ASVs",
        )

        ax.plot(
            x,
            treatment_values.to_numpy(dtype=float),
            marker="o",
            markersize=4,
            linewidth=1,
            color="tab:blue",
            label="Treatment assigned ASVs",
        )

        format_treatment_axis(ax, treatments)

        ax.set_title(
            "Total taxonomically assigned ASVs",
            loc="left",
            fontsize=10,
            fontweight="bold",
        )

        ax.set_ylabel("Assigned ASVs", fontsize=8)

        ax.legend(
            frameon=False,
            fontsize=7,
        )

        ax.grid(
            axis="y",
            color="0.88",
            linewidth=0.6,
        )

        plotted_rows += len(baseline_assigned) + len(treatment_assigned)

        plotted_rows += plot_assignment_changes(
            axes[3, column],
            integrated,
            marker,
            treatments,
        )

        plotted_rows += plot_rank_agreement(
            axes[4, column],
            integrated,
            marker,
            "agreement_fraction_all_shared",
            treatments,
            "Rank agreement across all shared ASVs",
        )

        plotted_rows += plot_rank_agreement(
            axes[5, column],
            integrated,
            marker,
            "agreement_fraction_assigned_both",
            treatments,
            "Rank agreement among ASVs assigned in both",
        )

        axes[0, column].set_title(
            f"{marker} — {axes[0, column].get_title()}",
            loc="left",
            fontsize=11,
            fontweight="bold",
        )

    fig.suptitle(
        "Downstream taxonomic effects of DADA2 parameter configurations",
        fontsize=15,
        fontweight="bold",
        y=0.995,
    )

    fig.text(
        0.5,
        0.008,
        (
            "Taxonomy comparisons are relative to the marker-specific "
            "baseline. ASV turnover is distinguished from taxonomic "
            "reassignment among shared ASVs. Rank agreement is shown "
            "separately for all shared ASVs and those assigned in both."
        ),
        ha="center",
        fontsize=9,
    )

    fig.tight_layout(
        rect=[0.025, 0.025, 0.99, 0.975],
        h_pad=2.0,
        w_pad=2.0,
    )

    fig.savefig(
        output_path,
        dpi=FIGURE_DPI,
        bbox_inches="tight",
    )

    plt.close(fig)

    return {
        "figure": output_path.name,
        "title": "Downstream taxonomic effects",
        "description": (
            "ASV overlap and turnover, taxonomically assigned ASV counts, "
            "assignment changes among shared ASVs, and rank-level agreement."
        ),
        "source_tables": "integrated_metrics.tsv",
        "plotted_rows": plotted_rows,
    }


# ---------------------------------------------------------------------
# Manifest and report
# ---------------------------------------------------------------------

def write_manifest(
    records: list[dict],
    output_path: Path,
) -> None:
    """Write a TSV manifest describing generated figures."""

    pd.DataFrame(records).to_csv(
        output_path,
        sep="\t",
        index=False,
    )


def write_report(
    records: list[dict],
    output_path: Path,
) -> None:
    """Write a concise Markdown report."""

    lines = [
        "# DADA2 visualization report",
        "",
        "## Scope",
        "",
        "Visualizations summarize existing DADA2 synthesis outputs. "
        "No DADA2 processing, taxonomy assignment, or new experimental "
        "metric calculations were performed.",
        "",
        "## Figure inventory",
        "",
    ]

    for record in records:

        lines.extend(
            [
                f"### {record['title']}",
                "",
                f"- File: `{record['figure']}`",
                f"- Description: {record['description']}",
                f"- Source: `{record['source_tables']}`",
                f"- Source rows plotted: {record['plotted_rows']}",
                "",
            ]
        )

    lines.extend(
        [
            "## Visualization conventions",
            "",
            "- COI and ND1 are displayed separately.",
            "- Parameter families are kept separate.",
            "- Configuration effects are relative to baseline.",
            "- Environmental samples are shown individually in sample-level panels.",
            "- Mock and NTC samples are excluded.",
            "- Missing values are not imputed.",
            "- No configuration is ranked or designated as optimal.",
            "",
        ]
    )

    output_path.write_text(
        "\n".join(lines),
        encoding="utf-8",
    )


# ---------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------

def parse_args() -> argparse.Namespace:

    parser = argparse.ArgumentParser(
        description="Visualize DADA2 synthesis effects."
    )

    parser.add_argument(
        "--synthesis-dir",
        required=True,
        type=Path,
        help="Directory containing DADA2 synthesis TSV files.",
    )

    parser.add_argument(
        "--output-dir",
        required=True,
        type=Path,
        help="Output directory for figures and reports.",
    )

    return parser.parse_args()


def main() -> None:

    args = parse_args()

    synthesis_dir = args.synthesis_dir.resolve()
    output_dir = args.output_dir.resolve()

    figures_dir = output_dir / "figures"

    figures_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    metadata, integrated, effects = load_inputs(synthesis_dir)

    metadata = prepare_metadata(metadata)

    # Verify that both expected markers are represented.
    available_markers = set(metadata["marker"].dropna().unique())

    missing_markers = set(MARKERS) - available_markers

    if missing_markers:
        raise ValueError(
            f"Missing marker configurations: {sorted(missing_markers)}"
        )

    records = []

    immediate_path = (
        figures_dir / "immediate_dada2_effects.png"
    )

    records.append(
        create_immediate_effects_figure(
            metadata,
            effects,
            immediate_path,
        )
    )

    taxonomy_path = (
        figures_dir / "downstream_taxonomic_effects.png"
    )

    records.append(
        create_taxonomic_effects_figure(
            metadata,
            integrated,
            taxonomy_path,
        )
    )

    write_manifest(
        records,
        output_dir / "visualization_manifest.tsv",
    )

    write_report(
        records,
        output_dir / "visualization_report.md",
    )

    print("=" * 72)
    print("DADA2 VISUALIZATION COMPLETE")
    print("=" * 72)

    for record in records:
        print(
            f"{record['figure']}: "
            f"{record['plotted_rows']} source rows plotted"
        )

    print()
    print(f"Output directory: {output_dir}")
    print(f"Figures directory: {figures_dir}")
    print("Manifest: visualization_manifest.tsv")
    print("Report: visualization_report.md")


if __name__ == "__main__":
    main()
