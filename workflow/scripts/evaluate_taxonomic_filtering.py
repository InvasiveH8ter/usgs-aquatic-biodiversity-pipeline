
#!/usr/bin/env python3
"""
Evaluate taxonomy threshold configurations against a registered baseline.

The evaluation compares taxonomy assignments generated from the same
BLAST results and representative ASVs, while varying:

    min_identity
    min_query_coverage

One invocation evaluates all registered taxonomy configurations for a
single marker, DADA2 configuration, and ASV-filtering configuration.

Inputs:
    One taxonomy_assignments.tsv per taxonomy configuration.

Expected assignment columns:
    ASV
    assignment_status
    qualifying_hit_count
    tied_hit_count
    taxonomy
    tax_domain
    tax_phylum
    tax_class
    tax_order
    tax_family
    tax_genus
    tax_species

Outputs:
    taxonomy_run_summary.tsv
    asv_taxonomy_comparison.tsv
    assignment_changes.tsv
    taxonomic_rank_summary.tsv
    threshold_sensitivity.tsv

This script evaluates assignment recovery and taxonomic resolution.
It does not evaluate mock-community recovery, rare-taxon dropout,
or downstream biodiversity metrics.
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path
from typing import Dict
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

TAXONOMIC_RANKS = [
    "domain",
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "species",
]

REQUIRED_COLUMNS = [
    "ASV",
    "assignment_status",
    "qualifying_hit_count",
    "tied_hit_count",
    "taxonomy",
] + [
    f"tax_{rank}"
    for rank in TAXONOMIC_RANKS
]


# ---------------------------------------------------------------------
# Argument parsing and validation
# ---------------------------------------------------------------------

def parse_key_value(value: str, label: str) -> tuple[str, str]:
    """Parse ID=VALUE arguments."""

    if "=" not in value:
        raise ValueError(
            f"Invalid {label} argument {value!r}; expected ID=VALUE."
        )

    key, item = value.split("=", 1)
    key = key.strip()
    item = item.strip()

    if not key or not item:
        raise ValueError(
            f"Invalid {label} argument {value!r}; "
            "both ID and value are required."
        )

    return key, item


def parse_taxonomy_results(values: list[str]) -> Dict[str, Path]:
    """Parse repeated TAXONOMY_ID=PATH arguments."""

    results = {}

    for value in values:
        taxonomy_id, path = parse_key_value(
            value,
            "taxonomy-result",
        )

        if taxonomy_id in results:
            raise ValueError(
                f"Duplicate taxonomy result ID: {taxonomy_id}"
            )

        results[taxonomy_id] = Path(path)

    return results


def parse_taxonomy_configs(values: list[str]) -> Dict[str, dict]:
    """
    Parse repeated arguments in the form:

        TAXONOMY_ID=MIN_IDENTITY,MIN_QUERY_COVERAGE
    """

    configs = {}

    for value in values:
        taxonomy_id, parameters = parse_key_value(
            value,
            "taxonomy-config",
        )

        if taxonomy_id in configs:
            raise ValueError(
                f"Duplicate taxonomy configuration ID: {taxonomy_id}"
            )

        parts = [part.strip() for part in parameters.split(",")]

        if len(parts) != 2:
            raise ValueError(
                f"Invalid taxonomy configuration {value!r}; "
                "expected ID=MIN_IDENTITY,MIN_QUERY_COVERAGE."
            )

        try:
            min_identity = float(parts[0])
            min_coverage = float(parts[1])
        except ValueError as exc:
            raise ValueError(
                f"Non-numeric taxonomy threshold in {value!r}."
            ) from exc

        if not math.isfinite(min_identity):
            raise ValueError(
                f"Non-finite min_identity for {taxonomy_id}."
            )

        if not math.isfinite(min_coverage):
            raise ValueError(
                f"Non-finite min_query_coverage for {taxonomy_id}."
            )

        if not 0 <= min_identity <= 100:
            raise ValueError(
                f"min_identity must be between 0 and 100 "
                f"for {taxonomy_id}."
            )

        if not 0 <= min_coverage <= 100:
            raise ValueError(
                f"min_query_coverage must be between 0 and 100 "
                f"for {taxonomy_id}."
            )

        configs[taxonomy_id] = {
            "min_identity": min_identity,
            "min_query_coverage": min_coverage,
        }

    return configs


# ---------------------------------------------------------------------
# Input
# ---------------------------------------------------------------------

def normalize_text(series: pd.Series) -> pd.Series:
    """Normalize missing taxonomic values to empty strings."""

    return (
        series.fillna("")
        .astype(str)
        .str.strip()
        .replace({
            "nan": "",
            "None": "",
            "NA": "",
        })
    )


def read_assignments(path: Path, taxonomy_id: str) -> pd.DataFrame:
    """Read and validate one taxonomy assignment table."""

    if not path.exists():
        raise FileNotFoundError(
            f"Taxonomy assignment file not found for "
            f"{taxonomy_id}: {path}"
        )

    assignments = pd.read_csv(
        path,
        sep="\t",
        dtype={"ASV": str},
        keep_default_na=False,
    )

    missing_columns = [
        column
        for column in REQUIRED_COLUMNS
        if column not in assignments.columns
    ]

    if missing_columns:
        raise ValueError(
            f"Taxonomy assignment file for {taxonomy_id} "
            f"is missing required columns: {missing_columns}"
        )

    assignments["ASV"] = (
        assignments["ASV"].astype(str).str.strip()
    )

    if assignments["ASV"].eq("").any():
        raise ValueError(
            f"Empty ASV identifiers found for {taxonomy_id}."
        )

    if assignments["ASV"].duplicated().any():
        duplicates = (
            assignments.loc[
                assignments["ASV"].duplicated(),
                "ASV",
            ]
            .head(10)
            .tolist()
        )

        raise ValueError(
            f"Duplicate ASV assignments found for {taxonomy_id}: "
            f"{duplicates}"
        )

    for column in [
        "assignment_status",
        "taxonomy",
        *[f"tax_{rank}" for rank in TAXONOMIC_RANKS],
    ]:
        assignments[column] = normalize_text(
            assignments[column]
        )

    for column in [
        "qualifying_hit_count",
        "tied_hit_count",
    ]:
        assignments[column] = pd.to_numeric(
            assignments[column],
            errors="coerce",
        )

        if assignments[column].isna().any():
            raise ValueError(
                f"Missing or non-numeric {column} values "
                f"for {taxonomy_id}."
            )

        if (assignments[column] < 0).any():
            raise ValueError(
                f"Negative {column} values found for {taxonomy_id}."
            )

    assignments = assignments.sort_values(
        "ASV"
    ).reset_index(drop=True)

    return assignments


# ---------------------------------------------------------------------
# Assignment metrics
# ---------------------------------------------------------------------

def rank_metrics(assignments: pd.DataFrame) -> dict:
    """Calculate assignment counts at each taxonomic rank."""

    total = len(assignments)

    metrics = {
        "n_asvs": total,
        "asvs_with_qualifying_hits": int(
            assignments["qualifying_hit_count"].gt(0).sum()
        ),
        "asvs_assigned": int(
            assignments["taxonomy"].ne("").sum()
        ),
        "asvs_unassigned": int(
            assignments["taxonomy"].eq("").sum()
        ),
        "assignment_fraction": (
            assignments["taxonomy"].ne("").mean()
            if total else 0.0
        ),
        "mean_qualifying_hits_per_asv": (
            assignments["qualifying_hit_count"].mean()
            if total else 0.0
        ),
        "mean_tied_hits_per_asv": (
            assignments["tied_hit_count"].mean()
            if total else 0.0
        ),
    }

    for rank in TAXONOMIC_RANKS:
        column = f"tax_{rank}"
        assigned = assignments[column].ne("")

        metrics[f"asvs_{rank}"] = int(assigned.sum())

        metrics[f"{rank}_assignment_fraction"] = (
            float(assigned.mean()) if total else 0.0
        )

        metrics[f"unique_{rank}_taxa"] = int(
            assignments.loc[assigned, column].nunique()
        )

    return metrics


def create_run_summary(
    assignments_by_id: Dict[str, pd.DataFrame],
    configs: Dict[str, dict],
    marker: str,
    dada2_id: str,
    filtering_id: str,
) -> pd.DataFrame:
    """Create one summary row per taxonomy configuration."""

    records = []

    for taxonomy_id, assignments in assignments_by_id.items():
        metrics = rank_metrics(assignments)

        records.append({
            "marker": marker,
            "dada2_id": dada2_id,
            "filtering_id": filtering_id,
            "taxonomy_id": taxonomy_id,
            **configs[taxonomy_id],
            **metrics,
        })

    return pd.DataFrame(records)


def create_rank_summary(
    assignments_by_id: Dict[str, pd.DataFrame],
    configs: Dict[str, dict],
    marker: str,
    dada2_id: str,
    filtering_id: str,
) -> pd.DataFrame:
    """Create long-form rank-specific assignment summaries."""

    records = []

    for taxonomy_id, assignments in assignments_by_id.items():
        total = len(assignments)

        for rank in TAXONOMIC_RANKS:
            column = f"tax_{rank}"
            assigned = assignments[column].ne("")

            records.append({
                "marker": marker,
                "dada2_id": dada2_id,
                "filtering_id": filtering_id,
                "taxonomy_id": taxonomy_id,
                "min_identity": configs[taxonomy_id]["min_identity"],
                "min_query_coverage": (
                    configs[taxonomy_id]["min_query_coverage"]
                ),
                "rank": rank,
                "asvs_assigned": int(assigned.sum()),
                "asvs_unassigned": int(total - assigned.sum()),
                "unique_taxa": int(
                    assignments.loc[assigned, column].nunique()
                ),
                "assignment_fraction": (
                    float(assigned.mean()) if total else 0.0
                ),
            })

    return pd.DataFrame(records)


# ---------------------------------------------------------------------
# Baseline comparisons
# ---------------------------------------------------------------------

def compare_assignments(
    baseline: pd.DataFrame,
    comparison: pd.DataFrame,
    taxonomy_id: str,
    baseline_id: str,
) -> pd.DataFrame:
    """Compare individual ASV assignments against baseline."""

    baseline_indexed = baseline.set_index("ASV")
    comparison_indexed = comparison.set_index("ASV")

    records = []

    for asv in baseline_indexed.index:
        base = baseline_indexed.loc[asv]
        current = comparison_indexed.loc[asv]

        base_taxonomy = base["taxonomy"]
        current_taxonomy = current["taxonomy"]

        base_assigned = bool(base_taxonomy)
        current_assigned = bool(current_taxonomy)

        if not base_assigned and current_assigned:
            change = "gained_assignment"
        elif base_assigned and not current_assigned:
            change = "lost_assignment"
        elif base_taxonomy != current_taxonomy:
            change = "changed_assignment"
        else:
            change = "unchanged"

        record = {
            "ASV": asv,
            "baseline_id": baseline_id,
            "taxonomy_id": taxonomy_id,
            "baseline_assignment_status": base["assignment_status"],
            "comparison_assignment_status": (
                current["assignment_status"]
            ),
            "baseline_taxonomy": base_taxonomy,
            "comparison_taxonomy": current_taxonomy,
            "baseline_qualifying_hit_count": (
                base["qualifying_hit_count"]
            ),
            "comparison_qualifying_hit_count": (
                current["qualifying_hit_count"]
            ),
            "baseline_tied_hit_count": base["tied_hit_count"],
            "comparison_tied_hit_count": current["tied_hit_count"],
            "assignment_change": change,
            "baseline_assigned": base_assigned,
            "comparison_assigned": current_assigned,
        }

        for rank in TAXONOMIC_RANKS:
            column = f"tax_{rank}"
            base_value = base[column]
            current_value = current[column]

            if not base_value and current_value:
                rank_change = "gained"
            elif base_value and not current_value:
                rank_change = "lost"
            elif base_value != current_value:
                rank_change = "changed"
            else:
                rank_change = "unchanged"

            record[f"baseline_{rank}"] = base_value
            record[f"comparison_{rank}"] = current_value
            record[f"{rank}_change"] = rank_change

        records.append(record)

    return pd.DataFrame(records)


def create_threshold_sensitivity(
    summary: pd.DataFrame,
    baseline_id: str,
) -> pd.DataFrame:
    """Calculate baseline-relative changes in assignment metrics."""

    baseline_rows = summary.loc[
        summary["taxonomy_id"] == baseline_id
    ]

    if len(baseline_rows) != 1:
        raise ValueError(
            f"Expected exactly one baseline summary row for "
            f"{baseline_id}; found {len(baseline_rows)}."
        )

    baseline = baseline_rows.iloc[0]

    comparison_metrics = [
        "asvs_with_qualifying_hits",
        "asvs_assigned",
        "asvs_unassigned",
        "assignment_fraction",
        *[f"asvs_{rank}" for rank in TAXONOMIC_RANKS],
        *[
            f"{rank}_assignment_fraction"
            for rank in TAXONOMIC_RANKS
        ],
        *[
            f"unique_{rank}_taxa"
            for rank in TAXONOMIC_RANKS
        ],
    ]

    records = []

    for _, current in summary.iterrows():
        taxonomy_id = current["taxonomy_id"]

        identity_changed = (
            current["min_identity"] != baseline["min_identity"]
        )

        coverage_changed = (
            current["min_query_coverage"]
            != baseline["min_query_coverage"]
        )

        if identity_changed and coverage_changed:
            changed_parameter = "both"
        elif identity_changed:
            changed_parameter = "min_identity"
        elif coverage_changed:
            changed_parameter = "min_query_coverage"
        else:
            changed_parameter = "baseline"

        record = {
            "marker": current["marker"],
            "dada2_id": current["dada2_id"],
            "filtering_id": current["filtering_id"],
            "baseline_id": baseline_id,
            "taxonomy_id": taxonomy_id,
            "min_identity": current["min_identity"],
            "baseline_min_identity": baseline["min_identity"],
            "min_identity_delta": (
                current["min_identity"] - baseline["min_identity"]
            ),
            "min_query_coverage": current["min_query_coverage"],
            "baseline_min_query_coverage": (
                baseline["min_query_coverage"]
            ),
            "min_query_coverage_delta": (
                current["min_query_coverage"]
                - baseline["min_query_coverage"]
            ),
            "changed_parameter": changed_parameter,
        }

        for metric in comparison_metrics:
            record[f"baseline_{metric}"] = baseline[metric]
            record[f"comparison_{metric}"] = current[metric]
            record[f"delta_{metric}"] = (
                current[metric] - baseline[metric]
            )

        records.append(record)

    return pd.DataFrame(records)

# ---------------------------------------------------------------------
# Supplemental plots
# ---------------------------------------------------------------------

def make_plots(
    summary: pd.DataFrame,
    rank_summary: pd.DataFrame,
    comparisons: pd.DataFrame,
    baseline_id: str,
    plot_dir: Path,
) -> None:
    """
    Generate supplemental plots for taxonomy threshold sensitivity.

    The TSV outputs remain the authoritative evaluation results.
    Figures summarize assignment recovery, taxonomic resolution,
    threshold effects, and baseline-relative assignment changes.
    """

    plot_dir = Path(plot_dir)
    plot_dir.mkdir(parents=True, exist_ok=True)

    # Keep configuration ordering consistent across figures.
    summary = summary.sort_values(
        [
            "min_identity",
            "min_query_coverage",
            "taxonomy_id",
        ]
    ).reset_index(drop=True)

    config_ids = summary["taxonomy_id"].tolist()

    labels = [
        (
            f"{row.taxonomy_id}\n"
            f"I={row.min_identity:g}, C={row.min_query_coverage:g}"
        )
        for row in summary.itertuples(index=False)
    ]

    x = np.arange(len(summary))

    def save_plot(fig, filename: str) -> None:
        fig.tight_layout()
        fig.savefig(
            plot_dir / filename,
            dpi=300,
            bbox_inches="tight",
        )
        plt.close(fig)

    # --------------------------------------------------------------
    # 1. OVERALL ASSIGNMENT RECOVERY
    # --------------------------------------------------------------

    fig, ax = plt.subplots(
        figsize=(max(9, len(summary) * 0.8), 6),
    )

    ax.bar(
        x,
        summary["asvs_assigned"],
        label="Assigned",
    )

    ax.bar(
        x,
        summary["asvs_unassigned"],
        bottom=summary["asvs_assigned"],
        label="Unassigned",
    )

    ax.set_title("Taxonomy assignment recovery")
    ax.set_ylabel("Number of ASVs")
    ax.set_xlabel("Taxonomy configuration")
    ax.set_xticks(x)
    ax.set_xticklabels(
        labels,
        rotation=45,
        ha="right",
    )
    ax.legend()

    save_plot(
        fig,
        "overall_assignment_recovery.png",
    )

    # --------------------------------------------------------------
    # 2. TAXONOMIC RESOLUTION BY RANK
    # --------------------------------------------------------------

    rank_order = TAXONOMIC_RANKS

    rank_fraction = (
        rank_summary.pivot(
            index="taxonomy_id",
            columns="rank",
            values="assignment_fraction",
        )
        .reindex(index=config_ids, columns=rank_order)
    )

    rank_richness = (
        rank_summary.pivot(
            index="taxonomy_id",
            columns="rank",
            values="unique_taxa",
        )
        .reindex(index=config_ids, columns=rank_order)
    )

    fig, axes = plt.subplots(
        2,
        1,
        figsize=(max(10, len(summary) * 0.9), 10),
        sharex=True,
    )

    rank_x = np.arange(len(rank_order))

    # Assignment fraction at each rank.
    for taxonomy_id in config_ids:
        values = rank_fraction.loc[taxonomy_id, rank_order]

        axes[0].plot(
            rank_x,
            values,
            marker="o",
            label=taxonomy_id,
        )

    axes[0].set_title("ASV assignment fraction by taxonomic rank")
    axes[0].set_ylabel("Proportion of ASVs assigned")
    axes[0].set_ylim(0, 1)
    axes[0].set_xticks(rank_x)
    axes[0].set_xticklabels(rank_order)
    axes[0].legend(
        title="Taxonomy configuration",
        bbox_to_anchor=(1.02, 1),
        loc="upper left",
    )

    # Number of unique taxa recovered at each rank.
    for taxonomy_id in config_ids:
        values = rank_richness.loc[taxonomy_id, rank_order]

        axes[1].plot(
            rank_x,
            values,
            marker="o",
            label=taxonomy_id,
        )

    axes[1].set_title("Unique taxa recovered by taxonomic rank")
    axes[1].set_ylabel("Number of unique taxa")
    axes[1].set_xlabel("Taxonomic rank")
    axes[1].set_xticks(rank_x)
    axes[1].set_xticklabels(rank_order)

    save_plot(
        fig,
        "taxonomic_resolution_by_rank.png",
    )

    # --------------------------------------------------------------
    # 3. THRESHOLD EFFECTS ON ASSIGNMENT RECOVERY
    # --------------------------------------------------------------

    fig, ax = plt.subplots(
        figsize=(9, 7),
    )

    points = ax.scatter(
        summary["min_identity"],
        summary["min_query_coverage"],
        c=summary["assignment_fraction"],
        s=100,
        edgecolors="black",
        linewidths=0.5,
    )

    for row in summary.itertuples(index=False):
        ax.annotate(
            row.taxonomy_id,
            (
                row.min_identity,
                row.min_query_coverage,
            ),
            xytext=(5, 5),
            textcoords="offset points",
            fontsize=8,
        )

    colorbar = fig.colorbar(
        points,
        ax=ax,
    )
    colorbar.set_label("Overall assignment fraction")

    ax.set_title(
        "Assignment recovery across taxonomy thresholds"
    )
    ax.set_xlabel("Minimum percent identity")
    ax.set_ylabel("Minimum query coverage")

    save_plot(
        fig,
        "threshold_assignment_recovery.png",
    )

    # --------------------------------------------------------------
    # 4. BASELINE-RELATIVE ASSIGNMENT CHANGES
    # --------------------------------------------------------------

    comparison_configs = [
        taxonomy_id
        for taxonomy_id in config_ids
        if taxonomy_id != baseline_id
    ]

    if not comparisons.empty and comparison_configs:

        change_types = [
            "gained_assignment",
            "lost_assignment",
            "changed_assignment",
        ]

        change_counts = (
            comparisons.groupby(
                ["taxonomy_id", "assignment_change"]
            )
            .size()
            .unstack(fill_value=0)
            .reindex(
                index=comparison_configs,
                columns=change_types,
                fill_value=0,
            )
        )

        fig, ax = plt.subplots(
            figsize=(max(9, len(comparison_configs) * 0.8), 6),
        )

        change_x = np.arange(len(comparison_configs))
        bar_width = 0.25

        for index, change_type in enumerate(change_types):
            offsets = (
                change_x
                + (index - 1) * bar_width
            )

            ax.bar(
                offsets,
                change_counts[change_type],
                width=bar_width,
                label=change_type.replace("_", " "),
            )

        change_labels = [
            next(
                label
                for taxonomy_id, label in zip(config_ids, labels)
                if taxonomy_id == comparison_id
            )
            for comparison_id in comparison_configs
        ]

        ax.set_title(
            "Assignment changes relative to baseline"
        )
        ax.set_ylabel("Number of ASVs")
        ax.set_xlabel("Taxonomy configuration")
        ax.set_xticks(change_x)
        ax.set_xticklabels(
            change_labels,
            rotation=45,
            ha="right",
        )
        ax.legend()

        save_plot(
            fig,
            "baseline_assignment_changes.png",
        )

    # --------------------------------------------------------------
    # 5. BASELINE-RELATIVE CHANGES BY TAXONOMIC RANK
    # --------------------------------------------------------------

    if not comparisons.empty and comparison_configs:

        rank_change_matrix = np.full(
            (
                len(comparison_configs),
                len(TAXONOMIC_RANKS),
            ),
            np.nan,
            dtype=float,
        )

        for row_index, taxonomy_id in enumerate(
            comparison_configs
        ):
            current = comparisons.loc[
                comparisons["taxonomy_id"] == taxonomy_id
            ]

            if current.empty:
                continue

            for column_index, rank in enumerate(
                TAXONOMIC_RANKS
            ):
                change_column = f"{rank}_change"

                if change_column not in current.columns:
                    continue

                rank_change_matrix[
                    row_index,
                    column_index,
                ] = current[change_column].ne(
                    "unchanged"
                ).mean()

        fig, ax = plt.subplots(
            figsize=(
                max(9, len(TAXONOMIC_RANKS) * 1.3),
                max(5, len(comparison_configs) * 0.45),
            ),
        )

        image = ax.imshow(
            rank_change_matrix,
            aspect="auto",
            vmin=0,
            vmax=1,
        )

        colorbar = fig.colorbar(
            image,
            ax=ax,
        )
        colorbar.set_label(
            "Proportion of ASVs with a rank-level change"
        )

        ax.set_title(
            "Taxonomic assignment changes by rank relative to baseline"
        )
        ax.set_xlabel("Taxonomic rank")
        ax.set_ylabel("Taxonomy configuration")
        ax.set_xticks(
            np.arange(len(TAXONOMIC_RANKS))
        )
        ax.set_xticklabels(TAXONOMIC_RANKS)
        ax.set_yticks(
            np.arange(len(comparison_configs))
        )
        ax.set_yticklabels(comparison_configs)

        save_plot(
            fig,
            "baseline_rank_level_changes.png",
        )

# ---------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------

def main() -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Evaluate taxonomy identity and query-coverage "
            "threshold configurations against a baseline."
        )
    )

    parser.add_argument(
        "--taxonomy-result",
        action="append",
        required=True,
        metavar="ID=PATH",
        help=(
            "Taxonomy assignment TSV. Repeat once for each "
            "registered taxonomy configuration."
        ),
    )

    parser.add_argument(
        "--taxonomy-config",
        action="append",
        required=True,
        metavar="ID=IDENTITY,COVERAGE",
        help=(
            "Threshold values for a taxonomy configuration. "
            "Repeat once for each registered configuration."
        ),
    )

    parser.add_argument(
        "--baseline-id",
        default="baseline",
    )

    parser.add_argument(
        "--marker",
        required=True,
    )

    parser.add_argument(
        "--dada2-id",
        required=True,
    )

    parser.add_argument(
        "--filtering-id",
        required=True,
    )

    parser.add_argument(
        "--output-dir",
        required=True,
    )

    args = parser.parse_args()

    try:
        result_paths = parse_taxonomy_results(
            args.taxonomy_result
        )

        configs = parse_taxonomy_configs(
            args.taxonomy_config
        )

        if set(result_paths) != set(configs):
            missing_results = sorted(
                set(configs) - set(result_paths)
            )

            missing_configs = sorted(
                set(result_paths) - set(configs)
            )

            raise ValueError(
                "Taxonomy result/configuration IDs do not match. "
                f"Missing result files: {missing_results}; "
                f"missing configurations: {missing_configs}."
            )

        if args.baseline_id not in configs:
            raise ValueError(
                f"Baseline taxonomy ID {args.baseline_id!r} "
                "was not supplied."
            )

        print("\nLoading taxonomy assignments...")

        assignments_by_id = {}

        for taxonomy_id in configs:
            print(f"  {taxonomy_id}: {result_paths[taxonomy_id]}")

            assignments_by_id[taxonomy_id] = read_assignments(
                result_paths[taxonomy_id],
                taxonomy_id,
            )

        # All configurations must contain the same ASV universe.
        baseline_ids = set(
            assignments_by_id[args.baseline_id]["ASV"]
        )

        for taxonomy_id, assignments in assignments_by_id.items():
            current_ids = set(assignments["ASV"])

            if current_ids != baseline_ids:
                missing = sorted(baseline_ids - current_ids)
                extra = sorted(current_ids - baseline_ids)

                raise ValueError(
                    f"ASV universe differs for {taxonomy_id}. "
                    f"Missing ASVs: {missing[:10]}; "
                    f"additional ASVs: {extra[:10]}."
                )

        print(
            f"\nValidated {len(baseline_ids):,} ASVs "
            f"across {len(assignments_by_id)} taxonomy configurations."
        )

        # Summaries.
        summary = create_run_summary(
            assignments_by_id,
            configs,
            args.marker,
            args.dada2_id,
            args.filtering_id,
        )

        rank_summary = create_rank_summary(
            assignments_by_id,
            configs,
            args.marker,
            args.dada2_id,
            args.filtering_id,
        )

        # ASV-level baseline comparisons.
        baseline = assignments_by_id[args.baseline_id]

        comparison_frames = []

        for taxonomy_id, assignments in assignments_by_id.items():
            if taxonomy_id == args.baseline_id:
                continue

            comparison_frames.append(
                compare_assignments(
                    baseline,
                    assignments,
                    taxonomy_id,
                    args.baseline_id,
                )
            )

        if comparison_frames:
            comparisons = pd.concat(
                comparison_frames,
                ignore_index=True,
            )
        else:
            comparisons = pd.DataFrame()

        if not comparisons.empty:
            changes = comparisons.loc[
                comparisons["assignment_change"] != "unchanged"
            ].copy()
        else:
            changes = pd.DataFrame()

        sensitivity = create_threshold_sensitivity(
            summary,
            args.baseline_id,
        )

        # Output.
        output_dir = Path(args.output_dir)
        output_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        outputs = {
            "taxonomy_run_summary.tsv": summary,
            "asv_taxonomy_comparison.tsv": comparisons,
            "assignment_changes.tsv": changes,
            "taxonomic_rank_summary.tsv": rank_summary,
            "threshold_sensitivity.tsv": sensitivity,
        }

        for filename, frame in outputs.items():
            frame.to_csv(
                output_dir / filename,
                sep="\t",
                index=False,
            )
            
        # ------------------------------------------------------
        # SUPPLEMENTAL PLOTS
        # ------------------------------------------------------

        print("\nGenerating supplemental evaluation plots...")

        make_plots(
            summary=summary,
            rank_summary=rank_summary,
            comparisons=comparisons,
            baseline_id=args.baseline_id,
            plot_dir=output_dir / "plots",
        )    

        # Final validation.
        for taxonomy_id, assignments in assignments_by_id.items():
            if len(assignments) != len(baseline_ids):
                raise RuntimeError(
                    f"Unexpected assignment count for {taxonomy_id}."
                )

            assigned = assignments["taxonomy"].ne("").sum()
            unassigned = assignments["taxonomy"].eq("").sum()

            if assigned + unassigned != len(baseline_ids):
                raise RuntimeError(
                    f"Assignment accounting failed for {taxonomy_id}."
                )

        print("\n" + "=" * 65)
        print("TAXONOMY THRESHOLD EVALUATION COMPLETE")
        print("=" * 65)

        print(f"Marker: {args.marker}")
        print(f"DADA2 configuration: {args.dada2_id}")
        print(f"Filtering configuration: {args.filtering_id}")
        print(f"Baseline taxonomy configuration: {args.baseline_id}")
        print(f"ASVs evaluated: {len(baseline_ids):,}")
        print(f"Taxonomy configurations: {len(configs)}")

        print("\nRun summary:")
        display_columns = [
            "taxonomy_id",
            "min_identity",
            "min_query_coverage",
            "asvs_assigned",
            "asvs_unassigned",
            "genus_assignment_fraction",
            "species_assignment_fraction",
        ]

        print(
            summary[display_columns].to_string(index=False)
        )

        print(
            f"\nASVs with changed assignments: {len(changes):,}"
        )

        print(f"\nOutput directory: {output_dir.resolve()}")

        print("\nOutputs:")
        for filename in outputs:
            print(f"  {filename}")

        print("=" * 65)

        return 0

    except Exception as exc:
        print(
            f"\nERROR: {exc}",
            file=sys.stderr,
        )
        raise


if __name__ == "__main__":
    raise SystemExit(main())
