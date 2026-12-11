
#!/usr/bin/env python3

"""
Visualize stringency evaluation results across complete profiles.

Profiles:
    permissive
    medium
    strict

Branches:
    filtered
    unfiltered

Inputs:
    DADA2, filtering, and taxonomy evaluation CSV outputs.

Outputs:
    results/stringency/visualization/{marker}/
        dada2/
        filtering/
        taxonomy/
        visualization_metadata.json
        visualization.log

Evaluation CSVs are read-only inputs. This script does not modify them.

Mock and NTC samples are excluded from environmental sample-level plots.
They remain present in the original evaluation tables.
"""

from __future__ import annotations

import argparse
import json
import logging
import re
from datetime import datetime, timezone
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


# =============================================================================
# CONFIGURATION
# =============================================================================

PROFILE_ORDER = ["permissive", "medium", "strict"]

BRANCH_ORDER = ["unfiltered", "filtered"]

RANK_ORDER = [
    "domain",
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "species",
]

FIGURE_DPI = 300
FIGURE_FORMAT = "png"

# Control classes are excluded from environmental sample-level plots.
CONTROL_PATTERN = re.compile(
    r"mock|ntc|negative|blank|control",
    flags=re.IGNORECASE,
)


# =============================================================================
# LOGGING AND INPUT VALIDATION
# =============================================================================

def configure_logging(outdir: Path) -> None:
    outdir.mkdir(parents=True, exist_ok=True)

    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s | %(levelname)s | %(message)s",
        handlers=[
            logging.FileHandler(outdir / "visualization.log"),
            logging.StreamHandler(),
        ],
        force=True,
    )


def read_csv(path: Path, required_columns: list[str]) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(f"Required evaluation file not found: {path}")

    df = pd.read_csv(path)

    missing = sorted(set(required_columns) - set(df.columns))

    if missing:
        raise ValueError(
            f"Missing required columns in {path}:\n"
            f"  {missing}\n"
            f"  Available columns: {list(df.columns)}"
        )

    logging.info("Loaded %s (%s rows)", path.name, len(df))

    return df


def validate_profiles(df: pd.DataFrame, path: Path) -> None:
    if "profile_id" not in df.columns:
        return

    observed = set(df["profile_id"].dropna().astype(str))
    expected = set(PROFILE_ORDER)

    missing = expected - observed

    if missing:
        raise ValueError(
            f"{path} is missing expected profiles: {sorted(missing)}"
        )


def environmental_samples(df: pd.DataFrame) -> pd.DataFrame:
    """Return sample-level records excluding recognized controls."""

    if "sample_class" not in df.columns:
        raise ValueError("Sample-level table lacks sample_class.")

    classes = df["sample_class"].fillna("").astype(str)

    return df.loc[~classes.str.contains(CONTROL_PATTERN)].copy()


def ordered_profiles(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()

    df["profile_id"] = pd.Categorical(
        df["profile_id"],
        categories=PROFILE_ORDER,
        ordered=True,
    )

    return df.sort_values("profile_id")


def ordered_ranks(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()

    df["rank"] = pd.Categorical(
        df["rank"].astype(str).str.lower(),
        categories=RANK_ORDER,
        ordered=True,
    )

    return df.sort_values("rank")


# =============================================================================
# FIGURE UTILITIES
# =============================================================================

def save_figure(fig: plt.Figure, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)

    fig.tight_layout()

    fig.savefig(
        path,
        dpi=FIGURE_DPI,
        bbox_inches="tight",
        format=FIGURE_FORMAT,
    )

    plt.close(fig)

    logging.info("Created %s", path)


def profile_barplot(
    df: pd.DataFrame,
    value_column: str,
    ylabel: str,
    title: str,
    output: Path,
    percent: bool = False,
) -> None:
    df = ordered_profiles(df)

    fig, ax = plt.subplots(figsize=(8, 5))

    values = df[value_column].astype(float)

    if percent:
        values = values * 100

    ax.bar(
        df["profile_id"].astype(str),
        values,
    )

    ax.set_xlabel("Stringency profile")
    ax.set_ylabel(ylabel)
    ax.set_title(title)

    save_figure(fig, output)


def branch_profile_plot(
    df: pd.DataFrame,
    value_column: str,
    ylabel: str,
    title: str,
    output: Path,
    percent: bool = False,
) -> None:
    fig, ax = plt.subplots(figsize=(9, 5))

    for branch in BRANCH_ORDER:
        subset = df.loc[df["branch"] == branch].copy()
        subset = ordered_profiles(subset)

        if subset.empty:
            continue

        values = subset[value_column].astype(float)

        if percent:
            values = values * 100

        ax.plot(
            subset["profile_id"].astype(str),
            values,
            marker="o",
            label=branch,
        )

    ax.set_xlabel("Stringency profile")
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.legend(title="Taxonomy branch")

    save_figure(fig, output)


# =============================================================================
# DADA2 VISUALIZATIONS
# =============================================================================

def visualize_dada2(
    dada2_dir: Path,
    output_dir: Path,
) -> list[str]:

    generated = []

    summary_path = dada2_dir / "run_summary.csv"

    summary = read_csv(
        summary_path,
        [
            "profile_id",
            "asv_count",
            "total_reads",
        ],
    )

    validate_profiles(summary, summary_path)

    profile_barplot(
        summary,
        "asv_count",
        "ASV count",
        "DADA2 ASV richness by stringency profile",
        output_dir / "dada2_asv_counts.png",
    )
    generated.append("dada2/dada2_asv_counts.png")

    profile_barplot(
        summary,
        "total_reads",
        "Total non-chimeric reads",
        "DADA2 read totals by stringency profile",
        output_dir / "dada2_total_reads.png",
    )
    generated.append("dada2/dada2_total_reads.png")

    sample_path = dada2_dir / "sample_metrics.csv"

    samples = read_csv(
        sample_path,
        [
            "profile_id",
            "sample_id",
            "sample_class",
            "total_reads",
            "asv_richness",
        ],
    )

    validate_profiles(samples, sample_path)

    samples = environmental_samples(samples)

    if samples.empty:
        logging.warning(
            "No environmental samples available for DADA2 sample plots."
        )
        return generated

    samples = ordered_profiles(samples)

    richness = (
        samples.groupby("profile_id", observed=False)["asv_richness"]
        .agg(["mean", "median"])
        .reset_index()
    )

    fig, ax = plt.subplots(figsize=(8, 5))

    ax.plot(
        richness["profile_id"].astype(str),
        richness["mean"],
        marker="o",
        label="Mean",
    )

    ax.plot(
        richness["profile_id"].astype(str),
        richness["median"],
        marker="s",
        label="Median",
    )

    ax.set_xlabel("Stringency profile")
    ax.set_ylabel("ASVs per environmental sample")
    ax.set_title("DADA2 environmental sample richness")
    ax.legend()

    save_figure(fig, output_dir / "dada2_sample_richness.png")
    generated.append("dada2/dada2_sample_richness.png")

    reads = (
        samples.groupby("profile_id", observed=False)["total_reads"]
        .agg(["mean", "median"])
        .reset_index()
    )

    fig, ax = plt.subplots(figsize=(8, 5))

    ax.plot(
        reads["profile_id"].astype(str),
        reads["mean"],
        marker="o",
        label="Mean",
    )

    ax.plot(
        reads["profile_id"].astype(str),
        reads["median"],
        marker="s",
        label="Median",
    )

    ax.set_xlabel("Stringency profile")
    ax.set_ylabel("Reads per environmental sample")
    ax.set_title("DADA2 environmental sample read counts")
    ax.legend()

    save_figure(fig, output_dir / "dada2_sample_reads.png")
    generated.append("dada2/dada2_sample_reads.png")

    return generated


# =============================================================================
# FILTERING VISUALIZATIONS
# =============================================================================

def visualize_filtering(
    filtering_dir: Path,
    output_dir: Path,
) -> list[str]:

    generated = []

    summary_path = filtering_dir / "run_summary.csv"

    summary = read_csv(
        summary_path,
        [
            "profile_id",
            "asv_retention",
            "read_retention",
            "unfiltered_asv_count",
            "filtered_asv_count",
            "unfiltered_reads",
            "filtered_reads",
        ],
    )

    validate_profiles(summary, summary_path)

    profile_barplot(
        summary,
        "asv_retention",
        "ASV retention (%)",
        "ASV retention after filtering",
        output_dir / "filtering_asv_retention.png",
        percent=True,
    )
    generated.append("filtering/filtering_asv_retention.png")

    profile_barplot(
        summary,
        "read_retention",
        "Read retention (%)",
        "Read retention after filtering",
        output_dir / "filtering_read_retention.png",
        percent=True,
    )
    generated.append("filtering/filtering_read_retention.png")

    # Environmental sample-level metrics.
    sample_path = filtering_dir / "sample_metrics.csv"

    samples = read_csv(
        sample_path,
        [
            "profile_id",
            "sample_id",
            "sample_class",
            "read_retention",
            "unfiltered_asv_richness",
            "filtered_asv_richness",
        ],
    )

    validate_profiles(samples, sample_path)

    samples = environmental_samples(samples)
    samples = ordered_profiles(samples)

    if not samples.empty:
        richness = (
            samples.groupby("profile_id", observed=False)[
                ["unfiltered_asv_richness", "filtered_asv_richness"]
            ]
            .mean()
            .reset_index()
        )

        x = np.arange(len(richness))
        width = 0.36

        fig, ax = plt.subplots(figsize=(8, 5))

        ax.bar(
            x - width / 2,
            richness["unfiltered_asv_richness"],
            width,
            label="Before filtering",
        )

        ax.bar(
            x + width / 2,
            richness["filtered_asv_richness"],
            width,
            label="After filtering",
        )

        ax.set_xticks(x)
        ax.set_xticklabels(richness["profile_id"].astype(str))
        ax.set_xlabel("Stringency profile")
        ax.set_ylabel("Mean ASVs per environmental sample")
        ax.set_title("Environmental sample richness before and after filtering")
        ax.legend()

        save_figure(fig, output_dir / "filtering_sample_richness.png")
        generated.append("filtering/filtering_sample_richness.png")

        retention = (
            samples.groupby("profile_id", observed=False)["read_retention"]
            .agg(["mean", "median"])
            .reset_index()
        )

        fig, ax = plt.subplots(figsize=(8, 5))

        ax.plot(
            retention["profile_id"].astype(str),
            retention["mean"] * 100,
            marker="o",
            label="Mean",
        )

        ax.plot(
            retention["profile_id"].astype(str),
            retention["median"] * 100,
            marker="s",
            label="Median",
        )

        ax.set_xlabel("Stringency profile")
        ax.set_ylabel("Read retention (%)")
        ax.set_title("Environmental sample read retention")
        ax.legend()

        save_figure(fig, output_dir / "filtering_sample_read_retention.png")
        generated.append("filtering/filtering_sample_read_retention.png")

    # ASV prevalence before and after filtering.
    asv_path = filtering_dir / "asv_metrics.csv"

    asvs = read_csv(
        asv_path,
        [
            "profile_id",
            "unfiltered_prevalence",
            "filtered_prevalence",
        ],
    )

    validate_profiles(asvs, asv_path)

    fig, axes = plt.subplots(
        1,
        len(PROFILE_ORDER),
        figsize=(15, 4.5),
        sharex=True,
        sharey=True,
    )

    for ax, profile in zip(axes, PROFILE_ORDER):
        subset = asvs.loc[asvs["profile_id"] == profile]

        ax.hist(
            subset["unfiltered_prevalence"].dropna(),
            bins=20,
            alpha=0.6,
            label="Before filtering",
        )

        ax.hist(
            subset["filtered_prevalence"].dropna(),
            bins=20,
            alpha=0.6,
            label="After filtering",
        )

        ax.set_title(profile)
        ax.set_xlabel("Sample prevalence")

    axes[0].set_ylabel("Number of ASVs")
    axes[-1].legend()

    fig.suptitle("ASV prevalence before and after filtering")

    save_figure(fig, output_dir / "filtering_asv_prevalence.png")
    generated.append("filtering/filtering_asv_prevalence.png")

    return generated


# =============================================================================
# TAXONOMY VISUALIZATIONS
# =============================================================================

def visualize_taxonomy(
    taxonomy_dir: Path,
    output_dir: Path,
) -> list[str]:

    generated = []

    summary_path = taxonomy_dir / "run_summary.csv"

    summary = read_csv(
        summary_path,
        [
            "profile_id",
            "branch",
            "assignment_rate",
            "asvs_input",
            "asvs_assigned",
        ],
    )

    validate_profiles(summary, summary_path)

    branch_profile_plot(
        summary,
        "assignment_rate",
        "ASVs assigned (%)",
        "Overall taxonomy assignment rate",
        output_dir / "taxonomy_assignment_rate.png",
        percent=True,
    )
    generated.append("taxonomy/taxonomy_assignment_rate.png")

    # Assignment fraction by taxonomic rank.
    rank_path = taxonomy_dir / "rank_summary.csv"

    ranks = read_csv(
        rank_path,
        [
            "profile_id",
            "branch",
            "rank",
            "assignment_fraction",
        ],
    )

    validate_profiles(ranks, rank_path)
    ranks = ordered_ranks(ranks)

    fig, ax = plt.subplots(figsize=(10, 6))

    for branch in BRANCH_ORDER:
        for profile in PROFILE_ORDER:
            subset = ranks.loc[
                (ranks["branch"] == branch)
                & (ranks["profile_id"] == profile)
            ].sort_values("rank")

            if subset.empty:
                continue

            ax.plot(
                subset["rank"].astype(str),
                subset["assignment_fraction"] * 100,
                marker="o",
                label=f"{profile} ({branch})",
            )

    ax.set_xlabel("Taxonomic rank")
    ax.set_ylabel("ASVs assigned (%)")
    ax.set_title("Taxonomic resolution by profile and branch")
    ax.legend(fontsize=8, ncol=2)

    save_figure(fig, output_dir / "taxonomy_rank_assignment.png")
    generated.append("taxonomy/taxonomy_rank_assignment.png")

    # Assignment status.
    status_path = taxonomy_dir / "assignment_status_summary.csv"

    statuses = read_csv(
        status_path,
        [
            "profile_id",
            "branch",
            "assignment_status",
            "asv_count",
            "asv_fraction",
        ],
    )

    validate_profiles(statuses, status_path)

    status_summary = (
        statuses.groupby(
            ["profile_id", "branch", "assignment_status"],
            observed=False,
        )["asv_fraction"]
        .sum()
        .reset_index()
    )

    status_pivot = status_summary.pivot_table(
        index=["profile_id", "branch"],
        columns="assignment_status",
        values="asv_fraction",
        aggfunc="sum",
        fill_value=0,
        observed=False,
    )

    fig, ax = plt.subplots(figsize=(11, 6))

    status_pivot.plot(
        kind="bar",
        stacked=True,
        ax=ax,
    )

    ax.set_xlabel("Profile and branch")
    ax.set_ylabel("Fraction of input ASVs")
    ax.set_title("Taxonomy assignment-status composition")
    ax.legend(title="Assignment status", bbox_to_anchor=(1.02, 1))

    save_figure(fig, output_dir / "taxonomy_assignment_status.png")
    generated.append("taxonomy/taxonomy_assignment_status.png")

    # Taxonomic composition.
    composition_path = taxonomy_dir / "taxonomy_composition.csv"

    composition = read_csv(
        composition_path,
        [
            "profile_id",
            "branch",
            "rank",
            "taxon",
            "asv_count",
            "asv_fraction",
        ],
    )

    validate_profiles(composition, composition_path)

    # Prefer species-level composition when available; otherwise use genus.
    available_ranks = set(
        composition["rank"].dropna().astype(str).str.lower()
    )

    composition_rank = (
        "species" if "species" in available_ranks
        else "genus" if "genus" in available_ranks
        else None
    )

    if composition_rank is not None:
        comp = composition.loc[
            composition["rank"].astype(str).str.lower()
            == composition_rank
        ].copy()

        # Use the top ten taxa across all profiles and branches.
        top_taxa = (
            comp.groupby("taxon")["asv_count"]
            .sum()
            .nlargest(10)
            .index
        )

        comp["taxon_group"] = np.where(
            comp["taxon"].isin(top_taxa),
            comp["taxon"],
            "Other",
        )

        comp = (
            comp.groupby(
                ["profile_id", "branch", "taxon_group"],
                observed=False,
            )["asv_fraction"]
            .sum()
            .reset_index()
        )

        comp["profile_branch"] = (
            comp["profile_id"].astype(str)
            + " ("
            + comp["branch"].astype(str)
            + ")"
        )

        pivot = comp.pivot_table(
            index="profile_branch",
            columns="taxon_group",
            values="asv_fraction",
            aggfunc="sum",
            fill_value=0,
        )

        fig, ax = plt.subplots(figsize=(12, 6))

        pivot.plot(
            kind="bar",
            stacked=True,
            ax=ax,
        )

        ax.set_xlabel("Profile and branch")
        ax.set_ylabel("Fraction of ASVs")
        ax.set_title(
            f"Taxonomic composition at {composition_rank} level"
        )
        ax.legend(title=composition_rank, bbox_to_anchor=(1.02, 1))

        save_figure(fig, output_dir / "taxonomy_composition.png")
        generated.append("taxonomy/taxonomy_composition.png")
    else:
        logging.warning(
            "No species or genus rank found; skipping composition plot."
        )

    # Pairwise profile agreement.
    agreement_path = taxonomy_dir / "pairwise_profile_agreement.csv"

    agreement = read_csv(
        agreement_path,
        [
            "comparison_type",
            "branch",
            "profile_a",
            "profile_b",
            "rank",
            "agreement_all_shared",
            "agreement_both_assigned",
        ],
    )

    agreement = ordered_ranks(agreement)

    fig, axes = plt.subplots(
        1,
        2,
        figsize=(14, 5),
        sharey=True,
    )

    for ax, metric, title in [
        (
            axes[0],
            "agreement_all_shared",
            "Agreement across all shared ASVs",
        ),
        (
            axes[1],
            "agreement_both_assigned",
            "Agreement among ASVs assigned in both",
        ),
    ]:
        for branch in BRANCH_ORDER:
            subset = agreement.loc[
                agreement["branch"] == branch
            ]

            if "comparison_type" in subset.columns:
                subset = subset.loc[
                    subset["comparison_type"].astype(str).str.contains(
                        "profile",
                        case=False,
                        na=False,
                    )
                ]

            grouped = (
                subset.groupby("rank", observed=False)[metric]
                .mean()
                .reset_index()
                .sort_values("rank")
            )

            if not grouped.empty:
                ax.plot(
                    grouped["rank"].astype(str),
                    grouped[metric] * 100,
                    marker="o",
                    label=branch,
                )

        ax.set_title(title)
        ax.set_xlabel("Taxonomic rank")
        ax.legend(title="Branch")

    axes[0].set_ylabel("Taxonomic agreement (%)")

    fig.suptitle("Pairwise taxonomy agreement across profiles")

    save_figure(fig, output_dir / "taxonomy_pairwise_agreement.png")
    generated.append("taxonomy/taxonomy_pairwise_agreement.png")

    # Agreement between filtered and unfiltered taxonomy assignments.
    fu_path = taxonomy_dir / "filtered_unfiltered_agreement.csv"

    fu = read_csv(
        fu_path,
        [
            "profile_id",
            "rank",
            "agreement_all_shared",
            "agreement_both_assigned",
        ],
    )

    validate_profiles(fu, fu_path)
    fu = ordered_ranks(fu)

    fig, axes = plt.subplots(
        1,
        2,
        figsize=(14, 5),
        sharey=True,
    )

    for ax, metric, title in [
        (
            axes[0],
            "agreement_all_shared",
            "Agreement across all shared ASVs",
        ),
        (
            axes[1],
            "agreement_both_assigned",
            "Agreement among ASVs assigned in both",
        ),
    ]:
        for profile in PROFILE_ORDER:
            subset = fu.loc[
                fu["profile_id"] == profile
            ].sort_values("rank")

            if not subset.empty:
                ax.plot(
                    subset["rank"].astype(str),
                    subset[metric] * 100,
                    marker="o",
                    label=profile,
                )

        ax.set_title(title)
        ax.set_xlabel("Taxonomic rank")
        ax.legend(title="Profile")

    axes[0].set_ylabel("Taxonomic agreement (%)")

    fig.suptitle("Filtered versus unfiltered taxonomy agreement")

    save_figure(fig, output_dir / "taxonomy_filtered_unfiltered_agreement.png")
    generated.append(
        "taxonomy/taxonomy_filtered_unfiltered_agreement.png"
    )

    return generated


# =============================================================================
# MAIN
# =============================================================================

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Visualize stringency evaluation results."
    )

    parser.add_argument("--marker", required=True)
    parser.add_argument("--dada2-dir", type=Path, required=True)
    parser.add_argument("--filtering-dir", type=Path, required=True)
    parser.add_argument("--taxonomy-dir", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)

    args = parser.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)
    configure_logging(args.outdir)

    logging.info("Starting stringency visualization")
    logging.info("Marker: %s", args.marker)

    generated = []

    generated.extend(
        visualize_dada2(
            args.dada2_dir,
            args.outdir / "dada2",
        )
    )

    generated.extend(
        visualize_filtering(
            args.filtering_dir,
            args.outdir / "filtering",
        )
    )

    generated.extend(
        visualize_taxonomy(
            args.taxonomy_dir,
            args.outdir / "taxonomy",
        )
    )

    metadata = {
        "marker": args.marker,
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "profiles": PROFILE_ORDER,
        "branches": BRANCH_ORDER,
        "input_directories": {
            "dada2": str(args.dada2_dir),
            "filtering": str(args.filtering_dir),
            "taxonomy": str(args.taxonomy_dir),
        },
        "output_directory": str(args.outdir),
        "generated_plots": generated,
        "sample_level_control_exclusion": (
            "Samples with sample_class matching mock, ntc, negative, "
            "blank, or control are excluded from environmental "
            "sample-level plots."
        ),
    }

    metadata_path = args.outdir / "visualization_metadata.json"

    with metadata_path.open("w", encoding="utf-8") as handle:
        json.dump(metadata, handle, indent=2)

    logging.info(
        "Visualization complete: %s plots generated",
        len(generated),
    )


if __name__ == "__main__":
    main()
