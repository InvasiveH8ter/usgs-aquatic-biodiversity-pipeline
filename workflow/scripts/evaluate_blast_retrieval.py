#!/usr/bin/env python3

"""
Evaluate BLAST retrieval-depth sensitivity using unfiltered baseline DADA2
representative sequences.

This is a downstream, non-mutating evaluation. It compares BLAST results
generated from the same query ASVs at multiple registered max_target_seqs
settings.

Inputs:
    --blast-result RETRIEVAL_ID=PATH
    --retrieval-config RETRIEVAL_ID=MAX_TARGET_SEQS
    --marker
    --output-dir

Outputs:
    retrieval_summary.tsv
    asv_retrieval_comparison.tsv
    reference_recovery.tsv
    best_hit_stability.tsv

The evaluator distinguishes raw alignment rows from unique query-subject
pairs. Multiple alignment rows for a query-subject pair are reduced to a
representative row using highest bit score, lowest E-value, highest percent
identity, highest query coverage, and longest alignment.

Best-hit stability is assessed using the complete set of subject IDs tied at
the maximum bit score for each query. It does not assign taxonomy.

The script does not rerun BLAST or change any upstream results.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# ============================================================
# BLAST OUTPUT SCHEMA
# ============================================================

BLAST_COLUMNS = [
    "qseqid",
    "sseqid",
    "pident",
    "length",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "qlen",
    "slen",
    "qcovs",
    "stitle",
]

NUMERIC_COLUMNS = [
    "pident",
    "length",
    "mismatch",
    "gapopen",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "qlen",
    "slen",
    "qcovs",
]


# ============================================================
# INPUT PARSING AND READERS
# ============================================================

def parse_id_value(value, label):
    """Parse a command-line ID=VALUE argument."""

    if "=" not in value:
        raise ValueError(
            f"Invalid {label} '{value}'. Expected ID=VALUE."
        )

    identifier, raw_value = value.split("=", 1)

    identifier = identifier.strip()
    raw_value = raw_value.strip()

    if not identifier or not raw_value:
        raise ValueError(
            f"Invalid {label} '{value}'. Both ID and value are required."
        )

    return identifier, raw_value


def parse_blast_results(values):
    results = {}

    for value in values:
        retrieval_id, path = parse_id_value(
            value,
            "--blast-result"
        )

        if retrieval_id in results:
            raise ValueError(
                f"Duplicate BLAST result retrieval ID: {retrieval_id}"
            )

        results[retrieval_id] = Path(path)

    if not results:
        raise ValueError("At least one --blast-result is required.")

    return results


def parse_retrieval_configs(values):
    configs = {}

    for value in values:
        retrieval_id, raw_max_targets = parse_id_value(
            value,
            "--retrieval-config"
        )

        if retrieval_id in configs:
            raise ValueError(
                f"Duplicate retrieval configuration ID: {retrieval_id}"
            )

        try:
            max_targets = int(raw_max_targets)
        except ValueError as exc:
            raise ValueError(
                f"Invalid max_target_seqs for {retrieval_id}: "
                f"{raw_max_targets}"
            ) from exc

        if max_targets < 1:
            raise ValueError(
                f"max_target_seqs must be positive for {retrieval_id}."
            )

        configs[retrieval_id] = max_targets

    if not configs:
        raise ValueError("At least one --retrieval-config is required.")

    return configs


def read_blast_results(path, retrieval_id):
    path = Path(path)

    if not path.exists():
        raise FileNotFoundError(
            f"BLAST result file not found: {path}"
        )

    if path.stat().st_size == 0:
        raise ValueError(
            f"BLAST result file is empty: {path}"
        )

    try:
        frame = pd.read_csv(
            path,
            sep="\t",
            header=None,
            names=BLAST_COLUMNS,
            dtype={
                "qseqid": str,
                "sseqid": str,
                "stitle": str,
            },
            keep_default_na=False,
            comment="#",
        )
    except Exception as exc:
        raise ValueError(
            f"Could not parse BLAST result file for "
            f"{retrieval_id}: {path}"
        ) from exc

    if frame.empty:
        raise ValueError(
            f"BLAST result file contains no alignment records: {path}"
        )

    for column in ["qseqid", "sseqid", "stitle"]:
        frame[column] = (
            frame[column].astype(str).str.strip()
        )

        if (frame[column] == "").any():
            raise ValueError(
                f"Empty {column} value in {retrieval_id}: {path}"
            )

    for column in NUMERIC_COLUMNS:
        frame[column] = pd.to_numeric(
            frame[column],
            errors="raise"
        )

    numeric_values = frame[NUMERIC_COLUMNS].to_numpy(dtype=float)

    if not np.isfinite(numeric_values).all():
        raise ValueError(
            f"Non-finite numeric BLAST values in {retrieval_id}: {path}"
        )

    if (
        (frame["pident"] < 0).any()
        or (frame["pident"] > 100).any()
    ):
        raise ValueError(
            f"Percent identity outside [0, 100] in {retrieval_id}: {path}"
        )

    if (
        (frame["qcovs"] < 0).any()
        or (frame["qcovs"] > 100).any()
    ):
        raise ValueError(
            f"Query coverage outside [0, 100] in {retrieval_id}: {path}"
        )

    if (frame["evalue"] < 0).any():
        raise ValueError(
            f"Negative E-value in {retrieval_id}: {path}"
        )

    if (frame["bitscore"] < 0).any():
        raise ValueError(
            f"Negative bit score in {retrieval_id}: {path}"
        )

    positive_columns = [
        "length",
        "qstart",
        "qend",
        "sstart",
        "send",
        "qlen",
        "slen",
    ]

    for column in positive_columns:
        if (frame[column] <= 0).any():
            raise ValueError(
                f"Non-positive {column} value in {retrieval_id}: {path}"
            )

    nonnegative_columns = ["mismatch", "gapopen"]

    for column in nonnegative_columns:
        if (frame[column] < 0).any():
            raise ValueError(
                f"Negative {column} value in {retrieval_id}: {path}"
            )

    integer_columns = [
        "length",
        "mismatch",
        "gapopen",
        "qstart",
        "qend",
        "sstart",
        "send",
        "qlen",
        "slen",
    ]

    for column in integer_columns:
        values = frame[column].to_numpy(dtype=float)

        if not np.allclose(values, np.round(values)):
            raise ValueError(
                f"Non-integer {column} value in {retrieval_id}: {path}"
            )

        frame[column] = frame[column].astype(np.int64)

    frame["retrieval_id"] = retrieval_id

    return frame


# ============================================================
# VALIDATION
# ============================================================

def validate_inputs(blast_frames, retrieval_configs):
    result_ids = set(blast_frames)
    config_ids = set(retrieval_configs)

    if result_ids != config_ids:
        missing_results = config_ids - result_ids
        missing_configs = result_ids - config_ids

        raise ValueError(
            "BLAST result IDs and retrieval configuration IDs differ. "
            f"Missing result files for: {sorted(missing_results)}; "
            f"missing configurations for: {sorted(missing_configs)}."
        )

    ordered_ids = sorted(
        retrieval_configs,
        key=lambda identifier: (
            retrieval_configs[identifier],
            identifier
        )
    )

    depths = [
        retrieval_configs[identifier]
        for identifier in ordered_ids
    ]

    if len(depths) != len(set(depths)):
        raise ValueError(
            "Each retrieval configuration must have a unique "
            "max_target_seqs value."
        )

    if len(ordered_ids) < 2:
        raise ValueError(
            "At least two retrieval depths are required for "
            "sensitivity evaluation."
        )

    baseline_queries = None
    baseline_query_lengths = None

    for retrieval_id in ordered_ids:
        frame = blast_frames[retrieval_id]

        queries = set(frame["qseqid"])

        query_lengths = (
            frame.groupby("qseqid")["qlen"].nunique().to_dict()
        )

        inconsistent_lengths = [
            query
            for query, count in query_lengths.items()
            if count != 1
        ]

        if inconsistent_lengths:
            raise ValueError(
                f"Query sequence lengths vary within {retrieval_id}. "
                "Examples: "
                + ", ".join(sorted(inconsistent_lengths)[:10])
            )

        current_lengths = (
            frame.groupby("qseqid")["qlen"].first().to_dict()
        )

        if baseline_queries is None:
            baseline_queries = queries
            baseline_query_lengths = current_lengths

        else:
            if queries != baseline_queries:
                missing = baseline_queries - queries
                extra = queries - baseline_queries

                raise ValueError(
                    "Query ASV sets differ across retrieval "
                    "configurations. "
                    f"{retrieval_id}: missing={len(missing)}, "
                    f"extra={len(extra)}."
                )

            changed_lengths = [
                query
                for query in baseline_queries
                if (
                    current_lengths[query]
                    != baseline_query_lengths[query]
                )
            ]

            if changed_lengths:
                raise ValueError(
                    f"Query lengths differ from the first retrieval "
                    f"configuration in {retrieval_id}. Examples: "
                    + ", ".join(sorted(changed_lengths)[:10])
                )

    # A subject accession should have one consistent reference title
    # across all query ASVs and retrieval configurations.

    title_counts = {}

    for frame in blast_frames.values():
        pairs = frame[
            ["sseqid", "stitle"]
        ].drop_duplicates()

        for subject_id, title in pairs.itertuples(
            index=False,
            name=None
        ):
            previous = title_counts.get(subject_id)

            if previous is not None and previous != title:
                raise ValueError(
                    f"Reference subject {subject_id} has inconsistent "
                    "reference titles across BLAST results."
                )

            title_counts[subject_id] = title

    return ordered_ids


# ============================================================
# NORMALIZATION
# ============================================================

def collapse_query_subject_pairs(frame):
    """
    Return one representative alignment per query-subject pair.

    Multiple HSP rows for a pair are reduced deterministically to the
    highest-bit-score row, followed by lowest E-value, highest identity,
    highest query coverage, and longest alignment.
    """

    ordered = frame.sort_values(
        by=[
            "qseqid",
            "sseqid",
            "bitscore",
            "evalue",
            "pident",
            "qcovs",
            "length",
        ],
        ascending=[
            True,
            True,
            False,
            True,
            False,
            False,
            False,
        ],
        kind="mergesort",
    )

    return ordered.drop_duplicates(
        subset=["qseqid", "sseqid"],
        keep="first"
    ).copy()


def safe_ratio(numerator, denominator):
    if denominator == 0:
        return np.nan

    return numerator / denominator


# ============================================================
# METRIC CALCULATIONS
# ============================================================

def calculate_retrieval_summary(
    marker,
    ordered_ids,
    retrieval_configs,
    blast_frames,
    pair_frames
):
    records = []

    for retrieval_id in ordered_ids:
        frame = blast_frames[retrieval_id]
        pairs = pair_frames[retrieval_id]

        hits_per_asv = (
            pairs.groupby("qseqid")["sseqid"].nunique()
        )

        query_count = frame["qseqid"].nunique()

        if len(hits_per_asv) != query_count:
            raise ValueError(
                f"Could not calculate hit counts for every query "
                f"in {retrieval_id}."
            )

        cap = retrieval_configs[retrieval_id]
        at_cap = int((hits_per_asv >= cap).sum())

        records.append({
            "marker": marker,
            "retrieval_id": retrieval_id,
            "max_target_seqs": cap,
            "query_asvs": query_count,
            "alignment_rows": len(frame),
            "query_subject_pairs": len(pairs),
            "unique_reference_sequences": pairs["sseqid"].nunique(),
            "asvs_at_retrieval_cap": at_cap,
            "proportion_asvs_at_cap": safe_ratio(
                at_cap,
                query_count
            ),
            "min_hits_per_asv": int(hits_per_asv.min()),
            "median_hits_per_asv": float(hits_per_asv.median()),
            "max_hits_per_asv": int(hits_per_asv.max()),
        })

    return pd.DataFrame(records)


def calculate_asv_retrieval_comparison(
    marker,
    ordered_ids,
    retrieval_configs,
    pair_frames
):
    records = []
    previous_sets = None

    for retrieval_id in ordered_ids:
        pairs = pair_frames[retrieval_id]

        current_sets = {
            query: set(group["sseqid"])
            for query, group in pairs.groupby("qseqid")
        }

        cap = retrieval_configs[retrieval_id]

        for query in sorted(current_sets):
            subjects = current_sets[query]

            if previous_sets is None:
                new_vs_previous = np.nan
                previous_hit_count = np.nan

            else:
                previous_subjects = previous_sets[query]

                new_vs_previous = len(
                    subjects - previous_subjects
                )

                previous_hit_count = len(previous_subjects)

            records.append({
                "marker": marker,
                "qseqid": query,
                "retrieval_id": retrieval_id,
                "max_target_seqs": cap,
                "unique_subjects_retrieved": len(subjects),
                "previous_depth_unique_subjects": previous_hit_count,
                "new_subjects_vs_previous_depth": new_vs_previous,
                "proportion_of_cap_recovered": safe_ratio(
                    len(subjects),
                    cap
                ),
                "at_retrieval_cap": len(subjects) >= cap,
            })

        previous_sets = current_sets

    return pd.DataFrame(records)


def calculate_reference_recovery(
    marker,
    ordered_ids,
    retrieval_configs,
    pair_frames
):
    pair_lookups = {}

    for retrieval_id in ordered_ids:
        pair_lookups[retrieval_id] = {
            (row.qseqid, row.sseqid): row
            for row in pair_frames[retrieval_id].itertuples(
                index=False
            )
        }

    all_pairs = set()

    for lookup in pair_lookups.values():
        all_pairs.update(lookup)

    records = []

    for query, subject in sorted(all_pairs):
        present_ids = [
            retrieval_id
            for retrieval_id in ordered_ids
            if (query, subject) in pair_lookups[retrieval_id]
        ]

        first_id = present_ids[0]
        first_depth = retrieval_configs[first_id]

        first_row = pair_lookups[first_id][(query, subject)]

        record = {
            "marker": marker,
            "qseqid": query,
            "sseqid": subject,
            "stitle": first_row.stitle,
            "first_retrieval_id": first_id,
            "first_max_target_seqs": first_depth,
            "retrieval_ids_present": ";".join(present_ids),
            "number_of_retrieval_configurations_present": len(
                present_ids
            ),
        }

        for retrieval_id in ordered_ids:
            row = pair_lookups[retrieval_id].get(
                (query, subject)
            )

            record[f"present_{retrieval_id}"] = row is not None

            if row is None:
                record[f"bitscore_{retrieval_id}"] = np.nan
                record[f"pident_{retrieval_id}"] = np.nan
                record[f"qcovs_{retrieval_id}"] = np.nan
                record[f"evalue_{retrieval_id}"] = np.nan

            else:
                record[f"bitscore_{retrieval_id}"] = row.bitscore
                record[f"pident_{retrieval_id}"] = row.pident
                record[f"qcovs_{retrieval_id}"] = row.qcovs
                record[f"evalue_{retrieval_id}"] = row.evalue

        records.append(record)

    return pd.DataFrame(records)


def maximum_bit_score_subjects(pair_frame):
    best = (
        pair_frame.groupby("qseqid")["bitscore"]
        .max()
    )

    best_rows = pair_frame.merge(
        best.rename("maximum_bitscore"),
        left_on="qseqid",
        right_index=True,
        how="inner"
    )

    best_rows = best_rows.loc[
        best_rows["bitscore"] == best_rows["maximum_bitscore"]
    ]

    best_sets = {
        query: set(group["sseqid"])
        for query, group in best_rows.groupby("qseqid")
    }

    return best_sets, best.to_dict()


def calculate_best_hit_stability(
    marker,
    ordered_ids,
    pair_frames
):
    best_sets = {}
    best_scores = {}

    for retrieval_id in ordered_ids:
        sets, scores = maximum_bit_score_subjects(
            pair_frames[retrieval_id]
        )

        best_sets[retrieval_id] = sets
        best_scores[retrieval_id] = scores

    # Compare consecutive depths and the first depth against each later
    # depth. This captures both incremental and overall stability.

    comparisons = []

    for index in range(1, len(ordered_ids)):
        comparisons.append((
            ordered_ids[index - 1],
            ordered_ids[index],
            "consecutive",
        ))

    first_id = ordered_ids[0]

    for later_id in ordered_ids[1:]:
        pair = (
            first_id,
            later_id,
            "baseline_to_depth",
        )

        if not any(
            left == pair[0] and right == pair[1]
            for left, right, _ in comparisons
        ):
            comparisons.append(pair)

    records = []

    for left_id, right_id, comparison_type in comparisons:
        for query in sorted(best_sets[left_id]):
            left_subjects = best_sets[left_id][query]
            right_subjects = best_sets[right_id][query]

            left_score = best_scores[left_id][query]
            right_score = best_scores[right_id][query]

            records.append({
                "marker": marker,
                "qseqid": query,
                "comparison_type": comparison_type,
                "retrieval_id_from": left_id,
                "retrieval_id_to": right_id,
                "best_subject_ids_from": ";".join(
                    sorted(left_subjects)
                ),
                "best_subject_ids_to": ";".join(
                    sorted(right_subjects)
                ),
                "best_subject_count_from": len(left_subjects),
                "best_subject_count_to": len(right_subjects),
                "best_subject_set_identical": (
                    left_subjects == right_subjects
                ),
                "maximum_bitscore_from": left_score,
                "maximum_bitscore_to": right_score,
                "maximum_bitscore_change": (
                    right_score - left_score
                ),
            })

    return pd.DataFrame(records)

# ============================================================
# SUPPLEMENTAL PLOTS
# ============================================================

def make_plots(
    retrieval_summary,
    asv_comparison,
    reference_recovery,
    best_hit_stability,
    plot_dir,
):
    """
    Generate supplemental plots for BLAST retrieval-depth sensitivity.

    The TSV outputs remain the authoritative evaluation results.
    These figures provide visual summaries of retrieval depth,
    per-ASV reference recovery, and best-hit stability.
    """

    plot_dir = Path(plot_dir)
    plot_dir.mkdir(parents=True, exist_ok=True)

    def save_plot(fig, filename):
        fig.tight_layout()
        fig.savefig(
            plot_dir / filename,
            dpi=300,
            bbox_inches="tight",
        )
        plt.close(fig)

    # --------------------------------------------------------
    # 1. RETRIEVAL-DEPTH SUMMARY
    # --------------------------------------------------------

    summary = retrieval_summary.sort_values(
        "max_target_seqs"
    ).copy()

    labels = [
        f"{row.retrieval_id}\n(n={row.max_target_seqs:,})"
        for row in summary.itertuples(index=False)
    ]

    x = np.arange(len(summary))

    fig, axes = plt.subplots(
        1,
        3,
        figsize=(15, 5),
    )

    axes[0].bar(
        x,
        summary["query_subject_pairs"],
    )
    axes[0].set_title("Query-subject pairs")
    axes[0].set_ylabel("Unique query-subject pairs")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(labels)

    axes[1].bar(
        x,
        summary["unique_reference_sequences"],
    )
    axes[1].set_title("Unique reference sequences")
    axes[1].set_ylabel("Unique reference sequences")
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(labels)

    axes[2].bar(
        x,
        summary["proportion_asvs_at_cap"],
    )
    axes[2].set_title("ASVs reaching retrieval cap")
    axes[2].set_ylabel("Proportion of query ASVs")
    axes[2].set_ylim(0, 1)
    axes[2].set_xticks(x)
    axes[2].set_xticklabels(labels)

    fig.suptitle(
        "BLAST retrieval-depth summary",
        fontsize=14,
    )

    save_plot(
        fig,
        "retrieval_depth_summary.png",
    )

    # --------------------------------------------------------
    # 2. PER-ASV RETRIEVAL EFFECTS
    # --------------------------------------------------------

    ordered_ids = summary["retrieval_id"].tolist()

    fig, axes = plt.subplots(
        1,
        2,
        figsize=(13, 5),
    )

    subject_groups = [
        asv_comparison.loc[
            asv_comparison["retrieval_id"] == retrieval_id,
            "unique_subjects_retrieved",
        ].dropna().to_numpy()
        for retrieval_id in ordered_ids
    ]

    subject_labels = [
        f"{retrieval_id}\n(n={int(summary.loc[summary['retrieval_id'] == retrieval_id, 'max_target_seqs'].iloc[0]):,})"
        for retrieval_id in ordered_ids
    ]

    axes[0].boxplot(
        subject_groups,
        tick_labels=subject_labels,
        showfliers=True,
    )
    axes[0].set_title("Unique subjects retrieved per ASV")
    axes[0].set_ylabel("Unique query-subject pairs per ASV")
    axes[0].set_xlabel("Retrieval configuration")

    later_ids = ordered_ids[1:]

    new_subject_groups = [
        asv_comparison.loc[
            asv_comparison["retrieval_id"] == retrieval_id,
            "new_subjects_vs_previous_depth",
        ].dropna().to_numpy()
        for retrieval_id in later_ids
    ]

    new_subject_labels = [
        f"{retrieval_id}\n(n={int(summary.loc[summary['retrieval_id'] == retrieval_id, 'max_target_seqs'].iloc[0]):,})"
        for retrieval_id in later_ids
    ]

    if any(len(group) > 0 for group in new_subject_groups):
        axes[1].boxplot(
            new_subject_groups,
            tick_labels=new_subject_labels,
            showfliers=True,
        )
        axes[1].set_title("New subjects recovered per ASV")
        axes[1].set_ylabel(
            "Additional unique subjects relative to previous depth"
        )
        axes[1].set_xlabel("Retrieval configuration")

    else:
        axes[1].text(
            0.5,
            0.5,
            "No additional retrieval-depth comparisons",
            ha="center",
            va="center",
            transform=axes[1].transAxes,
        )
        axes[1].set_axis_off()

    fig.suptitle(
        "Per-ASV effects of BLAST retrieval depth",
        fontsize=14,
    )

    save_plot(
        fig,
        "asv_retrieval_depth_effects.png",
    )

    # --------------------------------------------------------
    # 3. REFERENCE RECOVERY
    # --------------------------------------------------------

    fig, axes = plt.subplots(
        1,
        2,
        figsize=(13, 5),
    )

    recovered_pairs = []
    recovered_references = []
    newly_recovered_pairs = []

    for retrieval_id in ordered_ids:
        present_column = f"present_{retrieval_id}"

        recovered = reference_recovery.loc[
            reference_recovery[present_column]
        ]

        recovered_pairs.append(len(recovered))
        recovered_references.append(
            recovered["sseqid"].nunique()
        )

        newly_recovered_pairs.append(
            int(
                (
                    reference_recovery["first_retrieval_id"]
                    == retrieval_id
                ).sum()
            )
        )

    axes[0].plot(
        summary["max_target_seqs"],
        recovered_pairs,
        marker="o",
        label="Query-subject pairs",
    )

    axes[0].plot(
        summary["max_target_seqs"],
        recovered_references,
        marker="s",
        label="Unique reference sequences",
    )

    axes[0].set_title("Cumulative reference recovery")
    axes[0].set_xlabel("max_target_seqs")
    axes[0].set_ylabel("Recovered references / pairs")
    axes[0].legend()

    axes[1].bar(
        summary["max_target_seqs"],
        newly_recovered_pairs,
    )
    axes[1].set_title("First recovery at each depth")
    axes[1].set_xlabel("max_target_seqs")
    axes[1].set_ylabel("New query-subject pairs recovered")

    fig.suptitle(
        "Reference recovery across BLAST retrieval depths",
        fontsize=14,
    )

    save_plot(
        fig,
        "reference_recovery.png",
    )

    # --------------------------------------------------------
    # 4. BEST-HIT STABILITY
    # --------------------------------------------------------

    if not best_hit_stability.empty:

        stability = best_hit_stability.copy()

        stability["comparison_label"] = (
            stability["retrieval_id_from"]
            + " → "
            + stability["retrieval_id_to"]
            + "\n"
            + stability["comparison_type"]
        )

        comparison_order = (
            stability[
                [
                    "retrieval_id_from",
                    "retrieval_id_to",
                    "comparison_type",
                    "comparison_label",
                ]
            ]
            .drop_duplicates()
            ["comparison_label"]
            .tolist()
        )

        stability_summary = (
            stability.groupby(
                "comparison_label",
                sort=False,
            )
            ["best_subject_set_identical"]
            .mean()
            .reindex(comparison_order)
        )

        score_groups = [
            stability.loc[
                stability["comparison_label"] == label,
                "maximum_bitscore_change",
            ].dropna().to_numpy()
            for label in comparison_order
        ]

        fig, axes = plt.subplots(
            1,
            2,
            figsize=(14, 5),
        )

        axes[0].bar(
            np.arange(len(stability_summary)),
            stability_summary.to_numpy(),
        )
        axes[0].set_title("Identical best-hit subject sets")
        axes[0].set_ylabel("Proportion of query ASVs")
        axes[0].set_ylim(0, 1)
        axes[0].set_xticks(
            np.arange(len(stability_summary))
        )
        axes[0].set_xticklabels(
            comparison_order,
            rotation=30,
            ha="right",
        )

        axes[1].boxplot(
            score_groups,
            tick_labels=comparison_order,
            showfliers=True,
        )
        axes[1].axhline(
            0,
            linestyle="--",
            linewidth=1,
        )
        axes[1].set_title("Change in maximum bit score")
        axes[1].set_ylabel(
            "Maximum bit score change (to − from)"
        )
        axes[1].set_xticklabels(
            comparison_order,
            rotation=30,
            ha="right",
        )

        fig.suptitle(
            "BLAST best-hit stability across retrieval depths",
            fontsize=14,
        )

        save_plot(
            fig,
            "best_hit_stability.png",
        )

# ============================================================
# MAIN
# ============================================================

def main():
    parser = argparse.ArgumentParser(
        description=(
            "Evaluate BLAST retrieval-depth sensitivity using "
            "unfiltered baseline DADA2 results."
        )
    )

    parser.add_argument(
        "--blast-result",
        action="append",
        required=True,
        metavar="RETRIEVAL_ID=PATH",
        help=(
            "Registered retrieval ID and BLAST TSV path; "
            "repeat once per retrieval configuration."
        ),
    )

    parser.add_argument(
        "--retrieval-config",
        action="append",
        required=True,
        metavar="RETRIEVAL_ID=MAX_TARGET_SEQS",
        help=(
            "Registered retrieval ID and configured hit cap; "
            "repeat once per retrieval configuration."
        ),
    )

    parser.add_argument("--marker", required=True)
    parser.add_argument("--output-dir", required=True)

    args = parser.parse_args()

    blast_paths = parse_blast_results(args.blast_result)
    retrieval_configs = parse_retrieval_configs(
        args.retrieval_config
    )

    if set(blast_paths) != set(retrieval_configs):
        missing_results = set(retrieval_configs) - set(blast_paths)
        missing_configs = set(blast_paths) - set(retrieval_configs)

        raise ValueError(
            "BLAST result IDs and retrieval configuration IDs differ. "
            f"Missing result files for: {sorted(missing_results)}; "
            f"missing configurations for: {sorted(missing_configs)}."
        )

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    print("Loading BLAST retrieval results...")

    blast_frames = {
        retrieval_id: read_blast_results(path, retrieval_id)
        for retrieval_id, path in blast_paths.items()
    }

    print("Validating retrieval configurations and query sets...")

    ordered_ids = validate_inputs(
        blast_frames,
        retrieval_configs
    )

    print("Collapsing query-subject pairs...")

    pair_frames = {
        retrieval_id: collapse_query_subject_pairs(
            blast_frames[retrieval_id]
        )
        for retrieval_id in ordered_ids
    }

    print("Calculating retrieval summary...")

    retrieval_summary = calculate_retrieval_summary(
        args.marker,
        ordered_ids,
        retrieval_configs,
        blast_frames,
        pair_frames
    )

    print("Calculating per-ASV retrieval comparisons...")

    asv_comparison = calculate_asv_retrieval_comparison(
        args.marker,
        ordered_ids,
        retrieval_configs,
        pair_frames
    )

    print("Calculating reference recovery...")

    reference_recovery = calculate_reference_recovery(
        args.marker,
        ordered_ids,
        retrieval_configs,
        pair_frames
    )

    print("Calculating best-hit stability...")

    best_hit_stability = calculate_best_hit_stability(
        args.marker,
        ordered_ids,
        pair_frames
    )

    # --------------------------------------------------------
    # WRITE OUTPUTS
    # --------------------------------------------------------

    retrieval_summary.to_csv(
        output_dir / "retrieval_summary.tsv",
        sep="\t",
        index=False
    )

    asv_comparison.to_csv(
        output_dir / "asv_retrieval_comparison.tsv",
        sep="\t",
        index=False
    )

    reference_recovery.to_csv(
        output_dir / "reference_recovery.tsv",
        sep="\t",
        index=False
    )

    best_hit_stability.to_csv(
        output_dir / "best_hit_stability.tsv",
        sep="\t",
        index=False
    )
    
    # --------------------------------------------------------
    # SUPPLEMENTAL PLOTS
    # --------------------------------------------------------

    print("Generating supplemental evaluation plots...")

    make_plots(
        retrieval_summary=retrieval_summary,
        asv_comparison=asv_comparison,
        reference_recovery=reference_recovery,
        best_hit_stability=best_hit_stability,
        plot_dir=output_dir / "plots",
    )

    print("\nBLAST RETRIEVAL EVALUATION COMPLETE")
    print(f"Marker: {args.marker}")
    print(f"Retrieval configurations: {len(ordered_ids)}")

    for row in retrieval_summary.itertuples(index=False):
        print(
            f"  {row.retrieval_id}: "
            f"{row.query_subject_pairs:,} query-subject pairs; "
            f"{row.unique_reference_sequences:,} unique references; "
            f"{row.asvs_at_retrieval_cap}/{row.query_asvs} ASVs at cap"
        )

    print(
        "Best-hit comparisons with identical subject sets: "
        f"{int(best_hit_stability['best_subject_set_identical'].sum())}/"
        f"{len(best_hit_stability)}"
    )

    print(f"Output: {output_dir}")


if __name__ == "__main__":
    try:
        main()

    except Exception as exc:
        print(f"\nERROR: {exc}", file=sys.stderr)
        raise SystemExit(1)