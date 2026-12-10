#!/usr/bin/env python3
"""
Evaluate DADA2 denoising configurations across markers.

Direct evaluation
-----------------
Evaluates DADA2 read recovery, feature-table composition, ASV prevalence,
sample-level richness, and ASV-set differences.

Downstream taxonomy evaluation
------------------------------
Evaluates the taxonomic consequences of DADA2 configuration changes using
pre-generated taxonomy assignment artifacts.

For every DADA2 configuration, taxonomy assignments are compared using:
    - The registered baseline filtering configuration
    - The registered baseline taxonomy configuration

Taxonomy comparisons distinguish:
    - ASVs shared between baseline and treatment
    - ASVs lost relative to baseline
    - ASVs newly recovered relative to baseline
    - Shared ASVs with unchanged taxonomy
    - Shared ASVs with changed taxonomy
    - Shared ASVs assigned in only one configuration

Taxonomic comparisons are performed independently at each rank.

Inputs
------
DADA2 exports:
    results/ofat/exports/dada2/{marker}/{dada2_id}/
        feature-table/feature-table.tsv
        rep-seqs/dna-sequences.fasta
        denoising-stats.tsv

Taxonomy artifacts:
    results/ofat/taxonomy/{marker}/{dada2_id}/
        unfiltered/{baseline_taxonomy_id}/
        taxonomy_assignments.tsv

Configuration:
    config/config.yml
    config/ofat_experiments.yml

Outputs
-------
Evaluation:
    results/ofat/evaluation/dada2/
        run_summary.tsv
        sample_metrics.tsv
        asv_prevalence.tsv
        input_validation.tsv
        pairwise_config_comparison.tsv
        sample_config_comparison.tsv
        taxonomy_run_summary.tsv
        taxonomy_assignment_comparison.tsv
        taxonomy_assignment_changes.tsv
        taxonomy_rank_comparison.tsv

Plots:
    results/ofat/evaluation/dada2/plots/

This script is downstream and non-mutating. It does not modify DADA2
outputs, representative sequences, BLAST results, or taxonomy assignments.
"""

from __future__ import annotations

import argparse
import itertools
import re
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import yaml


# ============================================================
# CONSTANTS
# ============================================================

TAXONOMIC_RANKS = [
    "domain",
    "phylum",
    "class",
    "order",
    "family",
    "genus",
    "species",
]

TAXONOMY_REQUIRED_COLUMNS = [
    "ASV",
    "assignment_status",
    "taxonomy",
] + [
    f"tax_{rank}"
    for rank in TAXONOMIC_RANKS
]


# ============================================================
# CONFIGURATION AND INPUT HELPERS
# ============================================================

def load_yaml(path: Path) -> dict:
    if not path.exists():
        raise FileNotFoundError(
            f"Configuration file not found: {path}"
        )

    with path.open("r", encoding="utf-8") as handle:
        data = yaml.safe_load(handle)

    return data or {}


def safe_name(value: str) -> str:
    return re.sub(
        r"[^A-Za-z0-9_.-]+",
        "_",
        str(value),
    )


def read_feature_table(path: Path) -> pd.DataFrame:
    """
    Read a BIOM-converted feature-table TSV.

    BIOM exports commonly contain a comment line before the actual
    header. The first line is skipped, preserving the feature-table
    header.
    """

    if not path.exists():
        raise FileNotFoundError(
            f"Feature table not found: {path}"
        )

    table = pd.read_csv(
        path,
        sep="\t",
        skiprows=1,
    )

    if table.empty or table.shape[1] < 2:
        raise ValueError(
            f"Feature table appears empty or malformed: {path}"
        )

    first_col = table.columns[0]

    table = table.rename(
        columns={first_col: "ASV_ID"}
    )

    table["ASV_ID"] = table["ASV_ID"].astype(str).str.strip()

    if table["ASV_ID"].eq("").any():
        raise ValueError(
            f"Feature table contains empty ASV IDs: {path}"
        )

    if table["ASV_ID"].duplicated().any():
        duplicates = (
            table.loc[
                table["ASV_ID"].duplicated(),
                "ASV_ID",
            ]
            .astype(str)
            .tolist()
        )

        raise ValueError(
            f"Feature table contains duplicate ASV IDs: "
            f"{duplicates[:10]}"
        )

    table = table.set_index("ASV_ID")

    if table.columns.duplicated().any():
        duplicates = table.columns[
            table.columns.duplicated()
        ].tolist()

        raise ValueError(
            f"Feature table contains duplicate sample columns: "
            f"{duplicates[:10]}"
        )

    table.columns = table.columns.astype(str).str.strip()

    if (table.columns == "").any():
        raise ValueError(
            f"Feature table contains empty sample IDs: {path}"
        )

    for column in table.columns:

        values = pd.to_numeric(
            table[column],
            errors="coerce",
        )

        if values.isna().any():
            raise ValueError(
                f"Feature table contains missing or non-numeric "
                f"counts in sample {column}: {path}"
            )

        if (values < 0).any():
            raise ValueError(
                f"Feature table contains negative counts "
                f"in sample {column}: {path}"
            )

        if ((values % 1) != 0).any():
            raise ValueError(
                f"Feature table contains non-integer counts "
                f"in sample {column}: {path}"
            )

        table[column] = values.astype("int64")

    return table


def read_fasta(path: Path) -> Dict[str, str]:
    """
    Read FASTA identifiers and nucleotide sequences.

    Full sequences are retained so shared ASV IDs can be checked
    across DADA2 configurations.
    """

    if not path.exists():
        raise FileNotFoundError(
            f"Representative-sequence FASTA not found: {path}"
        )

    sequences = {}
    current_id = None
    sequence_parts = []

    with path.open("r", encoding="utf-8") as handle:

        for line in handle:

            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):

                if current_id is not None:

                    if current_id in sequences:
                        raise ValueError(
                            f"Duplicate FASTA identifier: {current_id}"
                        )

                    sequences[current_id] = "".join(
                        sequence_parts
                    ).upper()

                current_id = line[1:].split()[0]

                if not current_id:
                    raise ValueError(
                        f"Empty FASTA identifier in {path}"
                    )

                sequence_parts = []

            else:

                if current_id is None:
                    raise ValueError(
                        f"FASTA sequence encountered before header: "
                        f"{path}"
                    )

                sequence_parts.append(line)

    if current_id is not None:

        if current_id in sequences:
            raise ValueError(
                f"Duplicate FASTA identifier: {current_id}"
            )

        sequences[current_id] = "".join(
            sequence_parts
        ).upper()

    if not sequences:
        raise ValueError(
            f"No sequences found in FASTA: {path}"
        )

    empty_sequences = [
        sequence_id
        for sequence_id, sequence in sequences.items()
        if not sequence
    ]

    if empty_sequences:
        raise ValueError(
            "FASTA contains empty sequences: "
            + ", ".join(empty_sequences[:10])
        )

    return sequences


def normalize_stats_columns(stats: pd.DataFrame) -> pd.DataFrame:
    """Normalize QIIME/DADA2 stats headers."""

    rename = {}

    for column in stats.columns:

        key = re.sub(
            r"[^a-z0-9]+",
            "_",
            str(column).strip().lower(),
        ).strip("_")

        if key == "sample_id":
            rename[column] = "SampleID"

        elif key == "input":
            rename[column] = "input"

        elif key == "filtered":
            rename[column] = "filtered"

        elif key == "denoised":
            rename[column] = "denoised"

        elif key == "merged":
            rename[column] = "merged"

        elif key == "non_chimeric":
            rename[column] = "non_chimeric"

        elif key.startswith("percentage_of_input_passed_filter"):
            rename[column] = "pct_input_passed_filter"

        elif key.startswith("percentage_of_input_merged"):
            rename[column] = "pct_input_merged"

        elif key.startswith("percentage_of_input_non_chimeric"):
            rename[column] = "pct_input_non_chimeric"

    stats = stats.rename(columns=rename)

    if "SampleID" not in stats.columns:

        first = stats.columns[0]

        stats = stats.rename(
            columns={first: "SampleID"}
        )

    stats["SampleID"] = (
        stats["SampleID"]
        .astype(str)
        .str.strip()
    )

    if stats["SampleID"].eq("").any():
        raise ValueError(
            "DADA2 stats contain empty sample IDs."
        )

    if stats["SampleID"].duplicated().any():
        raise ValueError(
            "DADA2 stats contain duplicate sample IDs."
        )

    numeric = [
        "input",
        "filtered",
        "denoised",
        "merged",
        "non_chimeric",
        "pct_input_passed_filter",
        "pct_input_merged",
        "pct_input_non_chimeric",
    ]

    for column in numeric:

        if column in stats.columns:

            stats[column] = pd.to_numeric(
                stats[column],
                errors="coerce",
            )

    return stats


def read_dada2_stats(path: Path) -> pd.DataFrame:
    if not path.exists():
        raise FileNotFoundError(
            f"DADA2 stats TSV not found: {path}"
        )

    # QIIME metadata exports include a second '#q2:types' row.
    stats = pd.read_csv(
        path,
        sep="\t",
        skiprows=[1],
        comment="#",
    )

    return normalize_stats_columns(stats)


def load_sample_groups(config: dict) -> Tuple[set, set]:
    controls = config.get("controls", {})

    ntc = set(
        map(
            str,
            controls.get("ntc_samples", []) or [],
        )
    )

    mock = set(
        map(
            str,
            controls.get("mock_samples", []) or [],
        )
    )

    return ntc, mock


def sample_group(sample: str, ntc: set, mock: set) -> str:

    if sample in ntc:
        return "NTC"

    if sample in mock:
        return "Mock"

    return "Biological"


# ============================================================
# TAXONOMY INPUT HELPERS
# ============================================================

def read_taxonomy_assignments(path: Path) -> pd.DataFrame:
    """
    Read taxonomy assignments generated by apply_taxonomy_filters.py.

    The artifact generator retains every FASTA ASV, including ASVs
    without qualifying BLAST hits. This function validates that
    expected schema and uniqueness.
    """

    if not path.exists():
        raise FileNotFoundError(
            f"Taxonomy assignment file not found: {path}"
        )

    assignments = pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        keep_default_na=False,
    )

    missing_columns = sorted(
        set(TAXONOMY_REQUIRED_COLUMNS)
        - set(assignments.columns)
    )

    if missing_columns:
        raise ValueError(
            f"Taxonomy assignment file is missing required "
            f"columns: {missing_columns}. File: {path}"
        )

    assignments["ASV"] = (
        assignments["ASV"]
        .astype(str)
        .str.strip()
    )

    if assignments["ASV"].eq("").any():
        raise ValueError(
            f"Taxonomy assignments contain empty ASV IDs: {path}"
        )

    if assignments["ASV"].duplicated().any():
        duplicates = (
            assignments.loc[
                assignments["ASV"].duplicated(),
                "ASV",
            ]
            .tolist()
        )

        raise ValueError(
            f"Taxonomy assignments contain duplicate ASV IDs: "
            f"{duplicates[:10]}"
        )

    for column in [
        "assignment_status",
        "taxonomy",
        *[f"tax_{rank}" for rank in TAXONOMIC_RANKS],
    ]:
        assignments[column] = (
            assignments[column]
            .fillna("")
            .astype(str)
            .str.strip()
        )

    if assignments["assignment_status"].eq("").any():
        raise ValueError(
            f"Taxonomy assignments contain empty assignment_status "
            f"values: {path}"
        )

    return assignments.set_index(
        "ASV",
        drop=False,
    )


def taxonomy_assignment_path(
    taxonomy_dir: Path,
    marker: str,
    dada2_id: str,
    taxonomy_id: str,
) -> Path:
    """
    Resolve the unfiltered baseline taxonomy artifact.

    DADA2 sensitivity evaluates the complete ASV universe produced
    by each DADA2 configuration. Therefore, taxonomy assignments
    must come from the unfiltered representative sequences, using
    the baseline taxonomy assignment configuration.

    Phase 1 filtering must not alter the ASV universe used for
    DADA2 sensitivity evaluation.
    """

    return (
        taxonomy_dir
        / marker
        / dada2_id
        / "unfiltered"
        / taxonomy_id
        / "taxonomy_assignments.tsv"
    )


def validate_taxonomy_universe(
    assignments: pd.DataFrame,
    expected_asvs: set,
    marker: str,
    dada2_id: str,
) -> None:
    """Require taxonomy assignments to cover the expected ASV universe."""

    observed_asvs = set(assignments.index)

    if observed_asvs != expected_asvs:

        missing = expected_asvs - observed_asvs
        unexpected = observed_asvs - expected_asvs

        raise ValueError(
            f"Taxonomy ASV universe does not match DADA2 feature "
            f"table for {marker}/{dada2_id}. "
            f"Missing assignments: {len(missing)}; "
            f"unexpected assignments: {len(unexpected)}. "
            f"Missing examples: {sorted(missing)[:10]}; "
            f"unexpected examples: {sorted(unexpected)[:10]}"
        )


def validate_shared_sequences(
    baseline_sequences: Dict[str, str],
    treatment_sequences: Dict[str, str],
    shared_asvs: set,
    marker: str,
    baseline_id: str,
    treatment_id: str,
) -> int:
    """
    Verify that shared ASV IDs represent identical sequences.

    ASV IDs are used as the comparison key. This additional check
    ensures that shared IDs do not conceal different sequences.
    """

    mismatches = [
        asv
        for asv in shared_asvs
        if baseline_sequences[asv] != treatment_sequences[asv]
    ]

    if mismatches:
        raise ValueError(
            f"Shared ASV IDs have different nucleotide sequences "
            f"for {marker}: {baseline_id} versus {treatment_id}. "
            f"Examples: {sorted(mismatches)[:10]}"
        )

    return len(shared_asvs)


# ============================================================
# PER-RUN DADA2 EVALUATION
# ============================================================

def evaluate_one_run(
    marker: str,
    dada2_id: str,
    results_dir: Path,
    ntc_samples: set,
    mock_samples: set,
) -> Tuple[
    dict,
    pd.DataFrame,
    pd.DataFrame,
    pd.DataFrame,
    set,
    Dict[str, set],
    Dict[str, str],
]:
    base = (
        results_dir
        / "exports"
        / "dada2"
        / marker
        / dada2_id
    )

    table_path = (
        base
        / "feature-table"
        / "feature-table.tsv"
    )

    fasta_path = (
        base
        / "rep-seqs"
        / "dna-sequences.fasta"
    )

    stats_path = base / "denoising-stats.tsv"

    table = read_feature_table(table_path)
    stats = read_dada2_stats(stats_path)
    sequences = read_fasta(fasta_path)

    table.columns = table.columns.astype(str)
    table.index = table.index.astype(str)

    # Remove zero-total features if any are present.
    table = table.loc[
        table.sum(axis=1) > 0
    ]

    asv_ids = set(table.index)
    fasta_ids = set(sequences)

    stats_samples = set(stats["SampleID"])
    table_sample_set = set(table.columns)

    table_total_reads = table.sum(axis=0)
    table_asv_counts = (table > 0).sum(axis=0)
    table_asv_prevalence = (table > 0).sum(axis=1)

    sample_metrics = stats.copy()

    sample_metrics["marker"] = marker
    sample_metrics["dada2_id"] = dada2_id

    sample_metrics["sample_group"] = (
        sample_metrics["SampleID"].map(
            lambda sample: sample_group(
                sample,
                ntc_samples,
                mock_samples,
            )
        )
    )

    sample_metrics["table_reads"] = (
        sample_metrics["SampleID"]
        .map(table_total_reads)
        .fillna(0)
        .astype(int)
    )

    sample_metrics["table_asvs"] = (
        sample_metrics["SampleID"]
        .map(table_asv_counts)
        .fillna(0)
        .astype(int)
    )

    if "input" in sample_metrics.columns:

        if "non_chimeric" in sample_metrics.columns:

            sample_metrics["pct_non_chimeric_recovered"] = (
                100
                * sample_metrics["non_chimeric"]
                / sample_metrics["input"].replace(0, pd.NA)
            )

        else:
            sample_metrics["pct_non_chimeric_recovered"] = pd.NA

        sample_metrics["pct_table_reads_of_input"] = (
            100
            * sample_metrics["table_reads"]
            / sample_metrics["input"].replace(0, pd.NA)
        )

    else:

        sample_metrics["pct_non_chimeric_recovered"] = pd.NA
        sample_metrics["pct_table_reads_of_input"] = pd.NA

    ntc_columns = sorted(
        ntc_samples & table_sample_set
    )

    mock_columns = sorted(
        mock_samples & table_sample_set
    )

    biological_columns = [
        sample
        for sample in table.columns
        if sample_group(
            sample,
            ntc_samples,
            mock_samples,
        ) == "Biological"
    ]

    prevalence = pd.DataFrame({

        "ASV_ID": table.index,

        "marker": marker,

        "dada2_id": dada2_id,

        "total_reads": table.sum(axis=1).values,

        "n_samples": table_asv_prevalence.values,

        "sample_prevalence": (
            table_asv_prevalence
            / max(len(table.columns), 1)
        ).values,

        "in_ntc": [
            bool(
                (table.loc[asv, ntc_columns] > 0).any()
            )
            if ntc_columns
            else False
            for asv in table.index
        ],

        "in_mock": [
            bool(
                (table.loc[asv, mock_columns] > 0).any()
            )
            if mock_columns
            else False
            for asv in table.index
        ],
    })

    summary = {

        "marker": marker,

        "dada2_id": dada2_id,

        "n_samples_in_stats": len(stats_samples),

        "n_samples_in_table": len(table_sample_set),

        "n_biological_samples": len(biological_columns),

        "n_mock_samples": len(mock_columns),

        "n_ntc_samples": len(ntc_columns),

        "n_asvs": len(asv_ids),

        "n_fasta_sequences": len(fasta_ids),

        "n_table_asvs_missing_from_fasta": len(
            asv_ids - fasta_ids
        ),

        "n_fasta_sequences_missing_from_table": len(
            fasta_ids - asv_ids
        ),

        "total_table_reads": int(
            table.to_numpy().sum()
        ),

        "mean_reads_per_table_sample": (
            float(table_total_reads.mean())
            if len(table_total_reads)
            else 0
        ),

        "median_reads_per_table_sample": (
            float(table_total_reads.median())
            if len(table_total_reads)
            else 0
        ),

        "mean_asvs_per_table_sample": (
            float(table_asv_counts.mean())
            if len(table_asv_counts)
            else 0
        ),

        "median_asvs_per_table_sample": (
            float(table_asv_counts.median())
            if len(table_asv_counts)
            else 0
        ),

        "asvs_in_ntc": int(
            prevalence["in_ntc"].sum()
        ),

        "asvs_in_mock": int(
            prevalence["in_mock"].sum()
        ),

        "asvs_in_biological_samples": (
            int(
                (table[biological_columns] > 0)
                .any(axis=1)
                .sum()
            )
            if biological_columns
            else 0
        ),

        "ntc_table_reads": (
            int(table[ntc_columns].to_numpy().sum())
            if ntc_columns
            else 0
        ),

        "mock_table_reads": (
            int(table[mock_columns].to_numpy().sum())
            if mock_columns
            else 0
        ),

        "biological_table_reads": (
            int(table[biological_columns].to_numpy().sum())
            if biological_columns
            else 0
        ),

        "mean_pct_input_non_chimeric": (
            float(sample_metrics["pct_input_non_chimeric"].mean())
            if "pct_input_non_chimeric" in sample_metrics.columns
            else pd.NA
        ),
    }

    validation = pd.DataFrame([

        {
            "marker": marker,
            "dada2_id": dada2_id,
            "check": "table_vs_fasta_asv_ids",
            "status": (
                "PASS"
                if asv_ids == fasta_ids
                else "WARNING"
            ),
            "detail": (
                f"table={len(asv_ids)}; "
                f"fasta={len(fasta_ids)}; "
                f"table_only={len(asv_ids - fasta_ids)}; "
                f"fasta_only={len(fasta_ids - asv_ids)}"
            ),
        },

        {
            "marker": marker,
            "dada2_id": dada2_id,
            "check": "table_vs_stats_samples",
            "status": (
                "PASS"
                if table_sample_set == stats_samples
                else "WARNING"
            ),
            "detail": (
                f"table_samples={len(table_sample_set)}; "
                f"stats_samples={len(stats_samples)}; "
                f"table_only={sorted(table_sample_set - stats_samples)}; "
                f"stats_only={sorted(stats_samples - table_sample_set)}"
            ),
        },
    ])

    sample_asv_sets = {
        str(sample): set(
            table.index[table[sample] > 0]
        )
        for sample in table.columns
    }

    return (
        summary,
        sample_metrics,
        prevalence,
        validation,
        asv_ids,
        sample_asv_sets,
        sequences,
    )


# ============================================================
# CROSS-CONFIGURATION ASV COMPARISONS
# ============================================================

def compare_configurations(
    marker: str,
    run_tables: Dict[str, set],
    sample_asv_sets: Dict[str, Dict[str, set]],
) -> Tuple[List[dict], List[dict]]:

    pairwise_rows = []
    sample_rows = []

    for id_a, id_b in itertools.combinations(
        sorted(run_tables),
        2,
    ):

        a = run_tables[id_a]
        b = run_tables[id_b]

        union = a | b
        intersection = a & b

        pairwise_rows.append({

            "marker": marker,

            "dada2_id_a": id_a,

            "dada2_id_b": id_b,

            "asvs_a": len(a),

            "asvs_b": len(b),

            "shared_asvs": len(intersection),

            "unique_to_a": len(a - b),

            "unique_to_b": len(b - a),

            "jaccard_similarity": (
                len(intersection) / len(union)
                if union
                else 1.0
            ),

            "sorensen_dice": (
                2 * len(intersection) / (len(a) + len(b))
                if (len(a) + len(b))
                else 1.0
            ),
        })

        samples_a = sample_asv_sets.get(id_a, {})
        samples_b = sample_asv_sets.get(id_b, {})

        for sample in sorted(
            set(samples_a) | set(samples_b)
        ):

            sa = samples_a.get(sample, set())
            sb = samples_b.get(sample, set())

            union_sample = sa | sb
            intersection_sample = sa & sb

            sample_rows.append({

                "marker": marker,

                "dada2_id_a": id_a,

                "dada2_id_b": id_b,

                "SampleID": sample,

                "asvs_a": len(sa),

                "asvs_b": len(sb),

                "shared_asvs": len(intersection_sample),

                "unique_to_a": len(sa - sb),

                "unique_to_b": len(sb - sa),

                "jaccard_similarity": (
                    len(intersection_sample) / len(union_sample)
                    if union_sample
                    else 1.0
                ),
            })

    return pairwise_rows, sample_rows


# ============================================================
# TAXONOMY COMPARISON
# ============================================================

def normalize_taxon(value) -> str:
    """Normalize empty and missing taxonomy values."""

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


def compare_taxonomy_run(
    marker: str,
    baseline_id: str,
    treatment_id: str,
    baseline_asvs: set,
    treatment_asvs: set,
    baseline_sequences: Dict[str, str],
    treatment_sequences: Dict[str, str],
    baseline_taxonomy: pd.DataFrame,
    treatment_taxonomy: pd.DataFrame,
) -> Tuple[dict, List[dict], List[dict], List[dict]]:
    """
    Compare one DADA2 treatment with the baseline.

    Taxonomic agreement is evaluated only among shared ASVs.
    ASV turnover is reported separately.
    """

    shared_asvs = baseline_asvs & treatment_asvs
    baseline_only = baseline_asvs - treatment_asvs
    treatment_only = treatment_asvs - baseline_asvs

    validate_shared_sequences(
        baseline_sequences,
        treatment_sequences,
        shared_asvs,
        marker,
        baseline_id,
        treatment_id,
    )

    baseline_assigned = set(
        baseline_taxonomy.index[
            baseline_taxonomy["taxonomy"].map(normalize_taxon).ne("")
        ]
    )

    treatment_assigned = set(
        treatment_taxonomy.index[
            treatment_taxonomy["taxonomy"].map(normalize_taxon).ne("")
        ]
    )

    shared_baseline_assigned = shared_asvs & baseline_assigned
    shared_treatment_assigned = shared_asvs & treatment_assigned

    assigned_both = (
        shared_baseline_assigned
        & shared_treatment_assigned
    )

    assigned_baseline_only = (
        shared_baseline_assigned
        - shared_treatment_assigned
    )

    assigned_treatment_only = (
        shared_treatment_assigned
        - shared_baseline_assigned
    )

    unassigned_both = (
        shared_asvs
        - shared_baseline_assigned
        - shared_treatment_assigned
    )

    exact_taxonomy_agreement = 0

    assignment_change_records = []

    for asv in sorted(
        baseline_only | treatment_only | shared_asvs
    ):

        if asv in baseline_only:

            baseline_row = baseline_taxonomy.loc[asv]

            assignment_change_records.append({

                "marker": marker,

                "baseline_dada2_id": baseline_id,

                "treatment_dada2_id": treatment_id,

                "ASV": asv,

                "comparison_category": "baseline_only_asv_lost",

                "baseline_assignment_status": (
                    baseline_row["assignment_status"]
                ),

                "treatment_assignment_status": "",

                "baseline_taxonomy": baseline_row["taxonomy"],

                "treatment_taxonomy": "",

                "sequence_length": len(
                    baseline_sequences[asv]
                ),
            })

            continue

        if asv in treatment_only:

            treatment_row = treatment_taxonomy.loc[asv]

            assignment_change_records.append({

                "marker": marker,

                "baseline_dada2_id": baseline_id,

                "treatment_dada2_id": treatment_id,

                "ASV": asv,

                "comparison_category": "treatment_only_asv_new",

                "baseline_assignment_status": "",

                "treatment_assignment_status": (
                    treatment_row["assignment_status"]
                ),

                "baseline_taxonomy": "",

                "treatment_taxonomy": treatment_row["taxonomy"],

                "sequence_length": len(
                    treatment_sequences[asv]
                ),
            })

            continue

        baseline_row = baseline_taxonomy.loc[asv]
        treatment_row = treatment_taxonomy.loc[asv]

        baseline_lineage = normalize_taxon(
            baseline_row["taxonomy"]
        )

        treatment_lineage = normalize_taxon(
            treatment_row["taxonomy"]
        )

        baseline_has_assignment = bool(baseline_lineage)
        treatment_has_assignment = bool(treatment_lineage)

        if (
            baseline_has_assignment
            and treatment_has_assignment
            and baseline_lineage == treatment_lineage
        ):

            comparison_category = "shared_same_taxonomy"
            exact_taxonomy_agreement += 1

        elif (
            baseline_has_assignment
            and treatment_has_assignment
        ):

            comparison_category = "shared_different_taxonomy"

        elif baseline_has_assignment:

            comparison_category = "shared_assignment_lost"

        elif treatment_has_assignment:

            comparison_category = "shared_assignment_gained"

        else:

            comparison_category = "shared_unassigned_both"

        assignment_change_records.append({

            "marker": marker,

            "baseline_dada2_id": baseline_id,

            "treatment_dada2_id": treatment_id,

            "ASV": asv,

            "comparison_category": comparison_category,

            "baseline_assignment_status": (
                baseline_row["assignment_status"]
            ),

            "treatment_assignment_status": (
                treatment_row["assignment_status"]
            ),

            "baseline_taxonomy": baseline_lineage,

            "treatment_taxonomy": treatment_lineage,

            "sequence_length": len(
                baseline_sequences[asv]
            ),
        })

    shared_assigned_both = len(assigned_both)

    exact_assignment_agreement_fraction = (
        exact_taxonomy_agreement / shared_assigned_both
        if shared_assigned_both
        else pd.NA
    )

    shared_asv_count = len(shared_asvs)

    taxonomy_summary = {

        "marker": marker,

        "baseline_dada2_id": baseline_id,

        "treatment_dada2_id": treatment_id,

        "baseline_asvs": len(baseline_asvs),

        "treatment_asvs": len(treatment_asvs),

        "shared_asvs": shared_asv_count,

        "baseline_only_asvs_lost": len(baseline_only),

        "treatment_only_asvs_new": len(treatment_only),

        "asv_jaccard_similarity": (
            len(shared_asvs)
            / len(baseline_asvs | treatment_asvs)
            if (baseline_asvs | treatment_asvs)
            else 1.0
        ),

        "shared_asvs_assigned_baseline": len(
            shared_baseline_assigned
        ),

        "shared_asvs_assigned_treatment": len(
            shared_treatment_assigned
        ),

        "shared_asvs_assigned_both": shared_assigned_both,

        "shared_asvs_unassigned_both": len(
            unassigned_both
        ),

        "shared_asvs_assignment_lost": len(
            assigned_baseline_only
        ),

        "shared_asvs_assignment_gained": len(
            assigned_treatment_only
        ),

        "shared_asvs_same_taxonomy": exact_taxonomy_agreement,

        "shared_asvs_different_taxonomy": (
            shared_assigned_both
            - exact_taxonomy_agreement
        ),

        "exact_taxonomy_agreement_fraction": (
            exact_assignment_agreement_fraction
        ),

        "baseline_total_assigned_asvs": len(
            baseline_assigned
        ),

        "treatment_total_assigned_asvs": len(
            treatment_assigned
        ),
    }

    comparison_record = {

        "marker": marker,

        "baseline_dada2_id": baseline_id,

        "treatment_dada2_id": treatment_id,

        "shared_asvs": shared_asv_count,

        "assigned_both": shared_assigned_both,

        "unassigned_both": len(unassigned_both),

        "assignment_lost": len(assigned_baseline_only),

        "assignment_gained": len(assigned_treatment_only),

        "same_taxonomy": exact_taxonomy_agreement,

        "different_taxonomy": (
            shared_assigned_both
            - exact_taxonomy_agreement
        ),

        "exact_agreement_fraction_all_shared": (
            exact_taxonomy_agreement / shared_asv_count
            if shared_asv_count
            else pd.NA
        ),

        "exact_agreement_fraction_assigned_both": (
            exact_taxonomy_agreement / shared_assigned_both
            if shared_assigned_both
            else pd.NA
        ),
    }

    rank_records = []

    for rank in TAXONOMIC_RANKS:

        column = f"tax_{rank}"

        baseline_values = {
            asv: normalize_taxon(
                baseline_taxonomy.at[asv, column]
            )
            for asv in shared_asvs
        }

        treatment_values = {
            asv: normalize_taxon(
                treatment_taxonomy.at[asv, column]
            )
            for asv in shared_asvs
        }

        baseline_rank_assigned = {
            asv
            for asv, value in baseline_values.items()
            if value
        }

        treatment_rank_assigned = {
            asv
            for asv, value in treatment_values.items()
            if value
        }

        rank_assigned_both = (
            baseline_rank_assigned
            & treatment_rank_assigned
        )

        rank_agreement = sum(
            baseline_values[asv] == treatment_values[asv]
            for asv in rank_assigned_both
        )

        rank_disagreement = (
            len(rank_assigned_both)
            - rank_agreement
        )

        rank_records.append({

            "marker": marker,

            "baseline_dada2_id": baseline_id,

            "treatment_dada2_id": treatment_id,

            "rank": rank,

            "shared_asvs": shared_asv_count,

            "baseline_asvs_assigned": len(
                baseline_rank_assigned
            ),

            "treatment_asvs_assigned": len(
                treatment_rank_assigned
            ),

            "assigned_in_both": len(
                rank_assigned_both
            ),

            "unassigned_in_both": (
                shared_asv_count
                - len(baseline_rank_assigned | treatment_rank_assigned)
            ),

            "assignment_lost": len(
                baseline_rank_assigned
                - treatment_rank_assigned
            ),

            "assignment_gained": len(
                treatment_rank_assigned
                - baseline_rank_assigned
            ),

            "same_taxon": rank_agreement,

            "different_taxon": rank_disagreement,

            "agreement_fraction_assigned_both": (
                rank_agreement / len(rank_assigned_both)
                if rank_assigned_both
                else pd.NA
            ),

            "agreement_fraction_all_shared": (
                rank_agreement / shared_asv_count
                if shared_asv_count
                else pd.NA
            ),
        })

    return (
        taxonomy_summary,
        [comparison_record],
        assignment_change_records,
        rank_records,
    )


# ============================================================
# PLOTS
# ============================================================

def make_plots(
    summary_df: pd.DataFrame,
    sample_df: pd.DataFrame,
    pairwise_df: pd.DataFrame,
    taxonomy_summary_df: pd.DataFrame,
    taxonomy_rank_df: pd.DataFrame,
    plot_dir: Path,
) -> None:

    plot_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    if not summary_df.empty:

        for marker, group in summary_df.groupby("marker"):

            group = group.sort_values("dada2_id")

            fig, ax = plt.subplots(figsize=(9, 5))

            ax.bar(
                group["dada2_id"],
                group["n_asvs"],
            )

            ax.set_title(
                f"{marker}: ASVs recovered by DADA2 configuration"
            )

            ax.set_xlabel("DADA2 configuration")
            ax.set_ylabel("Number of ASVs")

            ax.tick_params(
                axis="x",
                rotation=25,
            )

            fig.tight_layout()

            fig.savefig(
                plot_dir / f"{safe_name(marker)}_asv_counts.png",
                dpi=200,
            )

            plt.close(fig)

            fig, ax = plt.subplots(figsize=(9, 5))

            ax.bar(
                group["dada2_id"],
                group["total_table_reads"],
            )

            ax.set_title(
                f"{marker}: non-chimeric reads represented in feature tables"
            )

            ax.set_xlabel("DADA2 configuration")
            ax.set_ylabel("Total feature-table reads")

            ax.tick_params(
                axis="x",
                rotation=25,
            )

            fig.tight_layout()

            fig.savefig(
                plot_dir / f"{safe_name(marker)}_table_reads.png",
                dpi=200,
            )

            plt.close(fig)

    if not sample_df.empty:

        fig, ax = plt.subplots(figsize=(11, 6))

        data = sample_df.copy()

        data["run_label"] = (
            data["marker"].astype(str)
            + " | "
            + data["dada2_id"].astype(str)
        )

        labels = sorted(
            data["run_label"].unique()
        )

        groups = [
            data.loc[
                data["run_label"] == label,
                "table_asvs",
            ].dropna().values
            for label in labels
        ]

        ax.boxplot(
            groups,
            tick_labels=labels,
            showfliers=True,
        )

        ax.set_title(
            "Per-sample ASV richness across DADA2 runs"
        )

        ax.set_xlabel(
            "Marker | DADA2 configuration"
        )

        ax.set_ylabel(
            "ASVs per sample"
        )

        ax.tick_params(
            axis="x",
            rotation=35,
        )

        fig.tight_layout()

        fig.savefig(
            plot_dir / "sample_asv_richness.png",
            dpi=200,
        )

        plt.close(fig)

    if not pairwise_df.empty:

        fig, ax = plt.subplots(figsize=(9, 5))

        data = pairwise_df.copy()

        data["comparison"] = (
            data["dada2_id_a"]
            + " vs "
            + data["dada2_id_b"]
        )

        labels = (
            data["marker"]
            + " | "
            + data["comparison"]
        )

        ax.bar(
            labels,
            data["jaccard_similarity"],
        )

        ax.set_ylim(0, 1)

        ax.set_title(
            "ASV-set similarity between DADA2 configurations"
        )

        ax.set_ylabel(
            "Jaccard similarity"
        )

        ax.tick_params(
            axis="x",
            rotation=35,
        )

        fig.tight_layout()

        fig.savefig(
            plot_dir / "configuration_asv_jaccard.png",
            dpi=200,
        )

        plt.close(fig)

    if not taxonomy_summary_df.empty:

        for marker, group in taxonomy_summary_df.groupby("marker"):

            group = group.loc[
                group["treatment_dada2_id"]
                != group["baseline_dada2_id"]
            ].copy()

            if group.empty:
                continue

            group = group.sort_values(
                "treatment_dada2_id"
            )

            fig, ax = plt.subplots(figsize=(10, 5))

            ax.bar(
                group["treatment_dada2_id"],
                group["exact_taxonomy_agreement_fraction"].astype(float),
            )

            ax.set_ylim(0, 1)

            ax.set_title(
                f"{marker}: taxonomy agreement among shared ASVs"
            )

            ax.set_xlabel(
                "DADA2 configuration"
            )

            ax.set_ylabel(
                "Exact taxonomy agreement"
            )

            ax.tick_params(
                axis="x",
                rotation=30,
            )

            fig.tight_layout()

            fig.savefig(
                plot_dir / f"{safe_name(marker)}_taxonomy_agreement.png",
                dpi=200,
            )

            plt.close(fig)

    if not taxonomy_rank_df.empty:

        data = taxonomy_rank_df.loc[
            taxonomy_rank_df["treatment_dada2_id"]
            != taxonomy_rank_df["baseline_dada2_id"]
        ].copy()

        if not data.empty:

            for marker, group in data.groupby("marker"):

                fig, ax = plt.subplots(figsize=(10, 5))

                pivot = group.pivot(
                    index="treatment_dada2_id",
                    columns="rank",
                    values="agreement_fraction_assigned_both",
                )

                pivot = pivot.reindex(
                    columns=TAXONOMIC_RANKS
                )

                pivot.plot(
                    kind="bar",
                    ax=ax,
                )

                ax.set_ylim(0, 1)

                ax.set_title(
                    f"{marker}: taxonomy agreement by rank"
                )

                ax.set_xlabel(
                    "DADA2 configuration"
                )

                ax.set_ylabel(
                    "Agreement among ASVs assigned in both runs"
                )

                ax.legend(
                    title="Taxonomic rank",
                    bbox_to_anchor=(1.02, 1),
                    loc="upper left",
                )

                ax.tick_params(
                    axis="x",
                    rotation=30,
                )

                fig.tight_layout()

                fig.savefig(
                    plot_dir / f"{safe_name(marker)}_taxonomy_rank_agreement.png",
                    dpi=200,
                    bbox_inches="tight",
                )

                plt.close(fig)




def main() -> int:

    parser = argparse.ArgumentParser(
        description=(
            "Evaluate DADA2 outputs and downstream taxonomy "
            "assignments across markers and denoising configurations."
        )
    )

    parser.add_argument(
        "--config",
        default="config/config.yml",
        help="Path to the main pipeline config YAML.",
    )

    parser.add_argument(
        "--experiments",
        default="config/ofat_experiments.yml",
        help="Path to the OFAT experiment config YAML.",
    )

    parser.add_argument(
        "--results-dir",
        default="results/ofat",
        help=(
            "OFAT results directory. "
            "Defaults to results/ofat."
        ),
    )

    parser.add_argument(
        "--taxonomy-dir",
        default=None,
        help=(
            "Taxonomy artifact directory. "
            "Defaults to results-dir/taxonomy."
        ),
    )

    parser.add_argument(
        "--baseline-taxonomy-id",
        required=True,
        help="Registered baseline taxonomy experiment ID.",
    )

    parser.add_argument(
        "--output-dir",
        default=None,
        help=(
            "Evaluation output directory. "
            "Defaults to results-dir/evaluation/dada2."
        ),
    )

    args = parser.parse_args()

    # --------------------------------------------------------
    # CONFIGURATION
    # --------------------------------------------------------

    config_path = Path(args.config)
    experiments_path = Path(args.experiments)

    config = load_yaml(config_path)
    experiments = load_yaml(experiments_path)

    results_dir = Path(args.results_dir)

    taxonomy_dir = Path(
        args.taxonomy_dir
        or results_dir / "taxonomy"
    )

    output_dir = Path(
        args.output_dir
        or results_dir / "evaluation" / "dada2"
    )

    output_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    # --------------------------------------------------------
    # VALIDATE MARKERS
    # --------------------------------------------------------

    marker_configs = config.get(
        "markers",
        {},
    )

    if not isinstance(marker_configs, dict) or not marker_configs:
        raise ValueError(
            "No valid marker definitions found under config.yml: markers"
        )

    # --------------------------------------------------------
    # BUILD DADA2 CONFIGURATION LIST
    # --------------------------------------------------------

    baseline_id = str(
        experiments.get(
            "baseline_id",
            "baseline",
        )
    )

    baseline_section = experiments.get(
        "baseline",
        {},
    )

    if not isinstance(baseline_section, dict):
        raise ValueError(
            "Invalid baseline section in experiments.yml."
        )

    baseline_parameters = baseline_section.get(
        "dada2"
    )

    if not isinstance(baseline_parameters, dict):
        raise ValueError(
            "Missing or invalid baseline.dada2 configuration "
            "in experiments.yml."
        )

    ofat_experiments = experiments.get(
        "dada2",
        [],
    )

    if (
        not isinstance(ofat_experiments, list)
        or not ofat_experiments
    ):
        raise ValueError(
            "No DADA2 sensitivity configurations found under "
            "experiments.yml: dada2"
        )

    dada2_experiments = [

        {
            "experiment_id": baseline_id,
            "baseline_id": baseline_id,
            "parameter": "",
            "value": "",
            **baseline_parameters,
        },

        *ofat_experiments,
    ]

    dada2_ids = []

    for experiment in dada2_experiments:

        if not isinstance(experiment, dict):
            raise ValueError(
                "Each DADA2 experiment must be a YAML mapping."
            )

        if "experiment_id" not in experiment:
            raise ValueError(
                "A DADA2 experiment is missing experiment_id."
            )

        experiment_id = str(
            experiment["experiment_id"]
        ).strip()

        if not experiment_id:
            raise ValueError(
                "A DADA2 experiment has an empty experiment_id."
            )

        experiment["experiment_id"] = experiment_id

        dada2_ids.append(experiment_id)

    if len(dada2_ids) != len(set(dada2_ids)):

        duplicates = sorted({
            experiment_id
            for experiment_id in dada2_ids
            if dada2_ids.count(experiment_id) > 1
        })

        raise ValueError(
            "Duplicate DADA2 experiment IDs: "
            + ", ".join(duplicates)
        )

    if dada2_ids[0] != baseline_id:
        raise ValueError(
            "The first DADA2 evaluation configuration must be "
            "the registered baseline."
        )

    print("DADA2 configurations to evaluate:")
    print(f"  Baseline: {baseline_id}")
    print(f"  OFAT configurations: {len(ofat_experiments)}")
    print(f"  Total configurations: {len(dada2_experiments)}")
    print("  IDs: " + ", ".join(dada2_ids))

    print("\nTaxonomy comparison settings:")
    print(
        f"  Baseline taxonomy ID: "
        f"{args.baseline_taxonomy_id}"
    )
    print(
        "  Taxonomy branch: unfiltered"
    )
    print(f"  Taxonomy directory: {taxonomy_dir}")

    # --------------------------------------------------------
    # SAMPLE CLASSIFICATIONS
    # --------------------------------------------------------

    ntc_samples, mock_samples = load_sample_groups(
        config
    )

    print("\nSample classifications:")
    print(f"  NTC samples: {len(ntc_samples)}")
    print(f"  Mock samples: {len(mock_samples)}")

    # --------------------------------------------------------
    # ACCUMULATORS
    # --------------------------------------------------------

    run_summaries = []
    sample_frames = []
    prevalence_frames = []
    validation_frames = []

    pairwise_rows = []
    sample_comparison_rows = []

    taxonomy_run_rows = []
    taxonomy_comparison_rows = []
    taxonomy_change_rows = []
    taxonomy_rank_rows = []

    # --------------------------------------------------------
    # EVALUATE EACH MARKER
    # --------------------------------------------------------

    for marker in marker_configs:

        print("\n" + "=" * 72)
        print(f"MARKER: {marker}")
        print("=" * 72)

        run_asv_sets: Dict[str, set] = {}
        run_sample_asv_sets: Dict[str, Dict[str, set]] = {}
        run_sequences: Dict[str, Dict[str, str]] = {}

        run_taxonomy: Dict[str, pd.DataFrame] = {}

        # ----------------------------------------------------
        # EVALUATE ALL DADA2 CONFIGURATIONS
        # ----------------------------------------------------

        for experiment in dada2_experiments:

            dada2_id = str(
                experiment["experiment_id"]
            )

            print(
                f"\nEvaluating {marker} / {dada2_id} ..."
            )

            (
                summary,
                sample_metrics,
                prevalence,
                validation,
                asv_ids,
                sample_asv_sets,
                sequences,
            ) = evaluate_one_run(
                marker=marker,
                dada2_id=dada2_id,
                results_dir=results_dir,
                ntc_samples=ntc_samples,
                mock_samples=mock_samples,
            )

            run_summaries.append(summary)
            sample_frames.append(sample_metrics)
            prevalence_frames.append(prevalence)
            validation_frames.append(validation)

            run_asv_sets[dada2_id] = asv_ids

            run_sample_asv_sets[dada2_id] = (
                sample_asv_sets
            )

            run_sequences[dada2_id] = sequences

            # ------------------------------------------------
            # LOAD MATCHING UNFILTERED TAXONOMY ARTIFACT
            # ------------------------------------------------

            # Each DADA2 configuration has its own unfiltered
            # representative sequences and corresponding
            # unfiltered baseline taxonomy assignments.
            #
            # Phase 1 filtering must not alter the ASV universe
            # used for DADA2 sensitivity evaluation.

            taxonomy_path = taxonomy_assignment_path(
                taxonomy_dir=taxonomy_dir,
                marker=marker,
                dada2_id=dada2_id,
                taxonomy_id=args.baseline_taxonomy_id,
            )

            print(
                "  Loading unfiltered taxonomy assignments: "
                f"{taxonomy_path}"
            )

            assignments = read_taxonomy_assignments(
                taxonomy_path
            )

            # ------------------------------------------------
            # DIAGNOSE ASV UNIVERSE CONSISTENCY
            # ------------------------------------------------

            # Feature-table ASVs are the nonzero features used
            # by the direct DADA2 evaluation.
            #
            # FASTA ASVs represent the sequence universe supplied
            # to downstream taxonomy assignment.
            #
            # Taxonomy ASVs represent the records actually present
            # in the generated taxonomy assignment artifact.

            fasta_ids = set(sequences)
            taxonomy_ids = set(assignments.index)

            table_only = asv_ids - fasta_ids
            fasta_only = fasta_ids - asv_ids

            table_missing_taxonomy = (
                asv_ids - taxonomy_ids
            )

            fasta_missing_taxonomy = (
                fasta_ids - taxonomy_ids
            )

            taxonomy_missing_table = (
                taxonomy_ids - asv_ids
            )

            taxonomy_missing_fasta = (
                taxonomy_ids - fasta_ids
            )

            print("\n  ASV universe diagnostic:")
            print(
                f"    Feature table: "
                f"{len(asv_ids):,}"
            )
            print(
                f"    Representative sequences: "
                f"{len(fasta_ids):,}"
            )
            print(
                f"    Taxonomy assignments: "
                f"{len(taxonomy_ids):,}"
            )

            print(
                f"    Feature table only: "
                f"{len(table_only):,}"
            )
            print(
                f"    FASTA only: "
                f"{len(fasta_only):,}"
            )
            print(
                f"    Feature table missing taxonomy: "
                f"{len(table_missing_taxonomy):,}"
            )
            print(
                f"    FASTA missing taxonomy: "
                f"{len(fasta_missing_taxonomy):,}"
            )
            print(
                f"    Taxonomy missing from feature table: "
                f"{len(taxonomy_missing_table):,}"
            )
            print(
                f"    Taxonomy missing from FASTA: "
                f"{len(taxonomy_missing_fasta):,}"
            )

            diagnostic_sets = [

                (
                    "Feature table only",
                    table_only,
                ),

                (
                    "FASTA only",
                    fasta_only,
                ),

                (
                    "Feature table missing taxonomy",
                    table_missing_taxonomy,
                ),

                (
                    "FASTA missing taxonomy",
                    fasta_missing_taxonomy,
                ),

                (
                    "Taxonomy missing from feature table",
                    taxonomy_missing_table,
                ),

                (
                    "Taxonomy missing from FASTA",
                    taxonomy_missing_fasta,
                ),
            ]

            for label, values in diagnostic_sets:

                if values:
                    print(
                        f"    {label} examples: "
                        f"{sorted(values)[:10]}"
                    )

            # ------------------------------------------------
            # RECORD ASV UNIVERSE VALIDATION
            # ------------------------------------------------

            table_fasta_match = (
                asv_ids == fasta_ids
            )

            fasta_taxonomy_match = (
                fasta_ids == taxonomy_ids
            )

            table_taxonomy_match = (
                asv_ids == taxonomy_ids
            )

            validation_frames.append(
                pd.DataFrame([

                    {
                        "marker": marker,
                        "dada2_id": dada2_id,
                        "check": "feature_table_vs_fasta_asv_ids",
                        "status": (
                            "PASS"
                            if table_fasta_match
                            else "WARNING"
                        ),
                        "detail": (
                            f"feature_table={len(asv_ids)}; "
                            f"fasta={len(fasta_ids)}; "
                            f"table_only={len(table_only)}; "
                            f"fasta_only={len(fasta_only)}"
                        ),
                    },

                    {
                        "marker": marker,
                        "dada2_id": dada2_id,
                        "check": "fasta_vs_taxonomy_asv_ids",
                        "status": (
                            "PASS"
                            if fasta_taxonomy_match
                            else "FAIL"
                        ),
                        "detail": (
                            f"fasta={len(fasta_ids)}; "
                            f"taxonomy={len(taxonomy_ids)}; "
                            f"fasta_missing_taxonomy="
                            f"{len(fasta_missing_taxonomy)}; "
                            f"taxonomy_missing_fasta="
                            f"{len(taxonomy_missing_fasta)}"
                        ),
                    },

                    {
                        "marker": marker,
                        "dada2_id": dada2_id,
                        "check": "feature_table_vs_taxonomy_asv_ids",
                        "status": (
                            "PASS"
                            if table_taxonomy_match
                            else "FAIL"
                        ),
                        "detail": (
                            f"feature_table={len(asv_ids)}; "
                            f"taxonomy={len(taxonomy_ids)}; "
                            f"table_missing_taxonomy="
                            f"{len(table_missing_taxonomy)}; "
                            f"taxonomy_missing_table="
                            f"{len(taxonomy_missing_table)}"
                        ),
                    },
                ])
            )

            # ------------------------------------------------
            # STRICT TAXONOMY UNIVERSE VALIDATION
            # ------------------------------------------------

            # Do not continue with incomplete taxonomy artifacts.
            # The diagnostic above records the discrepancy before
            # this validation raises an error.

            validate_taxonomy_universe(
                assignments=assignments,
                expected_asvs=asv_ids,
                marker=marker,
                dada2_id=dada2_id,
            )

            run_taxonomy[dada2_id] = assignments

        # ----------------------------------------------------
        # ALL-PAIRWISE ASV COMPARISONS
        # ----------------------------------------------------

        p_rows, s_rows = compare_configurations(
            marker,
            run_asv_sets,
            run_sample_asv_sets,
        )

        pairwise_rows.extend(p_rows)
        sample_comparison_rows.extend(s_rows)

        # ----------------------------------------------------
        # BASELINE-FOCUSED TAXONOMY COMPARISONS
        # ----------------------------------------------------

        baseline_asvs = run_asv_sets[baseline_id]
        baseline_sequences = run_sequences[baseline_id]
        baseline_taxonomy = run_taxonomy[baseline_id]

        for dada2_id in dada2_ids:

            treatment_asvs = run_asv_sets[dada2_id]
            treatment_sequences = run_sequences[dada2_id]
            treatment_taxonomy = run_taxonomy[dada2_id]

            print(
                f"\nTaxonomy comparison: "
                f"{marker} / {baseline_id} vs {dada2_id}"
            )

            (
                taxonomy_summary,
                comparison_records,
                change_records,
                rank_records,
            ) = compare_taxonomy_run(
                marker=marker,
                baseline_id=baseline_id,
                treatment_id=dada2_id,
                baseline_asvs=baseline_asvs,
                treatment_asvs=treatment_asvs,
                baseline_sequences=baseline_sequences,
                treatment_sequences=treatment_sequences,
                baseline_taxonomy=baseline_taxonomy,
                treatment_taxonomy=treatment_taxonomy,
            )

            taxonomy_run_rows.append(
                taxonomy_summary
            )

            taxonomy_comparison_rows.extend(
                comparison_records
            )

            taxonomy_change_rows.extend(
                change_records
            )

            taxonomy_rank_rows.extend(
                rank_records
            )

    # ========================================================
    # ASSEMBLE EVALUATION TABLES
    # ========================================================

    summary_df = pd.DataFrame(
        run_summaries
    )

    sample_df = (
        pd.concat(
            sample_frames,
            ignore_index=True,
        )
        if sample_frames
        else pd.DataFrame()
    )

    prevalence_df = (
        pd.concat(
            prevalence_frames,
            ignore_index=True,
        )
        if prevalence_frames
        else pd.DataFrame()
    )

    validation_df = (
        pd.concat(
            validation_frames,
            ignore_index=True,
        )
        if validation_frames
        else pd.DataFrame()
    )

    pairwise_df = pd.DataFrame(
        pairwise_rows
    )

    sample_comparison_df = pd.DataFrame(
        sample_comparison_rows
    )

    taxonomy_run_df = pd.DataFrame(
        taxonomy_run_rows
    )

    taxonomy_comparison_df = pd.DataFrame(
        taxonomy_comparison_rows
    )

    taxonomy_changes_df = pd.DataFrame(
        taxonomy_change_rows
    )

    taxonomy_rank_df = pd.DataFrame(
        taxonomy_rank_rows
    )

    # ========================================================
    # WRITE EVALUATION OUTPUTS
    # ========================================================

    outputs = {

        "run_summary.tsv": summary_df,

        "sample_metrics.tsv": sample_df,

        "asv_prevalence.tsv": prevalence_df,

        "input_validation.tsv": validation_df,

        "pairwise_config_comparison.tsv": pairwise_df,

        "sample_config_comparison.tsv": sample_comparison_df,

        "taxonomy_run_summary.tsv": taxonomy_run_df,

        "taxonomy_assignment_comparison.tsv": taxonomy_comparison_df,

        "taxonomy_assignment_changes.tsv": taxonomy_changes_df,

        "taxonomy_rank_comparison.tsv": taxonomy_rank_df,
    }

    for filename, frame in outputs.items():

        output_path = output_dir / filename

        frame.to_csv(
            output_path,
            sep="\t",
            index=False,
        )

        print(
            f"Wrote {filename}: "
            f"{len(frame):,} rows"
        )

    # ========================================================
    # PLOTS
    # ========================================================

    make_plots(
        summary_df=summary_df,
        sample_df=sample_df,
        pairwise_df=pairwise_df,
        taxonomy_summary_df=taxonomy_run_df,
        taxonomy_rank_df=taxonomy_rank_df,
        plot_dir=output_dir / "plots",
    )

    # ========================================================
    # REPORT
    # ========================================================

    print("\nDADA2 evaluation complete.")
    print(f"Output directory: {output_dir.resolve()}")

    print("\nDADA2 run summary:")

    if not summary_df.empty:

        display_cols = [
            "marker",
            "dada2_id",
            "n_asvs",
            "total_table_reads",
            "mean_asvs_per_table_sample",
            "asvs_in_ntc",
            "asvs_in_mock",
        ]

        print(
            summary_df[display_cols].to_string(
                index=False
            )
        )

    print("\nTaxonomy comparison summary:")

    if not taxonomy_run_df.empty:

        display_cols = [
            "marker",
            "treatment_dada2_id",
            "shared_asvs",
            "baseline_only_asvs_lost",
            "treatment_only_asvs_new",
            "shared_asvs_same_taxonomy",
            "shared_asvs_different_taxonomy",
            "shared_asvs_assignment_lost",
            "shared_asvs_assignment_gained",
            "exact_taxonomy_agreement_fraction",
        ]

        print(
            taxonomy_run_df[display_cols].to_string(
                index=False
            )
        )

    print("\nValidation warnings:")

    if not validation_df.empty:

        warnings = validation_df.loc[
            validation_df["status"] != "PASS"
        ]

        if warnings.empty:
            print("None.")

        else:
            print(
                warnings.to_string(index=False)
            )

    return 0


if __name__ == "__main__":

    try:
        raise SystemExit(main())

    except Exception as exc:

        print(
            f"ERROR: {exc}",
            file=sys.stderr,
        )

        raise SystemExit(1)
