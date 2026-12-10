
#!/usr/bin/env python3

"""
Evaluate ASV filtering outcomes across complete stringency profiles.

Profiles:
    permissive
    medium
    strict

Purpose:
    Evaluate how each stringency profile's filtering configuration
    changes its corresponding unfiltered DADA2 feature table.

    Comparisons include:
        - ASV retention and removal
        - Read retention and removal
        - Per-sample read retention
        - Per-sample ASV richness changes
        - ASV prevalence changes
        - Pairwise comparisons of filtered profile outputs
        - Pairwise comparisons of filtering consequences

Inputs:

    Unfiltered DADA2 outputs:
        results/stringency/exports/dada2/{marker}/{profile_id}/
            feature-table/feature-table.tsv
            rep-seqs/dna-sequences.fasta

    Filtered outputs:
        results/stringency/filtering/{marker}/{profile_id}/filtered/
            feature-table.tsv
            rep-seqs.fasta

Configuration:
    config/config.yml
    config/stringency_experiments.yml

Outputs:
    run_summary.csv
    sample_metrics.csv
    asv_metrics.csv
    input_validation.csv
    pairwise_filtered_profiles.csv
    pairwise_filtering_effects.csv
    sample_profile_comparison.csv
    filtering_configurations.csv
    evaluation_metadata.json
    evaluation.log

    plots/
        asv_retention.png
        read_retention.png
        sample_asv_richness.png
        sample_read_retention.png
        filtered_profile_similarity.png
        asv_prevalence.png

Interpretation:
    These comparisons represent complete-profile filtering effects.
    They do not isolate the effect of individual filtering parameters.

    Filtering is evaluated within each profile's own DADA2 output.
    Differences between profiles therefore reflect the combined
    consequences of their upstream DADA2 and filtering configurations.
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

PROFILE_ORDER = {
    profile: index
    for index, profile in enumerate(EXPECTED_PROFILES)
}

UNFILTERED_TABLE_RELATIVE_PATH = (
    Path("feature-table") / "feature-table.tsv"
)

UNFILTERED_FASTA_RELATIVE_PATH = (
    Path("rep-seqs") / "dna-sequences.fasta"
)

FILTERED_RELATIVE_PATH = Path("filtered")

FILTERED_TABLE_FILENAME = "feature-table.tsv"
FILTERED_FASTA_FILENAME = "rep-seqs.fasta"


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
    """Load and validate the three stringency profiles."""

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

        filtering_config = profile.get("filtering")

        if not isinstance(filtering_config, dict):
            raise ValueError(
                f"Profile '{profile_id}' is missing its filtering "
                "configuration."
            )

        profiles[profile_id] = filtering_config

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
    """Recursively find configuration values by key."""

    found = {}

    if isinstance(data, dict):

        for key, value in data.items():

            normalized_key = str(key).lower()

            if normalized_key in target_keys:
                found[normalized_key] = value

            if isinstance(value, (dict, list)):
                found.update(
                    find_config_values(
                        value,
                        target_keys,
                    )
                )

    elif isinstance(data, list):

        for value in data:

            if isinstance(value, (dict, list)):
                found.update(
                    find_config_values(
                        value,
                        target_keys,
                    )
                )

    return found


def load_sample_groups(config: dict) -> dict:
    """
    Identify configured NTC and mock sample IDs.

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

    values = find_config_values(
        config,
        possible_keys,
    )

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


def classify_sample(
    sample_id: str,
    sample_groups: dict,
) -> str:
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

    if feature_id_column not in (
        "#OTU ID",
        "feature_id",
        "ASV",
    ):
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


# ============================================================
# INPUT VALIDATION
# ============================================================

def validate_profile_inputs(
    marker: str,
    profile_id: str,
    unfiltered_table: pd.DataFrame,
    filtered_table: pd.DataFrame,
    unfiltered_fasta_ids: set,
    filtered_fasta_ids: set,
    sample_min_reads: int,
    sample_groups: dict,
) -> list:
    """
    Validate the unfiltered and filtered feature-table inputs.

    Expected relationships:
        - Unfiltered table ASVs match unfiltered FASTA IDs.
        - Filtered table ASVs match filtered FASTA IDs.
        - Filtered ASVs are a subset of unfiltered ASVs.
        - Filtered samples match unfiltered samples.
        - Filtering does not increase the read count of an ASV
          within a sample.

    The final check allows filtering to remove ASVs, but not to
    alter the read counts of retained ASVs.
    """

    validation = []

    unfiltered_asvs = set(unfiltered_table.index)
    filtered_asvs = set(filtered_table.index)

    unfiltered_samples = set(unfiltered_table.columns)
    filtered_samples = set(filtered_table.columns)

    missing_filtered_asvs = (
        filtered_asvs - unfiltered_asvs
    )

    missing_filtered_fasta = (
        filtered_asvs - filtered_fasta_ids
    )

    unexpected_filtered_fasta = (
        filtered_fasta_ids - filtered_asvs
    )

    missing_unfiltered_fasta = (
        unfiltered_asvs - unfiltered_fasta_ids
    )

    unexpected_unfiltered_fasta = (
        unfiltered_fasta_ids - unfiltered_asvs
    )

    missing_samples = (
        unfiltered_samples - filtered_samples
    )

    unexpected_samples = (
        filtered_samples - unfiltered_samples
    )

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
            "check": check,
            "observed": observed,
            "expected": expected,
            "passed": bool(passed),
            "details": details,
        })

    add_check(
        "unfiltered_table_fasta_match",
        len(unfiltered_asvs & unfiltered_fasta_ids),
        len(unfiltered_asvs),
        unfiltered_asvs == unfiltered_fasta_ids,
        (
            f"Missing from FASTA: {len(missing_unfiltered_fasta)}; "
            f"unexpected in FASTA: {len(unexpected_unfiltered_fasta)}"
        ),
    )

    add_check(
        "filtered_table_fasta_match",
        len(filtered_asvs & filtered_fasta_ids),
        len(filtered_asvs),
        filtered_asvs == filtered_fasta_ids,
        (
            f"Missing from FASTA: {len(missing_filtered_fasta)}; "
            f"unexpected in FASTA: {len(unexpected_filtered_fasta)}"
        ),
    )

    add_check(
        "filtered_asvs_subset_of_unfiltered",
        len(filtered_asvs & unfiltered_asvs),
        len(filtered_asvs),
        filtered_asvs.issubset(unfiltered_asvs),
        (
            f"Filtered ASVs absent from unfiltered table: "
            f"{len(missing_filtered_asvs)}"
        ),
    )

    add_check(
        "filtered_sample_universe",
        len(unfiltered_samples & filtered_samples),
        len(unfiltered_samples),
        unfiltered_samples == filtered_samples,
        (
            f"Missing filtered samples: {len(missing_samples)}; "
            f"unexpected filtered samples: {len(unexpected_samples)}"
        ),
    )

    add_check(
        "unfiltered_asv_count",
        len(unfiltered_asvs),
        "> 0",
        len(unfiltered_asvs) > 0,
    )

    add_check(
        "filtered_asv_count",
        len(filtered_asvs),
        "> 0",
        len(filtered_asvs) > 0,
    )

    add_check(
        "unfiltered_read_count",
        int(unfiltered_table.to_numpy().sum()),
        "> 0",
        int(unfiltered_table.to_numpy().sum()) > 0,
    )

        # --------------------------------------------------------
    # RETAINED ASV COUNT VALIDATION
    # --------------------------------------------------------
    #
    # The filtering treatment zeros environmental-sample
    # counts below sample_min_reads. It does not alter counts
    # in NTC or mock samples.
    #
    # Validate the exact expected transformation rather than
    # requiring all retained-ASV counts to remain unchanged.
    # --------------------------------------------------------

    counts_follow_threshold = True
    count_validation_details = ""

    if (
        filtered_asvs.issubset(unfiltered_asvs)
        and filtered_samples == unfiltered_samples
    ):

        aligned_unfiltered = unfiltered_table.loc[
            filtered_table.index,
            filtered_table.columns,
        ]

        expected_filtered = aligned_unfiltered.copy()

        environmental_samples = [
            sample_id
            for sample_id in aligned_unfiltered.columns
            if classify_sample(
                sample_id,
                sample_groups,
            ) == "environmental"
        ]

        if environmental_samples:
            environmental_counts = (
                aligned_unfiltered[environmental_samples]
            )

            expected_filtered.loc[
                :,
                environmental_samples,
            ] = environmental_counts.where(
                environmental_counts >= sample_min_reads,
                0,
            )

        differences = (
            filtered_table != expected_filtered
        )

        changed_cells = int(
            differences.to_numpy().sum()
        )

        counts_follow_threshold = changed_cells == 0

        count_validation_details = (
            f"Cells differing from expected filtering treatment: "
            f"{changed_cells}; "
            f"sample_min_reads: {sample_min_reads}; "
            f"environmental samples: {len(environmental_samples)}; "
            f"NTC/mock samples unchanged: True"
        )

    add_check(
        "retained_asv_counts_follow_sample_threshold",
        counts_follow_threshold,
        True,
        counts_follow_threshold,
        count_validation_details,
    )

    if not counts_follow_threshold:
        raise ValueError(
            f"{marker}/{profile_id}: retained ASV read counts "
            "do not match the expected sample_min_reads "
            "filtering treatment. Environmental counts below "
            "the threshold should be zero; all other counts "
            "should remain unchanged."
        )

    return validation


# ============================================================
# CROSS-PROFILE VALIDATION
# ============================================================

def validate_profile_sample_universes(
    marker: str,
    unfiltered_tables: dict,
    filtered_tables: dict,
) -> None:
    """
    Require identical sample sets across all stringency profiles.

    Each profile's filtered and unfiltered sample sets are already
    checked by validate_profile_inputs(). This additional check
    ensures that comparisons across profiles use the same samples.
    """

    reference_profile = EXPECTED_PROFILES[0]

    reference_samples = set(
        unfiltered_tables[reference_profile].columns
    )

    for profile_id in EXPECTED_PROFILES[1:]:

        profile_samples = set(
            unfiltered_tables[profile_id].columns
        )

        missing = reference_samples - profile_samples
        unexpected = profile_samples - reference_samples

        if missing or unexpected:
            raise ValueError(
                f"{marker}: sample universe differs between "
                f"'{reference_profile}' and '{profile_id}'. "
                f"Missing samples: {sorted(missing)}; "
                f"unexpected samples: {sorted(unexpected)}."
            )

    # Explicitly verify that filtered tables also share the
    # same sample universe as the unfiltered reference.
    for profile_id in EXPECTED_PROFILES:

        filtered_samples = set(
            filtered_tables[profile_id].columns
        )

        missing = reference_samples - filtered_samples
        unexpected = filtered_samples - reference_samples

        if missing or unexpected:
            raise ValueError(
                f"{marker}: filtered sample universe for "
                f"'{profile_id}' differs from the reference profile. "
                f"Missing samples: {sorted(missing)}; "
                f"unexpected samples: {sorted(unexpected)}."
            )

# ============================================================
# PROFILE-LEVEL FILTERING EVALUATION
# ============================================================

def evaluate_one_profile(
    marker: str,
    profile_id: str,
    filtering_config: dict,
    unfiltered_table: pd.DataFrame,
    filtered_table: pd.DataFrame,
    sample_groups: dict,
) -> tuple[dict, pd.DataFrame, pd.DataFrame]:
    """Calculate profile-level and sample-level filtering metrics."""

    unfiltered_asvs = set(unfiltered_table.index)
    filtered_asvs = set(filtered_table.index)

    retained_asvs = (
        unfiltered_asvs & filtered_asvs
    )

    removed_asvs = (
        unfiltered_asvs - filtered_asvs
    )

    unfiltered_reads = int(
        unfiltered_table.to_numpy().sum()
    )

    filtered_reads = int(
        filtered_table.to_numpy().sum()
    )

    removed_reads = (
        unfiltered_reads - filtered_reads
    )

    asv_retention = (
        len(retained_asvs) / len(unfiltered_asvs)
        if unfiltered_asvs
        else np.nan
    )

    read_retention = (
        filtered_reads / unfiltered_reads
        if unfiltered_reads
        else np.nan
    )

    unfiltered_sample_reads = (
        unfiltered_table.sum(axis=0)
    )

    filtered_sample_reads = (
        filtered_table.sum(axis=0)
    )

    unfiltered_sample_richness = (
        (unfiltered_table > 0).sum(axis=0)
    )

    filtered_sample_richness = (
        (filtered_table > 0).sum(axis=0)
    )

    sample_metrics = pd.DataFrame({
        "marker": marker,
        "profile_id": profile_id,
        "sample_id": unfiltered_table.columns.astype(str),
        "sample_class": [
            classify_sample(
                sample_id,
                sample_groups,
            )
            for sample_id in unfiltered_table.columns
        ],
        "unfiltered_reads": (
            unfiltered_sample_reads.values
        ),
        "filtered_reads": (
            filtered_sample_reads.values
        ),
        "removed_reads": (
            unfiltered_sample_reads.values
            - filtered_sample_reads.values
        ),
        "read_retention": np.divide(
            filtered_sample_reads.values,
            unfiltered_sample_reads.values,
            out=np.full(
                len(unfiltered_sample_reads),
                np.nan,
            ),
            where=(
                unfiltered_sample_reads.values != 0
            ),
        ),
        "unfiltered_asv_richness": (
            unfiltered_sample_richness.values
        ),
        "filtered_asv_richness": (
            filtered_sample_richness.values
        ),
        "removed_asvs": (
            unfiltered_sample_richness.values
            - filtered_sample_richness.values
        ),
        "asv_retention": np.divide(
            filtered_sample_richness.values,
            unfiltered_sample_richness.values,
            out=np.full(
                len(unfiltered_sample_richness),
                np.nan,
            ),
            where=(
                unfiltered_sample_richness.values != 0
            ),
        ),
    })

    unfiltered_prevalence = (
        (unfiltered_table > 0).sum(axis=1)
    )

    filtered_prevalence = (
        (filtered_table > 0).sum(axis=1)
    )

    unfiltered_asv_reads = (
        unfiltered_table.sum(axis=1)
    )

    filtered_asv_reads = (
        filtered_table.sum(axis=1)
    )

    asv_metrics = pd.DataFrame({
        "marker": marker,
        "profile_id": profile_id,
        "feature_id": sorted(unfiltered_asvs),
    })

    asv_metrics = asv_metrics.set_index(
        "feature_id"
    )

    asv_metrics["retained"] = (
        asv_metrics.index.isin(retained_asvs)
    )

    asv_metrics["unfiltered_prevalence"] = (
        unfiltered_prevalence
    )

    asv_metrics["filtered_prevalence"] = (
        filtered_prevalence.reindex(
            asv_metrics.index
        ).fillna(0)
    )

    asv_metrics["unfiltered_reads"] = (
        unfiltered_asv_reads
    )

    asv_metrics["filtered_reads"] = (
        filtered_asv_reads.reindex(
            asv_metrics.index
        ).fillna(0)
    )

    asv_metrics["prevalence_change"] = (
        asv_metrics["filtered_prevalence"]
        - asv_metrics["unfiltered_prevalence"]
    )

    asv_metrics["read_change"] = (
        asv_metrics["filtered_reads"]
        - asv_metrics["unfiltered_reads"]
    )

    asv_metrics = asv_metrics.reset_index()

    summary = {
        "marker": marker,
        "profile_id": profile_id,

        "min_reads": filtering_config.get("min_reads"),
        "min_samples": filtering_config.get("min_samples"),
        "sample_min_reads": filtering_config.get("sample_min_reads"),
        "ntc_multiplier": filtering_config.get("ntc_multiplier"),

        "unfiltered_asv_count": len(unfiltered_asvs),
        "filtered_asv_count": len(filtered_asvs),
        "retained_asv_count": len(retained_asvs),
        "removed_asv_count": len(removed_asvs),

        "asv_retention": asv_retention,
        "asv_removal_fraction": (
            1 - asv_retention
            if pd.notna(asv_retention)
            else np.nan
        ),

        "unfiltered_reads": unfiltered_reads,
        "filtered_reads": filtered_reads,
        "removed_reads": removed_reads,

        "read_retention": read_retention,
        "read_removal_fraction": (
            1 - read_retention
            if pd.notna(read_retention)
            else np.nan
        ),

        "sample_count": len(unfiltered_table.columns),

        "mean_unfiltered_sample_richness": float(
            unfiltered_sample_richness.mean()
        ),

        "mean_filtered_sample_richness": float(
            filtered_sample_richness.mean()
        ),

        "mean_removed_sample_asvs": float(
            (
                unfiltered_sample_richness
                - filtered_sample_richness
            ).mean()
        ),

        "mean_sample_read_retention": float(
            sample_metrics["read_retention"].mean()
        ),

        "median_sample_read_retention": float(
            sample_metrics["read_retention"].median()
        ),
    }

    return (
        summary,
        sample_metrics,
        asv_metrics,
    )


# ============================================================
# PAIRWISE PROFILE COMPARISONS
# ============================================================

def compare_filtered_profiles(
    marker: str,
    filtered_tables: dict,
) -> pd.DataFrame:
    """
    Compare the final filtered ASV universes across profiles.

    These comparisons describe the resulting filtered outputs,
    not the isolated effects of filtering thresholds.
    """

    rows = []

    for profile_a, profile_b in itertools.combinations(
        EXPECTED_PROFILES,
        2,
    ):

        asvs_a = set(
            filtered_tables[profile_a].index
        )

        asvs_b = set(
            filtered_tables[profile_b].index
        )

        shared = asvs_a & asvs_b
        union = asvs_a | asvs_b

        jaccard = (
            len(shared) / len(union)
            if union
            else np.nan
        )

        rows.append({
            "marker": marker,
            "profile_a": profile_a,
            "profile_b": profile_b,

            "filtered_asvs_a": len(asvs_a),
            "filtered_asvs_b": len(asvs_b),

            "shared_filtered_asvs": len(shared),
            "unique_to_a": len(asvs_a - asvs_b),
            "unique_to_b": len(asvs_b - asvs_a),

            "jaccard_similarity": jaccard,

            "filtered_reads_a": int(
                filtered_tables[profile_a].to_numpy().sum()
            ),

            "filtered_reads_b": int(
                filtered_tables[profile_b].to_numpy().sum()
            ),
        })

    return pd.DataFrame(rows)


def compare_filtering_effects(
    marker: str,
    run_summary: pd.DataFrame,
) -> pd.DataFrame:
    """
    Compare profile-level filtering retention and removal metrics.

    These comparisons describe the complete profile outcomes.
    """

    rows = []

    summary_by_profile = (
        run_summary.set_index("profile_id")
    )

    for profile_a, profile_b in itertools.combinations(
        EXPECTED_PROFILES,
        2,
    ):

        a = summary_by_profile.loc[profile_a]
        b = summary_by_profile.loc[profile_b]

        rows.append({
            "marker": marker,
            "profile_a": profile_a,
            "profile_b": profile_b,

            "asv_retention_a": a["asv_retention"],
            "asv_retention_b": b["asv_retention"],

            "asv_retention_difference_b_minus_a": (
                b["asv_retention"] - a["asv_retention"]
            ),

            "read_retention_a": a["read_retention"],
            "read_retention_b": b["read_retention"],

            "read_retention_difference_b_minus_a": (
                b["read_retention"] - a["read_retention"]
            ),

            "removed_asvs_a": a["removed_asv_count"],
            "removed_asvs_b": b["removed_asv_count"],

            "removed_reads_a": a["removed_reads"],
            "removed_reads_b": b["removed_reads"],

            "filtered_asvs_a": a["filtered_asv_count"],
            "filtered_asvs_b": b["filtered_asv_count"],
        })

    return pd.DataFrame(rows)


def compare_sample_profiles(
    marker: str,
    sample_metrics: pd.DataFrame,
) -> pd.DataFrame:
    """Compare per-sample filtering outcomes across profile pairs."""

    rows = []

    indexed = {
        profile_id: (
            sample_metrics.loc[
                sample_metrics["profile_id"] == profile_id
            ].set_index("sample_id")
        )
        for profile_id in EXPECTED_PROFILES
    }

    for profile_a, profile_b in itertools.combinations(
        EXPECTED_PROFILES,
        2,
    ):

        a = indexed[profile_a]
        b = indexed[profile_b]

        common_samples = sorted(
            set(a.index) & set(b.index)
        )

        for sample_id in common_samples:

            row_a = a.loc[sample_id]
            row_b = b.loc[sample_id]

            rows.append({
                "marker": marker,
                "profile_a": profile_a,
                "profile_b": profile_b,
                "sample_id": sample_id,
                "sample_class": row_a["sample_class"],

                "asv_retention_a": row_a["asv_retention"],
                "asv_retention_b": row_b["asv_retention"],

                "asv_retention_difference_b_minus_a": (
                    row_b["asv_retention"]
                    - row_a["asv_retention"]
                ),

                "read_retention_a": row_a["read_retention"],
                "read_retention_b": row_b["read_retention"],

                "read_retention_difference_b_minus_a": (
                    row_b["read_retention"]
                    - row_a["read_retention"]
                ),

                "filtered_richness_a": (
                    row_a["filtered_asv_richness"]
                ),

                "filtered_richness_b": (
                    row_b["filtered_asv_richness"]
                ),

                "filtered_richness_difference_b_minus_a": (
                    row_b["filtered_asv_richness"]
                    - row_a["filtered_asv_richness"]
                ),
            })

    return pd.DataFrame(rows)


# ============================================================
# PLOTTING
# ============================================================

def make_plots(
    marker: str,
    run_summary: pd.DataFrame,
    sample_metrics: pd.DataFrame,
    pairwise_filtered: pd.DataFrame,
    asv_metrics: pd.DataFrame,
    plot_dir: Path,
) -> None:
    """Generate marker-specific filtering evaluation plots."""

    plot_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    summary = (
        run_summary
        .set_index("profile_id")
        .reindex(EXPECTED_PROFILES)
    )

    # --------------------------------------------------------
    # ASV RETENTION
    # --------------------------------------------------------

    fig, ax = plt.subplots(figsize=(8, 5))

    ax.bar(
        EXPECTED_PROFILES,
        summary["asv_retention"] * 100,
    )

    ax.set_ylim(0, 100)
    ax.set_title(f"{marker}: ASV retention after filtering")
    ax.set_xlabel("Stringency profile")
    ax.set_ylabel("ASVs retained (%)")

    fig.tight_layout()
    fig.savefig(
        plot_dir / "asv_retention.png",
        dpi=300,
    )
    plt.close(fig)

    # --------------------------------------------------------
    # READ RETENTION
    # --------------------------------------------------------

    fig, ax = plt.subplots(figsize=(8, 5))

    ax.bar(
        EXPECTED_PROFILES,
        summary["read_retention"] * 100,
    )

    ax.set_ylim(0, 100)
    ax.set_title(f"{marker}: Read retention after filtering")
    ax.set_xlabel("Stringency profile")
    ax.set_ylabel("Reads retained (%)")

    fig.tight_layout()
    fig.savefig(
        plot_dir / "read_retention.png",
        dpi=300,
    )
    plt.close(fig)

    # --------------------------------------------------------
    # SAMPLE ASV RICHNESS
    # --------------------------------------------------------

    fig, ax = plt.subplots(figsize=(9, 5))

    richness_groups = []

    for profile_id in EXPECTED_PROFILES:

        values = sample_metrics.loc[
            sample_metrics["profile_id"] == profile_id,
            "filtered_asv_richness",
        ].dropna().values

        richness_groups.append(values)

    ax.boxplot(
        richness_groups,
        tick_labels=EXPECTED_PROFILES,
        showfliers=True,
    )

    ax.set_title(
        f"{marker}: Per-sample ASV richness after filtering"
    )

    ax.set_xlabel("Stringency profile")
    ax.set_ylabel("Filtered ASV richness")

    fig.tight_layout()
    fig.savefig(
        plot_dir / "sample_asv_richness.png",
        dpi=300,
    )
    plt.close(fig)

    # --------------------------------------------------------
    # SAMPLE READ RETENTION
    # --------------------------------------------------------

    fig, ax = plt.subplots(figsize=(9, 5))

    retention_groups = []

    for profile_id in EXPECTED_PROFILES:

        values = sample_metrics.loc[
            sample_metrics["profile_id"] == profile_id,
            "read_retention",
        ].dropna().values

        retention_groups.append(
            values * 100
        )

    ax.boxplot(
        retention_groups,
        tick_labels=EXPECTED_PROFILES,
        showfliers=True,
    )

    ax.set_ylim(0, 105)
    ax.set_title(
        f"{marker}: Per-sample read retention"
    )

    ax.set_xlabel("Stringency profile")
    ax.set_ylabel("Reads retained (%)")

    fig.tight_layout()
    fig.savefig(
        plot_dir / "sample_read_retention.png",
        dpi=300,
    )
    plt.close(fig)

    # --------------------------------------------------------
    # FILTERED PROFILE SIMILARITY
    # --------------------------------------------------------

    fig, ax = plt.subplots(figsize=(8, 5))

    labels = [
        f"{row.profile_a} vs. {row.profile_b}"
        for row in pairwise_filtered.itertuples()
    ]

    ax.bar(
        labels,
        pairwise_filtered["jaccard_similarity"],
    )

    ax.set_ylim(0, 1)
    ax.set_title(
        f"{marker}: Pairwise filtered ASV similarity"
    )

    ax.set_xlabel("Profile comparison")
    ax.set_ylabel("Jaccard similarity")

    ax.tick_params(
        axis="x",
        rotation=25,
    )

    fig.tight_layout()
    fig.savefig(
        plot_dir / "filtered_profile_similarity.png",
        dpi=300,
    )
    plt.close(fig)

    # --------------------------------------------------------
    # ASV PREVALENCE
    # --------------------------------------------------------

    fig, ax = plt.subplots(figsize=(9, 5))

    for profile_id in EXPECTED_PROFILES:

        subset = asv_metrics.loc[
            asv_metrics["profile_id"] == profile_id
        ]

        ax.hist(
            subset["unfiltered_prevalence"],
            bins=20,
            alpha=0.35,
            label=profile_id,
        )

    ax.set_title(
        f"{marker}: ASV prevalence before filtering"
    )

    ax.set_xlabel("Number of samples containing ASV")
    ax.set_ylabel("Number of ASVs")
    ax.legend(title="Profile")

    fig.tight_layout()
    fig.savefig(
        plot_dir / "asv_prevalence.png",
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
        "evaluation_type": "stringency_filtering",
        "profile_order": EXPECTED_PROFILES,
        "comparison_design": (
            "Each filtered output is compared with its own "
            "corresponding unfiltered DADA2 output."
        ),
        "interpretation": (
            "Comparisons represent complete-profile filtering "
            "effects and do not isolate individual parameter effects."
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
            "Evaluate ASV filtering outcomes across stringency profiles."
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
    logging.info("STRINGENCY FILTERING EVALUATION")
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
    asv_metric_frames = []
    validation_rows = []

    unfiltered_tables = {}
    filtered_tables = {}

    for profile_id in EXPECTED_PROFILES:

        logging.info("-" * 70)
        logging.info("Evaluating profile: %s", profile_id)

        unfiltered_root = (
            results_root
            / "stringency"
            / "exports"
            / "dada2"
            / marker
            / profile_id
        )

        filtered_root = (
            results_root
            / "stringency"
            / "filtering"
            / marker
            / profile_id
            / FILTERED_RELATIVE_PATH
        )

        unfiltered_table_path = (
            unfiltered_root
            / UNFILTERED_TABLE_RELATIVE_PATH
        )

        unfiltered_fasta_path = (
            unfiltered_root
            / UNFILTERED_FASTA_RELATIVE_PATH
        )

        filtered_table_path = (
            filtered_root
            / FILTERED_TABLE_FILENAME
        )

        filtered_fasta_path = (
            filtered_root
            / FILTERED_FASTA_FILENAME
        )

        logging.info(
            "Unfiltered table: %s",
            unfiltered_table_path,
        )

        logging.info(
            "Filtered table: %s",
            filtered_table_path,
        )

        unfiltered_table = read_feature_table(
            unfiltered_table_path
        )

        filtered_table = read_feature_table(
            filtered_table_path
        )

        unfiltered_fasta_ids = read_fasta_ids(
            unfiltered_fasta_path
        )

        filtered_fasta_ids = read_fasta_ids(
            filtered_fasta_path
        )

        validation_rows.extend(
            validate_profile_inputs(
                marker=marker,
                profile_id=profile_id,
                unfiltered_table=unfiltered_table,
                filtered_table=filtered_table,
                unfiltered_fasta_ids=unfiltered_fasta_ids,
                filtered_fasta_ids=filtered_fasta_ids,
                sample_min_reads=int(
                    profiles[profile_id]["sample_min_reads"]
                ),
                sample_groups=sample_groups,
            )
        )

        (
            summary,
            sample_metrics,
            asv_metrics,
        ) = evaluate_one_profile(
            marker=marker,
            profile_id=profile_id,
            filtering_config=profiles[profile_id],
            unfiltered_table=unfiltered_table,
            filtered_table=filtered_table,
            sample_groups=sample_groups,
        )

        run_rows.append(summary)

        sample_metric_frames.append(
            sample_metrics
        )

        asv_metric_frames.append(
            asv_metrics
        )

        unfiltered_tables[profile_id] = (
            unfiltered_table
        )

        filtered_tables[profile_id] = (
            filtered_table
        )

        logging.info(
            (
                "%s: %s/%s ASVs retained "
                "(%.2f%%); %s/%s reads retained (%.2f%%)"
            ),
            profile_id,
            summary["filtered_asv_count"],
            summary["unfiltered_asv_count"],
            summary["asv_retention"] * 100,
            summary["filtered_reads"],
            summary["unfiltered_reads"],
            summary["read_retention"] * 100,
        )

    # --------------------------------------------------------
    # COMBINE PROFILE RESULTS
    # --------------------------------------------------------
    validate_profile_sample_universes(
        marker=marker,
        unfiltered_tables=unfiltered_tables,
        filtered_tables=filtered_tables,
    )
    run_summary = pd.DataFrame(
        run_rows
    )

    sample_metrics = pd.concat(
        sample_metric_frames,
        ignore_index=True,
    )

    asv_metrics = pd.concat(
        asv_metric_frames,
        ignore_index=True,
    )

    input_validation = pd.DataFrame(
        validation_rows
    )

    # --------------------------------------------------------
    # PAIRWISE COMPARISONS
    # --------------------------------------------------------

    pairwise_filtered = compare_filtered_profiles(
        marker=marker,
        filtered_tables=filtered_tables,
    )

    pairwise_filtering = compare_filtering_effects(
        marker=marker,
        run_summary=run_summary,
    )

    sample_comparison = compare_sample_profiles(
        marker=marker,
        sample_metrics=sample_metrics,
    )

    # --------------------------------------------------------
    # FILTERING CONFIGURATION SUMMARY
    # --------------------------------------------------------

    filtering_configurations = pd.DataFrame([
        {
            "marker": marker,
            "profile_id": profile_id,
            **profiles[profile_id],
        }
        for profile_id in EXPECTED_PROFILES
    ])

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
        asv_metrics,
        outdir / "asv_metrics.csv",
    )

    write_csv(
        input_validation,
        outdir / "input_validation.csv",
    )

    write_csv(
        pairwise_filtered,
        outdir / "pairwise_filtered_profiles.csv",
    )

    write_csv(
        pairwise_filtering,
        outdir / "pairwise_filtering_effects.csv",
    )

    write_csv(
        sample_comparison,
        outdir / "sample_profile_comparison.csv",
    )

    write_csv(
        filtering_configurations,
        outdir / "filtering_configurations.csv",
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
        pairwise_filtered=pairwise_filtered,
        asv_metrics=asv_metrics,
        plot_dir=outdir / "plots",
    )

    # --------------------------------------------------------
    # FINAL SUMMARY
    # --------------------------------------------------------

    logging.info("=" * 70)
    logging.info("STRINGENCY FILTERING EVALUATION COMPLETE")
    logging.info("=" * 70)

    logging.info(
        "\n%s",
        run_summary[
            [
                "profile_id",
                "unfiltered_asv_count",
                "filtered_asv_count",
                "asv_retention",
                "unfiltered_reads",
                "filtered_reads",
                "read_retention",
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
            "Stringency filtering evaluation failed."
        )

        raise
