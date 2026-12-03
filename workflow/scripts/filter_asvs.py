
#!/usr/bin/env python3

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd


MINIMUM_CONTROL_READS = 1


def read_feature_table(path):
    path = Path(path)

    if not path.exists():
        raise FileNotFoundError(f"Feature table not found: {path}")

    with path.open("r", encoding="utf-8-sig") as handle:
        first_line = handle.readline().strip()

    skiprows = (
        1
        if first_line.startswith("# Constructed from biom file")
        else 0
    )

    table = pd.read_csv(
        path,
        sep="\t",
        index_col=0,
        skiprows=skiprows
    )

    table.index = table.index.astype(str).str.strip()
    table.columns = table.columns.astype(str).str.strip()

    if table.empty:
        raise ValueError("Feature table contains no ASVs or samples.")

    if (table.index == "").any():
        raise ValueError("Feature table contains empty ASV identifiers.")

    if (table.columns == "").any():
        raise ValueError("Feature table contains empty sample identifiers.")

    if table.index.has_duplicates:
        raise ValueError("Duplicate ASV identifiers detected.")

    if table.columns.has_duplicates:
        raise ValueError("Duplicate sample identifiers detected.")

    table = table.apply(pd.to_numeric, errors="raise")

    values = table.to_numpy()

    if not np.isfinite(values).all():
        raise ValueError("Feature table contains non-finite values.")

    if (values < 0).any():
        raise ValueError("Negative read counts detected.")

    if not np.allclose(values, np.round(values)):
        raise ValueError("Feature table contains non-integer counts.")

    return table.round().astype(np.int64)


def read_fasta(path):
    """
    Read a FASTA file while preserving complete headers and sequences.

    Sequence identifiers are defined as the first whitespace-delimited
    token following the FASTA header marker.
    """

    path = Path(path)

    if not path.exists():
        raise FileNotFoundError(
            f"Representative-sequence FASTA not found: {path}"
        )

    records = {}
    current_header = None
    current_sequence = []

    def save_record(header, sequence_parts):
        if header is None:
            return

        sequence = "".join(sequence_parts).strip()

        if not sequence:
            raise ValueError(
                f"Empty sequence in FASTA record: {header}"
            )

        asv_id = header.split()[0]

        if asv_id in records:
            raise ValueError(
                f"Duplicate FASTA sequence identifier: {asv_id}"
            )

        records[asv_id] = (header, sequence)

    with path.open("r", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                save_record(
                    current_header,
                    current_sequence
                )

                current_header = line[1:].strip()

                if not current_header:
                    raise ValueError(
                        f"Empty FASTA header at line {line_number}."
                    )

                current_sequence = []

            else:
                if current_header is None:
                    raise ValueError(
                        "FASTA sequence encountered before first header "
                        f"at line {line_number}."
                    )

                current_sequence.append(line)

    save_record(current_header, current_sequence)

    if not records:
        raise ValueError(
            "Representative-sequence FASTA contains no records."
        )

    return records


def write_filtered_fasta(records, retained_asvs, output_path):
    """
    Export exactly the representative sequences corresponding
    to retained feature-table ASVs.
    """

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    retained_asvs = set(map(str, retained_asvs))

    missing = retained_asvs - set(records)

    if missing:
        examples = sorted(missing)[:10]

        raise ValueError(
            f"{len(missing)} retained ASVs are missing from the "
            "representative-sequence FASTA. Examples: "
            + ", ".join(examples)
        )

    with output_path.open("w", encoding="utf-8") as handle:
        for asv_id in records:
            if asv_id not in retained_asvs:
                continue

            header, sequence = records[asv_id]

            handle.write(f">{header}\n")

            for start in range(0, len(sequence), 80):
                handle.write(
                    sequence[start:start + 80] + "\n"
                )

    exported_count = sum(
        1 for asv_id in records
        if asv_id in retained_asvs
    )

    if exported_count != len(retained_asvs):
        raise RuntimeError(
            "Filtered FASTA record count does not match "
            "the retained feature-table ASV count."
        )

    return exported_count


def read_metadata(path, sample_id_column="SampleID"):
    path = Path(path)

    if not path.exists():
        raise FileNotFoundError(f"Metadata file not found: {path}")

    metadata = pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        keep_default_na=False
    )

    if sample_id_column not in metadata.columns:
        raise ValueError(
            f"Metadata is missing column: {sample_id_column}"
        )

    metadata[sample_id_column] = (
        metadata[sample_id_column].astype(str).str.strip()
    )

    if (metadata[sample_id_column] == "").any():
        raise ValueError("Metadata contains empty SampleID values.")

    if metadata[sample_id_column].duplicated().any():
        duplicates = metadata.loc[
            metadata[sample_id_column].duplicated(),
            sample_id_column
        ].tolist()

        raise ValueError(
            "Duplicate SampleID values in metadata: "
            + ", ".join(duplicates)
        )

    return metadata.set_index(sample_id_column, drop=False)


def parse_control_samples(values, label):
    samples = [str(value).strip() for value in values]

    if any(not sample for sample in samples):
        raise ValueError(f"{label} contains an empty sample ID.")

    if len(samples) != len(set(samples)):
        raise ValueError(f"{label} contains duplicate sample IDs.")

    return samples


def classify_samples(
    table_samples,
    ntc_samples,
    mock_samples
):
    ntc_set = set(ntc_samples)
    mock_set = set(mock_samples)

    overlap = ntc_set & mock_set

    if overlap:
        raise ValueError(
            "Samples cannot be both NTCs and mocks: "
            + ", ".join(sorted(overlap))
        )

    table_set = set(table_samples)

    missing_controls = (
        (ntc_set | mock_set) - table_set
    )

    if missing_controls:
        raise ValueError(
            "Configured control samples are missing from the "
            "feature table: "
            + ", ".join(sorted(missing_controls))
        )

    classifications = {}

    for sample in table_samples:
        if sample in ntc_set:
            sample_class = "negative_control"
        elif sample in mock_set:
            sample_class = "mock"
        else:
            sample_class = "environmental"

        classifications[sample] = sample_class

    return pd.Series(
        classifications,
        name="sample_class"
    )


def calculate_metrics(
    table,
    environmental_samples,
    negative_samples,
    mock_samples
):
    environmental = table[environmental_samples]

    metrics = pd.DataFrame(index=table.index)
    metrics.index.name = "ASV"

    metrics["total_reads"] = table.sum(axis=1)
    metrics["environmental_reads"] = environmental.sum(axis=1)

    metrics["environmental_prevalence"] = (
        environmental.gt(0).sum(axis=1)
    )

    if negative_samples:
        negative = table[negative_samples]
        metrics["negative_control_reads"] = negative.sum(axis=1)
        metrics["negative_control_prevalence"] = (
            negative.gt(0).sum(axis=1)
        )
    else:
        metrics["negative_control_reads"] = 0
        metrics["negative_control_prevalence"] = 0

    if mock_samples:
        mock = table[mock_samples]
        metrics["mock_reads"] = mock.sum(axis=1)
        metrics["mock_prevalence"] = mock.gt(0).sum(axis=1)
    else:
        metrics["mock_reads"] = 0
        metrics["mock_prevalence"] = 0

    metrics["negative_control_fraction"] = (
        metrics["negative_control_reads"]
        / metrics["total_reads"].replace(0, np.nan)
    ).fillna(0)

    metrics["negative_control_present"] = (
        metrics["negative_control_reads"]
        >= MINIMUM_CONTROL_READS
    )

    return metrics


def identify_contaminants(metrics, ntc_multiplier):
    environmental_reads = metrics["environmental_reads"]
    negative_reads = metrics["negative_control_reads"]

    contamination_threshold = (
        ntc_multiplier * environmental_reads
    )

    minimum_control_reads_met = (
        negative_reads >= MINIMUM_CONTROL_READS
    )

    multiplier_flag = (
        negative_reads >= contamination_threshold
    )

    contamination_flag = (
        minimum_control_reads_met & multiplier_flag
    )

    ratio = np.where(
        environmental_reads > 0,
        negative_reads / environmental_reads,
        np.where(negative_reads > 0, np.inf, 0)
    )

    contamination = metrics[
        [
            "negative_control_reads",
            "negative_control_prevalence",
            "environmental_reads",
            "negative_control_fraction",
        ]
    ].copy()

    contamination["ntc_multiplier"] = ntc_multiplier
    contamination["contamination_threshold_reads"] = (
        contamination_threshold
    )
    contamination["ntc_multiplier_ratio"] = ratio
    contamination["minimum_control_reads_met"] = (
        minimum_control_reads_met
    )
    contamination["ntc_multiplier_flag"] = multiplier_flag
    contamination["contamination_flag"] = contamination_flag

    contamination.index.name = "ASV"

    return (
        contamination_flag.astype(bool),
        contamination.reset_index()
    )


def apply_filter(
    table,
    environmental_samples,
    min_reads,
    min_samples,
    sample_min_reads,
    contamination_flags
):
    environmental = table[environmental_samples]

    sample_filtered = environmental.where(
        environmental >= sample_min_reads,
        0
    )

    filtering_prevalence = (
        sample_filtered.gt(0).sum(axis=1)
    )

    # Global abundance is defined using environmental samples only.
    # Negative controls and mock communities do not contribute to
    # the minimum environmental read-abundance requirement.
    global_abundance = environmental.sum(axis=1)

    passes_global = global_abundance >= min_reads

    passes_prevalence = (
        filtering_prevalence >= min_samples
    )

    passes_contamination = ~contamination_flags

    retained = (
        passes_global
        & passes_prevalence
        & passes_contamination
    )

    output = table.copy()

    output.loc[:, environmental_samples] = sample_filtered
    output = output.loc[retained].copy()

    return (
        output,
        retained,
        filtering_prevalence,
        passes_global,
        passes_prevalence,
        passes_contamination
    )


def generate_removal_reasons(
    table,
    metrics,
    retained,
    filtering_prevalence,
    passes_global,
    passes_prevalence,
    passes_contamination,
    contamination_flags,
    min_reads,
    min_samples,
    sample_min_reads,
    ntc_multiplier
):
    records = []

    for asv in table.index:
        reasons = []

        if not passes_global.loc[asv]:
            reasons.append("global_abundance")

        if not passes_prevalence.loc[asv]:
            original_prevalence = metrics.loc[
                asv,
                "environmental_prevalence"
            ]

            filtered_prevalence = filtering_prevalence.loc[asv]

            if original_prevalence < min_samples:
                reasons.append("environmental_prevalence")
            elif filtered_prevalence < min_samples:
                reasons.append("sample_specific_abundance")

        if contamination_flags.loc[asv]:
            reasons.append("negative_control_multiplier")

        records.append({
            "ASV": asv,
            "total_reads": int(metrics.loc[asv, "total_reads"]),
            "environmental_reads": int(
                metrics.loc[asv, "environmental_reads"]
            ),
            "environmental_prevalence": int(
                metrics.loc[asv, "environmental_prevalence"]
            ),
            "filtering_prevalence": int(
                filtering_prevalence.loc[asv]
            ),
            "negative_control_reads": int(
                metrics.loc[asv, "negative_control_reads"]
            ),
            "negative_control_fraction": float(
                metrics.loc[asv, "negative_control_fraction"]
            ),
            "min_reads": min_reads,
            "min_samples": min_samples,
            "sample_min_reads": sample_min_reads,
            "ntc_multiplier": ntc_multiplier,
            "contamination_flag": bool(
                contamination_flags.loc[asv]
            ),
            "passes_global": bool(passes_global.loc[asv]),
            "passes_prevalence": bool(passes_prevalence.loc[asv]),
            "passes_contamination": bool(
                passes_contamination.loc[asv]
            ),
            "retained": bool(retained.loc[asv]),
            "removal_reason": ";".join(reasons) if reasons else "retained"
        })

    return pd.DataFrame(records)


def main():
    parser = argparse.ArgumentParser(
        description="Apply one registered ASV filtering configuration."
    )

    parser.add_argument("--table", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--outdir", required=True)

    parser.add_argument("--experiment-id", required=True)
    parser.add_argument("--marker", required=True)
    parser.add_argument("--dada2-id", required=True)
    parser.add_argument("--rep-seqs", required=True)

    parser.add_argument("--sample-id-column", default="SampleID")

    parser.add_argument("--min-reads", type=int, required=True)
    parser.add_argument("--min-samples", type=int, required=True)
    parser.add_argument("--sample-min-reads", type=int, required=True)
    parser.add_argument("--ntc-multiplier", type=int, required=True)

    parser.add_argument(
        "--ntc-samples",
        nargs="*",
        default=[]
    )

    parser.add_argument(
        "--mock-samples",
        nargs="*",
        default=[]
    )

    args = parser.parse_args()

    parameters = {
        "min_reads": args.min_reads,
        "min_samples": args.min_samples,
        "sample_min_reads": args.sample_min_reads,
        "ntc_multiplier": args.ntc_multiplier,
    }

    for name, value in parameters.items():
        if value < 1:
            parser.error(
                f"--{name.replace('_', '-')} must be >= 1."
            )

    ntc_samples = parse_control_samples(
        args.ntc_samples,
        "NTC sample list"
    )

    mock_samples = parse_control_samples(
        args.mock_samples,
        "Mock sample list"
    )

    output_dir = Path(args.outdir)
    output_dir.mkdir(parents=True, exist_ok=True)

    # --------------------------------------------------------
    # LOAD INPUTS
    # --------------------------------------------------------

    print("Loading DADA2 feature table...")
    table = read_feature_table(args.table)

    print("Loading DADA2 representative sequences...")
    rep_seqs = read_fasta(args.rep_seqs)

    missing_sequences = set(table.index) - set(rep_seqs)

    if missing_sequences:
        raise ValueError(
            f"{len(missing_sequences)} feature-table ASVs are missing "
            "from the representative-sequence FASTA. Examples: "
            + ", ".join(sorted(missing_sequences)[:10])
        )

    # Also reject FASTA records that are not represented in the table.
    # This ensures the two DADA2 inputs describe exactly the same ASV set.
    extra_sequences = set(rep_seqs) - set(table.index)

    if extra_sequences:
        raise ValueError(
            f"{len(extra_sequences)} representative sequences are absent "
            "from the feature table. Examples: "
            + ", ".join(sorted(extra_sequences)[:10])
        )

    print("Loading metadata...")
    metadata = read_metadata(
        args.metadata,
        args.sample_id_column
    )

    missing_metadata = set(table.columns) - set(metadata.index)

    if missing_metadata:
        raise ValueError(
            "Samples missing from metadata: "
            + ", ".join(sorted(missing_metadata))
        )

    # --------------------------------------------------------
    # CLASSIFY SAMPLES
    # --------------------------------------------------------

    sample_classes = classify_samples(
        table.columns.tolist(),
        ntc_samples,
        mock_samples
    )

    environmental_samples = sample_classes[
        sample_classes == "environmental"
    ].index.tolist()

    negative_samples = sample_classes[
        sample_classes == "negative_control"
    ].index.tolist()

    mock_samples_present = sample_classes[
        sample_classes == "mock"
    ].index.tolist()

    if not environmental_samples:
        raise ValueError("No environmental samples identified.")

    if not negative_samples:
        print("WARNING: No negative control samples identified.")

    if len(negative_samples) == 1:
        print(
            "WARNING: Only one negative control identified. "
            "Contamination screening has limited replication."
        )

    sample_classes.rename_axis(
        "sample_id"
    ).reset_index().to_csv(
        output_dir / "sample_classification.tsv",
        sep="\t",
        index=False
    )

    table.to_csv(
        output_dir / "raw_feature_table.tsv",
        sep="\t"
    )

    # --------------------------------------------------------
    # CALCULATE ASV METRICS
    # --------------------------------------------------------

    print("Calculating ASV metrics...")

    metrics = calculate_metrics(
        table,
        environmental_samples,
        negative_samples,
        mock_samples_present
    )

    metrics.reset_index().to_csv(
        output_dir / "asv_filter_metrics.tsv",
        sep="\t",
        index=False
    )

    # --------------------------------------------------------
    # CONTAMINATION SCREENING
    # --------------------------------------------------------

    print("Screening negative controls...")

    contamination_flags, contamination_table = (
        identify_contaminants(
            metrics,
            args.ntc_multiplier
        )
    )

    contamination_table.to_csv(
        output_dir / "contamination_screen.tsv",
        sep="\t",
        index=False
    )

    # --------------------------------------------------------
    # APPLY FILTERING TREATMENT
    # --------------------------------------------------------

    print(f"Applying experiment: {args.experiment_id}")

    (
        filtered_table,
        retained,
        filtering_prevalence,
        passes_global,
        passes_prevalence,
        passes_contamination
    ) = apply_filter(
        table,
        environmental_samples,
        args.min_reads,
        args.min_samples,
        args.sample_min_reads,
        contamination_flags
    )

    # --------------------------------------------------------
    # DOCUMENT ASV REMOVAL REASONS
    # --------------------------------------------------------

    removal_reasons = generate_removal_reasons(
        table,
        metrics,
        retained,
        filtering_prevalence,
        passes_global,
        passes_prevalence,
        passes_contamination,
        contamination_flags,
        args.min_reads,
        args.min_samples,
        args.sample_min_reads,
        args.ntc_multiplier
    )

    removal_reasons.insert(
        0,
        "experiment_id",
        args.experiment_id
    )

    removal_reasons.to_csv(
        output_dir / "asv_removal_reasons.tsv",
        sep="\t",
        index=False
    )

    # --------------------------------------------------------
    # WRITE FILTERED FEATURE TABLE AND REPRESENTATIVE SEQUENCES
    # --------------------------------------------------------

    filtered_dir = output_dir / "filtered"
    filtered_dir.mkdir(parents=True, exist_ok=True)

    filtered_table_path = filtered_dir / "feature-table.tsv"

    filtered_table.to_csv(
        filtered_table_path,
        sep="\t"
    )

    filtered_fasta_path = filtered_dir / "rep-seqs.fasta"

    n_filtered_sequences = write_filtered_fasta(
        rep_seqs,
        filtered_table.index,
        filtered_fasta_path
    )

    if n_filtered_sequences != filtered_table.shape[0]:
        raise ValueError(
            "Filtered representative-sequence count does not match "
            "filtered feature-table ASV count: "
            f"{n_filtered_sequences} sequences versus "
            f"{filtered_table.shape[0]} ASVs."
        )

    # --------------------------------------------------------
    # TREATMENT SUMMARY
    # --------------------------------------------------------

    summary = pd.DataFrame([{
        "experiment_id": args.experiment_id,
        "marker": args.marker,
        "dada2_id": args.dada2_id,
        "min_reads": args.min_reads,
        "min_samples": args.min_samples,
        "sample_min_reads": args.sample_min_reads,
        "ntc_multiplier": args.ntc_multiplier,
        "asvs_input": int(table.shape[0]),
        "asvs_retained": int(filtered_table.shape[0]),
        "asvs_removed": int(
            table.shape[0] - filtered_table.shape[0]
        ),
        "sequences_input": int(len(rep_seqs)),
        "sequences_retained": int(n_filtered_sequences),
        "reads_input": int(table.to_numpy().sum()),
        "reads_retained": int(filtered_table.to_numpy().sum()),
        "environmental_samples": len(environmental_samples),
        "negative_control_samples": len(negative_samples),
        "mock_samples": len(mock_samples_present),
        "asvs_flagged_as_contaminants": int(
            contamination_flags.sum()
        ),
        "asvs_removed_by_contamination": int(
            (contamination_flags & ~retained).sum()
        ),
    }])

    summary.to_csv(
        output_dir / "treatment_summary.tsv",
        sep="\t",
        index=False
    )

    # --------------------------------------------------------
    # REPORT
    # --------------------------------------------------------

    print("\nASV FILTERING COMPLETE")
    print(f"Experiment: {args.experiment_id}")
    print(f"Marker: {args.marker}")
    print(f"DADA2 ID: {args.dada2_id}")
    print(f"Environmental samples: {len(environmental_samples)}")
    print(f"Negative controls: {len(negative_samples)}")
    print(f"Mock samples: {len(mock_samples_present)}")
    print(f"Input ASVs: {table.shape[0]:,}")
    print(f"Retained ASVs: {filtered_table.shape[0]:,}")
    print(
        f"Removed ASVs: "
        f"{table.shape[0] - filtered_table.shape[0]:,}"
    )
    print(f"Input sequences: {len(rep_seqs):,}")
    print(f"Retained sequences: {n_filtered_sequences:,}")
    print(f"Flagged contaminants: {int(contamination_flags.sum()):,}")
    print(f"Output: {output_dir}")


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print(f"\nERROR: {exc}", file=sys.stderr)
        raise SystemExit(1)