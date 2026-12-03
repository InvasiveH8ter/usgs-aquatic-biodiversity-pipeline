
# ============================================================
# SAMPLE PREPARATION
# ============================================================

import csv
import math
import random
import re

from pathlib import Path

# ============================================================
# PREPARATION TARGETS
# ============================================================

PREPARATION_TARGETS = [
    str(RESULTS_ROOT / "preparation" / "manifest.tsv"),
    str(RESULTS_ROOT / "preparation" / "metadata.tsv"),
    str(RESULTS_ROOT / "preparation" / "samples.tsv"),
]

rule prepare_samples:
    input:
        metadata=str(METADATA_FILE),
        raw_fastqs=RAW_FASTQS

    output:
        manifest=f"{RESULTS_ROOT}/preparation/manifest.tsv",
        metadata=f"{RESULTS_ROOT}/preparation/metadata.tsv",
        samples=f"{RESULTS_ROOT}/preparation/samples.tsv"

    params:
        test_fraction=float(
            config.get("test_fraction", 0)
        ),

        test_seed=int(
            config.get("test_seed", 42)
        ),

        mock_samples=config.get(
            "controls", {}
        ).get(
            "mock_samples", []
        ),

        ntc_samples=config.get(
            "controls", {}
        ).get(
            "ntc_samples", []
        )

    run:

        # ----------------------------------------------------
        # Validate test fraction
        # ----------------------------------------------------

        fraction = params.test_fraction

        if not math.isfinite(fraction):
            raise ValueError(
                "test_fraction must be finite."
            )

        if not 0 <= fraction <= 1:
            raise ValueError(
                "test_fraction must be between 0 and 1."
            )

        # A value of 0 disables test downsampling.
        # A value of 1 retains all biological samples.
        # Intermediate values retain the specified fraction.


        # ----------------------------------------------------
        # Validate configured control IDs
        # ----------------------------------------------------

        if not isinstance(params.mock_samples, list):
            raise ValueError(
                "controls.mock_samples must be a YAML list."
            )

        if not isinstance(params.ntc_samples, list):
            raise ValueError(
                "controls.ntc_samples must be a YAML list."
            )

        mock_samples = set(
            params.mock_samples
        )

        ntc_samples = set(
            params.ntc_samples
        )

        if not all(
            isinstance(sample, str) and sample.strip()
            for sample in mock_samples | ntc_samples
        ):
            raise ValueError(
                "Configured control sample IDs must be "
                "non-empty strings."
            )

        if mock_samples & ntc_samples:
            raise ValueError(
                "A sample is listed as both a mock and an NTC: "
                f"{sorted(mock_samples & ntc_samples)}"
            )


        # ----------------------------------------------------
        # Identify paired FASTQ files
        # ----------------------------------------------------

        all_fastqs = [
            Path(path)
            for path in input.raw_fastqs
        ]

        if not all_fastqs:
            raise ValueError(
                "No raw FASTQ files were provided."
            )

        # Supported naming patterns:
        #
        # SAMPLE_S1_L001_R1_001.fastq.gz
        # SAMPLE_R1_001.fastq.gz
        #
        # The optional sequencing-lane component is removed
        # when determining the sample ID.

        r1_pattern = re.compile(
            r"^(?P<sample>.+?)"
            r"(?:_S\d+_L\d+)?"
            r"_R1_001\.fastq\.gz$"
        )

        r2_pattern = re.compile(
            r"^(?P<sample>.+?)"
            r"(?:_S\d+_L\d+)?"
            r"_R2_001\.fastq\.gz$"
        )

        r1_files = {}
        r2_files = {}

        for path in all_fastqs:

            filename = path.name

            r1_match = r1_pattern.match(filename)
            r2_match = r2_pattern.match(filename)

            if r1_match:

                sample_id = r1_match.group("sample")

                if sample_id in r1_files:
                    raise ValueError(
                        f"Multiple R1 files detected for "
                        f"sample '{sample_id}': "
                        f"{r1_files[sample_id]} and {path}. "
                        "This workflow currently expects one "
                        "R1/R2 pair per sample. Multiple "
                        "sequencing lanes must be combined "
                        "or handled separately."
                    )

                r1_files[sample_id] = path

            elif r2_match:

                sample_id = r2_match.group("sample")

                if sample_id in r2_files:
                    raise ValueError(
                        f"Multiple R2 files detected for "
                        f"sample '{sample_id}': "
                        f"{r2_files[sample_id]} and {path}. "
                        "This workflow currently expects one "
                        "R1/R2 pair per sample."
                    )

                r2_files[sample_id] = path

            else:

                raise ValueError(
                    "Unrecognized FASTQ filename: "
                    f"{filename}. Expected "
                    "SAMPLE_S1_L001_R1_001.fastq.gz or "
                    "SAMPLE_R1_001.fastq.gz naming."
                )

        if not r1_files:
            raise ValueError(
                "No R1 FASTQ files were discovered."
            )

        if not r2_files:
            raise ValueError(
                "No R2 FASTQ files were discovered."
            )

        missing_r2 = (
            set(r1_files) - set(r2_files)
        )

        missing_r1 = (
            set(r2_files) - set(r1_files)
        )

        if missing_r2:
            raise FileNotFoundError(
                "Missing R2 FASTQ files for sample(s): "
                f"{sorted(missing_r2)}"
            )

        if missing_r1:
            raise FileNotFoundError(
                "Missing R1 FASTQ files for sample(s): "
                f"{sorted(missing_r1)}"
            )

        discovered_samples = set(r1_files)

        sample_pairs = {
            sample_id: {
                "r1": str(
                    r1_files[sample_id].resolve()
                ),
                "r2": str(
                    r2_files[sample_id].resolve()
                ),
            }
            for sample_id in sorted(discovered_samples)
        }

        if not sample_pairs:
            raise ValueError(
                "No valid paired-end FASTQ samples were discovered."
            )


        # ----------------------------------------------------
        # Validate control membership
        # ----------------------------------------------------

        control_samples = (
            mock_samples | ntc_samples
        )

        missing_controls = (
            control_samples - discovered_samples
        )

        if missing_controls:
            raise ValueError(
                "Configured control samples were not found "
                "in the FASTQ files: "
                f"{sorted(missing_controls)}"
            )

        environmental_samples = (
            discovered_samples - control_samples
        )

        if not environmental_samples:
            raise ValueError(
                "No environmental samples were discovered."
            )


        # ----------------------------------------------------
        # Read and validate metadata
        # ----------------------------------------------------

        with open(
            input.metadata,
            "r",
            newline="",
            encoding="utf-8-sig"
        ) as handle:

            reader = csv.DictReader(
                handle,
                delimiter="\t"
            )

            original_fields = reader.fieldnames

            if not original_fields:
                raise ValueError(
                    "Metadata file is empty or missing a header."
                )

            if len(original_fields) != len(set(original_fields)):
                raise ValueError(
                    "Metadata contains duplicate column names."
                )

            # Accept either original SampleID or QIIME-style
            # sample-id. Preserve the source header unchanged.

            if "SampleID" in original_fields:

                sample_id_column = "SampleID"

            elif "sample-id" in original_fields:

                sample_id_column = "sample-id"

            else:

                raise ValueError(
                    "Metadata must contain either a 'SampleID' "
                    "or 'sample-id' column. "
                    f"Found columns: {original_fields}"
                )

            metadata_rows = list(reader)

        metadata_by_sample = {}

        for row_number, row in enumerate(
            metadata_rows,
            start=2
        ):

            sample_id = (
                row.get(sample_id_column) or ""
            ).strip()

            if not sample_id:
                raise ValueError(
                    "Metadata contains a missing or empty "
                    f"sample ID at row {row_number}."
                )

            if sample_id in metadata_by_sample:
                raise ValueError(
                    f"Duplicate metadata entry: '{sample_id}'"
                )

            row[sample_id_column] = sample_id

            metadata_by_sample[sample_id] = row


        # ----------------------------------------------------
        # Validate FASTQ-to-metadata correspondence
        # ----------------------------------------------------

        missing_metadata = (
            discovered_samples - set(metadata_by_sample)
        )

        if missing_metadata:
            raise ValueError(
                "FASTQ samples are missing from metadata.tsv: "
                f"{sorted(missing_metadata)}"
            )

        # Extra metadata rows are allowed because metadata may
        # contain samples that are not part of this FASTQ run.

        extra_metadata = (
            set(metadata_by_sample) - discovered_samples
        )

        if extra_metadata:
            print(
                "WARNING: Metadata contains "
                f"{len(extra_metadata)} sample(s) without "
                "matching FASTQ files. These rows will be excluded."
            )

        output_metadata_fields = list(
            original_fields
        )


        # ----------------------------------------------------
        # Select biological test subset
        # ----------------------------------------------------

        biological_samples = sorted(
            environmental_samples
        )

        if fraction in (0, 1):

            selected_biological = biological_samples

        else:

            n_keep = max(
                1,
                math.ceil(
                    len(biological_samples) * fraction
                )
            )

            n_keep = min(
                n_keep,
                len(biological_samples)
            )

            rng = random.Random(
                params.test_seed
            )

            selected_biological = sorted(
                rng.sample(
                    biological_samples,
                    n_keep
                )
            )

        # Controls are always retained, regardless of
        # test_fraction.

        selected_samples = sorted(
            set(selected_biological) | control_samples
        )

        if not selected_samples:
            raise ValueError(
                "No samples were selected for processing."
            )

        # ----------------------------------------------------
        # Write QIIME 2 paired-end manifest (V2 format)
        # ----------------------------------------------------

        with open(
            output.manifest,
            "w",
            newline="",
            encoding="utf-8"
        ) as handle:

            writer = csv.writer(
                handle,
                delimiter="\t"
            )

            writer.writerow([
                "sample-id",
                "forward-absolute-filepath",
                "reverse-absolute-filepath"
            ])

            for sample_id in selected_samples:

                writer.writerow([
                    sample_id,
                    sample_pairs[sample_id]["r1"],
                    sample_pairs[sample_id]["r2"]
                ])


        # ----------------------------------------------------
        # Write subset metadata
        # ----------------------------------------------------

        with open(
            output.metadata,
            "w",
            newline="",
            encoding="utf-8"
        ) as handle:

            writer = csv.DictWriter(
                handle,
                fieldnames=output_metadata_fields,
                delimiter="\t",
                extrasaction="ignore"
            )

            writer.writeheader()

            for sample_id in selected_samples:

                row = metadata_by_sample[sample_id]

                writer.writerow({
                    field: row.get(field, "")
                    for field in output_metadata_fields
                })


        # ----------------------------------------------------
        # Write normalized sample inventory
        # ----------------------------------------------------

        with open(
            output.samples,
            "w",
            newline="",
            encoding="utf-8"
        ) as handle:

            writer = csv.writer(
                handle,
                delimiter="\t"
            )

            writer.writerow([
                "SampleID",
                "sample-type"
            ])

            for sample_id in selected_samples:

                if sample_id in mock_samples:

                    sample_type = "mock"

                elif sample_id in ntc_samples:

                    sample_type = "negative_control"

                else:

                    sample_type = "environmental"

                writer.writerow([
                    sample_id,
                    sample_type
                ])


        # ----------------------------------------------------
        # Report results
        # ----------------------------------------------------

        selected_mock = (
            set(selected_samples) & mock_samples
        )

        selected_ntc = (
            set(selected_samples) & ntc_samples
        )

        print("\n========================================")
        print("SAMPLE PREPARATION COMPLETED")
        print("========================================")

        print(
            f"Discovered samples: "
            f"{len(discovered_samples)}"
        )

        print(
            f"Environmental samples available: "
            f"{len(environmental_samples)}"
        )

        print(
            f"Environmental samples selected: "
            f"{len(selected_biological)}"
        )

        print(
            f"Mock samples retained: "
            f"{len(selected_mock)}"
        )

        print(
            f"NTC samples retained: "
            f"{len(selected_ntc)}"
        )

        print(
            f"Total selected samples: "
            f"{len(selected_samples)}"
        )

        print(
            f"Test fraction: "
            f"{fraction}"
        )

        print(
            f"Test seed: "
            f"{params.test_seed}"
        )

        print(
            f"Metadata source ID column: "
            f"{sample_id_column}"
        )

        print(
            f"Output metadata ID column: "
            f"{sample_id_column}"
        )

        print(
            f"Replicate sample IDs retained independently: "
            f"{len(set(selected_samples) & set(environmental_samples))}"
        )

        print("========================================\n")
