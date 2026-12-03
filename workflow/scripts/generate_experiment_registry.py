
#!/usr/bin/env python3

"""
Generate and validate the QIIME 2 experimental registry.

Reads:
    config/experiments.yml

Produces:
    results/experiments/registry.tsv
    results/experiments/registry.json
    results/experiments/registry_validation.txt

Supported schema:
    schema_version: 3

Experimental stages:
    1. DADA2 denoising
    2. ASV filtering
    3. BLAST candidate retrieval
    4. Taxonomic assignment

Each stage contains:
    - One registered baseline
    - One-factor-at-a-time (OFAT) experiments

The registry records individual experimental configurations.
It does not define or execute every possible combination of
configurations across stages.

Post hoc evaluation settings, including field replicate
definitions and rare-species evaluation tiers, are maintained
separately in post_hoc_experiments.yml.

This script does not run QIIME 2, DADA2, BLAST, or filtering.
It prepares and validates the experiment definitions for
Snakemake.
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
import math
import re

from copy import deepcopy
from pathlib import Path
from typing import Any

try:
    import yaml
except ImportError:
    raise SystemExit(
        "ERROR: PyYAML is required. Install it with:\n"
        "    pip install pyyaml"
    )


# ============================================================
# CONSTANTS
# ============================================================

SCRIPT_VERSION = "3.1.0"
SCHEMA_VERSION = 3

STAGES = (
    "dada2",
    "filtering",
    "blast_retrieval",
    "taxonomy",
)

ALLOWED_TOP_LEVEL_KEYS = {
    "schema_version",
    "baseline_id",
    "baseline",
    "dada2",
    "filtering",
    "blast_retrieval",
    "taxonomy",
}

ALLOWED_PARAMETERS = {
    "dada2": {
        "max_ee_f",
        "max_ee_r",
        "trunc_q",
    },
    "filtering": {
        "min_reads",
        "min_samples",
        "sample_min_reads",
        "ntc_multiplier",
    },
    "blast_retrieval": {
        "max_target_seqs",
    },
    "taxonomy": {
        "min_identity",
        "min_query_coverage",
        "max_evalue",
    },
}

TSV_FIELDS = [
    "stage",
    "experiment_id",
    "experiment_type",
    "baseline_id",
    "parameter",
    "value",
    "is_baseline",
    "description",
    "parameters_json",
    "source_section",
]


# ============================================================
# LOGGING
# ============================================================

def setup_logging(verbose: bool = False) -> None:
    level = logging.DEBUG if verbose else logging.INFO

    logging.basicConfig(
        level=level,
        format="%(asctime)s | %(levelname)s | %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )


# ============================================================
# GENERAL VALIDATION
# ============================================================

def require_mapping(
    value: Any,
    label: str,
) -> dict:
    if not isinstance(value, dict):
        raise ValueError(
            f"{label} must be a YAML mapping."
        )

    return value


def require_list(
    value: Any,
    label: str,
) -> list:
    if not isinstance(value, list):
        raise ValueError(
            f"{label} must be a YAML list."
        )

    return value


def validate_id(
    value: Any,
    label: str,
) -> str:
    if not isinstance(value, str):
        raise ValueError(
            f"{label}: ID must be a string."
        )

    value = value.strip()

    if not value:
        raise ValueError(
            f"{label}: ID cannot be empty."
        )

    if not re.fullmatch(
        r"[A-Za-z0-9][A-Za-z0-9_.-]*",
        value,
    ):
        raise ValueError(
            f"{label}: invalid ID '{value}'. "
            "Use letters, numbers, periods, "
            "underscores, and hyphens."
        )

    return value


def validate_numeric(
    value: Any,
    parameter: str,
) -> None:
    if isinstance(value, bool):
        raise ValueError(
            f"Parameter '{parameter}' cannot be boolean."
        )

    if not isinstance(value, (int, float)):
        raise ValueError(
            f"Parameter '{parameter}' must be numeric. "
            f"Received {value!r}."
        )

    if not math.isfinite(float(value)):
        raise ValueError(
            f"Parameter '{parameter}' must be finite."
        )


def validate_parameter_value(
    parameter: str,
    value: Any,
    stage: str,
) -> None:
    validate_numeric(
        value,
        parameter,
    )

    if stage == "dada2":
        if parameter in {
            "max_ee_f",
            "max_ee_r",
        }:
            if value < 0:
                raise ValueError(
                    f"{parameter} must be >= 0."
                )

        elif parameter == "trunc_q":
            if int(value) != value or value < 0:
                raise ValueError(
                    "trunc_q must be a non-negative integer."
                )

    elif stage == "filtering":
        if parameter in {
            "min_reads",
            "min_samples",
            "sample_min_reads",
        }:
            if int(value) != value or value < 1:
                raise ValueError(
                    f"{parameter} must be a positive integer."
                )

        elif parameter == "ntc_multiplier":
            if value < 0:
                raise ValueError(
                    "ntc_multiplier must be >= 0."
                )

    elif stage == "blast_retrieval":
        if parameter == "max_target_seqs":
            if int(value) != value or value < 1:
                raise ValueError(
                    "max_target_seqs must be a positive integer."
                )

    elif stage == "taxonomy":
        if parameter in {
            "min_identity",
            "min_query_coverage",
        }:
            if not 0 <= value <= 100:
                raise ValueError(
                    f"{parameter} must be between 0 and 100."
                )

        elif parameter == "max_evalue":
            if value <= 0:
                raise ValueError(
                    "max_evalue must be > 0."
                )


def validate_parameter_mapping(
    parameters: Any,
    stage: str,
    label: str,
    require_complete: bool = False,
) -> dict:
    parameters = require_mapping(
        parameters,
        label,
    )

    allowed = ALLOWED_PARAMETERS[stage]

    unknown = set(parameters) - allowed

    if unknown:
        raise ValueError(
            f"{label}: unknown parameter(s): "
            f"{', '.join(sorted(unknown))}"
        )

    if require_complete:
        missing = allowed - set(parameters)

        if missing:
            raise ValueError(
                f"{label}: missing parameter(s): "
                f"{', '.join(sorted(missing))}"
            )

    for parameter, value in parameters.items():
        validate_parameter_value(
            parameter,
            value,
            stage,
        )

    return deepcopy(parameters)


def validate_unique_ids(
    records: list[dict],
    label: str,
    id_field: str = "experiment_id",
) -> None:
    seen = set()

    for record in records:
        record_id = record[id_field]

        if record_id in seen:
            raise ValueError(
                f"Duplicate ID '{record_id}' in {label}."
            )

        seen.add(record_id)


# ============================================================
# YAML INPUT
# ============================================================

def load_experiments(
    experiments_path: Path,
) -> dict:
    if not experiments_path.exists():
        raise FileNotFoundError(
            "Experiment configuration not found: "
            f"{experiments_path}"
        )

    logging.info(
        "Reading experiment configuration: %s",
        experiments_path,
    )

    with experiments_path.open(
        "r",
        encoding="utf-8",
    ) as handle:
        config = yaml.safe_load(handle)

    config = require_mapping(
        config,
        "Experiment configuration",
    )

    unknown = set(config) - ALLOWED_TOP_LEVEL_KEYS

    if unknown:
        raise ValueError(
            "Unknown top-level configuration key(s): "
            f"{', '.join(sorted(unknown))}. "
            "Post hoc evaluation settings belong in "
            "post_hoc_experiments.yml."
        )

    if config.get("schema_version") != SCHEMA_VERSION:
        raise ValueError(
            "Unsupported or missing schema_version. "
            f"Expected schema_version: {SCHEMA_VERSION}."
        )

    required = {
        "baseline_id",
        "baseline",
        *STAGES,
    }

    missing = required - set(config)

    if missing:
        raise ValueError(
            "Missing required configuration section(s): "
            f"{', '.join(sorted(missing))}"
        )

    logging.info(
        "Validated top-level configuration structure."
    )

    return config


# ============================================================
# BASELINE VALIDATION
# ============================================================

def load_baseline(
    config: dict,
) -> tuple[str, dict]:
    baseline_id = validate_id(
        config["baseline_id"],
        "baseline_id",
    )

    baseline = require_mapping(
        config["baseline"],
        "baseline",
    )

    missing = set(STAGES) - set(baseline)

    unknown = set(baseline) - set(STAGES)

    if missing:
        raise ValueError(
            "Baseline is missing stage(s): "
            f"{', '.join(sorted(missing))}"
        )

    if unknown:
        raise ValueError(
            "Unknown baseline section(s): "
            f"{', '.join(sorted(unknown))}"
        )

    resolved = {}

    for stage in STAGES:
        resolved[stage] = validate_parameter_mapping(
            baseline[stage],
            stage,
            f"baseline.{stage}",
            require_complete=True,
        )

    logging.info(
        "Validated baseline '%s'.",
        baseline_id,
    )

    return baseline_id, resolved


# ============================================================
# EXPERIMENT RECORDS
# ============================================================

def make_record(
    *,
    stage: str,
    experiment_id: str,
    experiment_type: str,
    baseline_id: str,
    parameters: dict,
    source_section: str,
    parameter: str = "",
    value: Any = "",
    is_baseline: bool = False,
    description: str = "",
) -> dict:
    return {
        "stage": stage,
        "experiment_id": experiment_id,
        "experiment_type": experiment_type,
        "baseline_id": baseline_id,
        "parameter": parameter,
        "value": value,
        "is_baseline": is_baseline,
        "description": description,
        "parameters": deepcopy(parameters),
        "parameters_json": json.dumps(
            parameters,
            sort_keys=True,
            separators=(",", ":"),
            allow_nan=False,
        ),
        "source_section": source_section,
    }


# ============================================================
# OFAT EXPERIMENT GENERATION
# ============================================================

def generate_ofat_experiments(
    config: dict,
    stage: str,
    baseline_id: str,
    baseline_parameters: dict,
) -> list[dict]:
    records = []

    experiments = require_list(
        config[stage],
        stage,
    )

    allowed_parameters = ALLOWED_PARAMETERS[stage]

    for index, experiment in enumerate(experiments):
        label = f"{stage}[{index}]"

        experiment = require_mapping(
            experiment,
            label,
        )

        allowed_keys = {
            "experiment_id",
            "baseline_id",
            "parameter",
            "value",
            "description",
        }

        unknown = set(experiment) - allowed_keys

        if unknown:
            raise ValueError(
                f"{label}: unknown key(s): "
                f"{', '.join(sorted(unknown))}"
            )

        missing = {
            "experiment_id",
            "baseline_id",
            "parameter",
            "value",
        } - set(experiment)

        if missing:
            raise ValueError(
                f"{label}: missing required key(s): "
                f"{', '.join(sorted(missing))}"
            )

        experiment_id = validate_id(
            experiment["experiment_id"],
            f"{label}.experiment_id",
        )

        experiment_baseline_id = validate_id(
            experiment["baseline_id"],
            f"{label}.baseline_id",
        )

        if experiment_baseline_id != baseline_id:
            raise ValueError(
                f"{label}: baseline_id must be "
                f"'{baseline_id}'."
            )

        parameter = experiment["parameter"]

        if not isinstance(parameter, str):
            raise ValueError(
                f"{label}: parameter must be a string."
            )

        if parameter not in allowed_parameters:
            raise ValueError(
                f"{label}: parameter '{parameter}' "
                f"is not valid for stage '{stage}'."
            )

        if parameter not in baseline_parameters:
            raise ValueError(
                f"{label}: parameter '{parameter}' "
                "is missing from the baseline."
            )

        value = experiment["value"]

        validate_parameter_value(
            parameter,
            value,
            stage,
        )

        if value == baseline_parameters[parameter]:
            raise ValueError(
                f"{label}: value for '{parameter}' "
                "matches the baseline. An OFAT experiment "
                "must change its specified parameter."
            )

        parameters = deepcopy(
            baseline_parameters
        )

        parameters[parameter] = value

        description = experiment.get(
            "description",
            "",
        )

        if not isinstance(description, str):
            raise ValueError(
                f"{label}.description must be a string."
            )

        records.append(
            make_record(
                stage=stage,
                experiment_id=experiment_id,
                experiment_type="ofat",
                baseline_id=baseline_id,
                parameters=parameters,
                source_section=f"{stage}.{experiment_id}",
                parameter=parameter,
                value=value,
                description=description,
            )
        )

    validate_unique_ids(
        records,
        f"{stage} OFAT experiments",
    )

    logging.info(
        "%s: generated %d OFAT experiments.",
        stage,
        len(records),
    )

    return records


# ============================================================
# STAGE REGISTRY GENERATION
# ============================================================

def generate_stage_registry(
    config: dict,
    stage: str,
    baseline_id: str,
    baseline_parameters: dict,
) -> dict:
    logging.info(
        "Generating %s experiment registry.",
        stage,
    )

    baseline_record = make_record(
        stage=stage,
        experiment_id=baseline_id,
        experiment_type="baseline",
        baseline_id=baseline_id,
        parameters=baseline_parameters,
        source_section=f"baseline.{stage}",
        is_baseline=True,
        description="Registered stage baseline.",
    )

    ofat_records = generate_ofat_experiments(
        config,
        stage,
        baseline_id,
        baseline_parameters,
    )

    records = [
        baseline_record,
        *ofat_records,
    ]

    validate_unique_ids(
        records,
        f"{stage} registry",
    )

    configs = {
        record["experiment_id"]: deepcopy(
            record["parameters"]
        )
        for record in records
    }

    return {
        "stage": stage,
        "baseline_id": baseline_id,
        "baseline": deepcopy(baseline_parameters),
        "configs": configs,
        "ids": list(configs),
        "records": records,
        "ofat_ids": [
            record["experiment_id"]
            for record in ofat_records
        ],
    }


# ============================================================
# CROSS-STAGE VALIDATION
# ============================================================

def validate_cross_stage(
    stage_registries: dict,
) -> None:

    for stage in STAGES:
        registry = stage_registries[stage]

        if registry["baseline_id"] not in registry["configs"]:
            raise ValueError(
                f"{stage}: baseline ID is missing from configs."
            )

    # All four stages use the same registered baseline ID.
    baseline_ids = {
        stage_registries[stage]["baseline_id"]
        for stage in STAGES
    }

    if len(baseline_ids) != 1:
        raise ValueError(
            "All stages must use the same baseline ID."
        )

    # Taxonomy E-value is held constant in the supplied
    # OFAT design. It is not an experimental factor.
    taxonomy_baseline = stage_registries[
        "taxonomy"
    ]["baseline"]

    for record in stage_registries["taxonomy"]["records"]:
        if (
            record["parameters"]["max_evalue"]
            != taxonomy_baseline["max_evalue"]
        ):
            raise ValueError(
                f"Taxonomy experiment '{record['experiment_id']}' "
                "changes max_evalue. This parameter is held "
                "constant in the current experimental design."
            )

    logging.info(
        "Cross-stage validation passed."
    )


# ============================================================
# COMPLETE REGISTRY
# ============================================================

def validate_registry_records(
    records: list[dict],
) -> None:
    if not records:
        raise ValueError(
            "No experiments were generated."
        )

    seen = set()

    for record in records:
        key = (
            record["stage"],
            record["experiment_id"],
        )

        if key in seen:
            raise ValueError(
                f"Duplicate registry entry: {key}"
            )

        seen.add(key)

    logging.info(
        "Validated %d unique stage configurations.",
        len(records),
    )


def generate_registry(
    config: dict,
) -> dict:
    baseline_id, baseline = load_baseline(
        config
    )

    stage_registries = {}

    for stage in STAGES:
        stage_registries[stage] = generate_stage_registry(
            config,
            stage,
            baseline_id,
            baseline[stage],
        )

    validate_cross_stage(
        stage_registries
    )

    records = []

    for stage in STAGES:
        records.extend(
            stage_registries[stage]["records"]
        )

    validate_registry_records(
        records
    )

    return {
        "schema_version": SCHEMA_VERSION,
        "script_version": SCRIPT_VERSION,
        "baseline_id": baseline_id,
        "baseline": baseline,
        "stages": stage_registries,
        "experiment_count": len(records),
        "experiments": records,
    }


# ============================================================
# TSV OUTPUT
# ============================================================

def write_registry_tsv(
    records: list[dict],
    output_path: Path,
) -> None:
    output_path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    with output_path.open(
        "w",
        encoding="utf-8",
        newline="",
    ) as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=TSV_FIELDS,
            delimiter="\t",
            extrasaction="ignore",
        )

        writer.writeheader()

        for record in records:
            writer.writerow({
                field: record.get(field, "")
                for field in TSV_FIELDS
            })

    logging.info(
        "Wrote TSV registry: %s",
        output_path,
    )


# ============================================================
# JSON OUTPUT
# ============================================================

def write_registry_json(
    registry: dict,
    output_path: Path,
) -> None:
    output_path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    with output_path.open(
        "w",
        encoding="utf-8",
    ) as handle:
        json.dump(
            registry,
            handle,
            indent=2,
            sort_keys=True,
            allow_nan=False,
        )

        handle.write("\n")

    logging.info(
        "Wrote JSON registry: %s",
        output_path,
    )


# ============================================================
# VALIDATION REPORT
# ============================================================

def write_validation_report(
    registry: dict,
    output_path: Path,
) -> None:
    output_path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    lines = [
        "EXPERIMENT REGISTRY VALIDATION",
        "==============================",
        "",
        f"Script version: {SCRIPT_VERSION}",
        f"Schema version: {SCHEMA_VERSION}",
        f"Baseline ID: {registry['baseline_id']}",
        f"Total registered stage configurations: "
        f"{registry['experiment_count']}",
        "",
        "STAGE SUMMARY",
        "-------------",
    ]

    for stage in STAGES:
        stage_registry = registry["stages"][stage]

        lines.extend([
            "",
            stage.upper(),
            f"  Baseline: {stage_registry['baseline_id']}",
            f"  Total registered configurations: "
            f"{len(stage_registry['configs'])}",
            f"  OFAT experiments: "
            f"{len(stage_registry['ofat_ids'])}",
            "  Configurations:",
        ])

        for experiment_id, parameters in stage_registry["configs"].items():
            lines.append(
                "    "
                + experiment_id
                + " | "
                + json.dumps(
                    parameters,
                    sort_keys=True,
                )
            )

    lines.extend([
        "",
        "EXPERIMENTAL DESIGN NOTES",
        "-------------------------",
        "  Each stage has one registered baseline configuration.",
        "  OFAT experiments change one parameter relative to their stage baseline.",
        "  DADA2 truncation lengths remain marker-specific in config.yml.",
        "  BLAST retrieval depth is registered as an independent experimental factor.",
        "  The BLAST baseline retrieval depth is 500 target sequences.",
        "  The 1000- and 5000-target treatments are separate OFAT configurations.",
        "  Taxonomy max_evalue remains fixed at its baseline value.",
        "  Stage configurations are registry entries, not complete pipeline executions.",
        "  Cross-stage execution combinations are determined by the Snakemake workflow.",
        "  Post hoc evaluation settings are maintained separately in post_hoc_experiments.yml.",
        "",
        "VALIDATION STATUS: PASS",
        "",
    ])

    output_path.write_text(
        "\n".join(lines),
        encoding="utf-8",
    )

    logging.info(
        "Wrote validation report: %s",
        output_path,
    )


# ============================================================
# COMMAND LINE
# ============================================================

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Generate and validate the schema v3 "
            "QIIME 2 experimental registry."
        )
    )

    parser.add_argument(
        "--experiments",
        type=Path,
        default=Path(
            "/qiime2_project/config/experiments.yml"
        ),
        help="Path to experiments.yml.",
    )

    parser.add_argument(
        "--outdir",
        type=Path,
        default=Path(
            "/qiime2_project/results/experiments"
        ),
        help="Output directory for registry files.",
    )

    parser.add_argument(
        "--verbose",
        action="store_true",
        help="Enable verbose logging.",
    )

    return parser.parse_args()


# ============================================================
# MAIN
# ============================================================

def main() -> int:
    args = parse_args()

    setup_logging(
        verbose=args.verbose,
    )

    try:
        config = load_experiments(
            args.experiments
        )

        registry = generate_registry(
            config
        )

        args.outdir.mkdir(
            parents=True,
            exist_ok=True,
        )

        write_registry_tsv(
            registry["experiments"],
            args.outdir / "registry.tsv",
        )

        write_registry_json(
            registry,
            args.outdir / "registry.json",
        )

        write_validation_report(
            registry,
            args.outdir / "registry_validation.txt",
        )

        logging.info(
            "Experiment registry generated successfully."
        )

        logging.info(
            "Total registered stage configurations: %d",
            registry["experiment_count"],
        )

        for stage in STAGES:
            stage_registry = registry["stages"][stage]

            logging.info(
                "%s: %d configurations (%d OFAT).",
                stage,
                len(stage_registry["configs"]),
                len(stage_registry["ofat_ids"]),
            )

        return 0

    except Exception as error:
        logging.error(
            "%s: %s",
            type(error).__name__,
            error,
        )

        if args.verbose:
            logging.exception(
                "Registry generation failed."
            )

        return 1


if __name__ == "__main__":
    raise SystemExit(main())
