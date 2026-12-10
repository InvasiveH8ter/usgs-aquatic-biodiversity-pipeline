
# ============================================================
# OFAT WORKFLOW CONFIGURATION
# ============================================================


# ============================================================
# EXPERIMENT CONFIGURATION
# ============================================================

if not EXPERIMENTS_FILE.exists():
    raise FileNotFoundError(
        f"Experiment configuration not found: {EXPERIMENTS_FILE}"
    )

with EXPERIMENTS_FILE.open("r", encoding="utf-8") as handle:
    EXPERIMENTS = yaml.safe_load(handle)

if not isinstance(EXPERIMENTS, dict):
    raise ValueError(
        "OFAT experiment configuration must contain a YAML mapping."
    )

SCHEMA_VERSION = EXPERIMENTS.get("schema_version")

if SCHEMA_VERSION != 3:
    raise ValueError(
        "Expected OFAT experiments schema_version 3. "
        f"Found: {SCHEMA_VERSION}"
    )

BASELINE_ID = EXPERIMENTS.get("baseline_id", "baseline")

BASELINE = EXPERIMENTS.get("baseline", {})

if not isinstance(BASELINE, dict):
    raise ValueError(
        "baseline must be a YAML mapping."
    )


# ============================================================
# EXPERIMENT REGISTRY
# ============================================================

REGISTRY_DIR = OFAT_RESULTS_ROOT / "experiments"

REGISTRY_TSV = REGISTRY_DIR / "registry.tsv"
REGISTRY_JSON = REGISTRY_DIR / "registry.json"
REGISTRY_REPORT = REGISTRY_DIR / "registry_validation.txt"

REGISTRY_SCRIPT = (
    SHARED_SCRIPTS_DIR
    / "generate_experiment_registry.py"
)

REGISTRY_TARGETS = [
    str(REGISTRY_TSV),
    str(REGISTRY_JSON),
    str(REGISTRY_REPORT),
]


def build_stage_registry(
    stage_name,
    baseline_parameters,
    experiments,
):
    """Expand OFAT experiments into complete configurations."""

    if not isinstance(baseline_parameters, dict):
        raise ValueError(
            f"{stage_name} baseline must be a mapping."
        )

    if not isinstance(experiments, list):
        raise ValueError(
            f"{stage_name} experiments must be a YAML list."
        )

    configurations = {
        BASELINE_ID: {
            **baseline_parameters,
            "experiment_id": BASELINE_ID,
            "baseline_id": BASELINE_ID,
            "parameter": "baseline",
            "value": None,
            "experiment_type": "baseline",
        }
    }

    allowed_parameters = set(baseline_parameters)

    for item in experiments:

        if not isinstance(item, dict):
            raise ValueError(
                f"Invalid {stage_name} experiment record: {item}"
            )

        required_fields = {
            "experiment_id",
            "baseline_id",
            "parameter",
            "value",
        }

        missing = required_fields - set(item)

        if missing:
            raise ValueError(
                f"{stage_name} experiment is missing fields: "
                f"{sorted(missing)}"
            )

        experiment_id = str(item["experiment_id"])

        if not experiment_id:
            raise ValueError(
                f"{stage_name} contains an empty experiment ID."
            )

        if experiment_id in configurations:
            raise ValueError(
                f"Duplicate {stage_name} experiment ID: "
                f"{experiment_id}"
            )

        if item["baseline_id"] != BASELINE_ID:
            raise ValueError(
                f"{stage_name} experiment '{experiment_id}' "
                f"references unsupported baseline: "
                f"{item['baseline_id']}"
            )

        parameter = item["parameter"]

        if parameter not in allowed_parameters:
            raise ValueError(
                f"{stage_name} experiment '{experiment_id}' "
                f"uses unknown parameter: {parameter}"
            )

        configurations[experiment_id] = {
            **baseline_parameters,
            parameter: item["value"],
            "experiment_id": experiment_id,
            "baseline_id": BASELINE_ID,
            "parameter": parameter,
            "value": item["value"],
            "experiment_type": "ofat",
        }

    return configurations


# ============================================================
# EXPERIMENT CONFIGURATION REGISTRIES
# ============================================================

DADA2_BASELINE = BASELINE.get("dada2", {})

DADA2_CONFIGS = build_stage_registry(
    stage_name="DADA2",
    baseline_parameters=DADA2_BASELINE,
    experiments=EXPERIMENTS.get("dada2", []),
)

DADA2_IDS = list(DADA2_CONFIGS)

DADA2_SENSITIVITY_IDS = [
    experiment_id
    for experiment_id in DADA2_IDS
    if experiment_id != BASELINE_ID
]


FILTERING_BASELINE = BASELINE.get("filtering", {})

FILTERING_CONFIGS = build_stage_registry(
    stage_name="Phase 1 filtering",
    baseline_parameters=FILTERING_BASELINE,
    experiments=EXPERIMENTS.get("filtering", []),
)

FILTERING_IDS = list(FILTERING_CONFIGS)

FILTERING_SENSITIVITY_IDS = [
    experiment_id
    for experiment_id in FILTERING_IDS
    if experiment_id != BASELINE_ID
]


BLAST_RETRIEVAL_BASELINE = BASELINE.get("blast_retrieval", {})

BLAST_RETRIEVAL_CONFIGS = build_stage_registry(
    stage_name="BLAST retrieval",
    baseline_parameters=BLAST_RETRIEVAL_BASELINE,
    experiments=EXPERIMENTS.get("blast_retrieval", []),
)

BLAST_RETRIEVAL_IDS = list(BLAST_RETRIEVAL_CONFIGS)

BLAST_RETRIEVAL_SENSITIVITY_IDS = [
    experiment_id
    for experiment_id in BLAST_RETRIEVAL_IDS
    if experiment_id != BASELINE_ID
]


TAXONOMY_BASELINE = BASELINE.get("taxonomy", {})

TAXONOMY_CONFIGS = build_stage_registry(
    stage_name="taxonomy",
    baseline_parameters=TAXONOMY_BASELINE,
    experiments=EXPERIMENTS.get("taxonomy", []),
)

TAXONOMY_IDS = list(TAXONOMY_CONFIGS)

TAXONOMY_SENSITIVITY_IDS = [
    experiment_id
    for experiment_id in TAXONOMY_IDS
    if experiment_id != BASELINE_ID
]


# ============================================================
# EXPERIMENTAL DESIGN
# ============================================================

FILTERING_RUNS = [
    {
        "marker": marker,
        "dada2_id": dada2_id,
        "filtering_id": filtering_id,
    }
    for marker in MARKERS
    for dada2_id in DADA2_IDS
    for filtering_id in FILTERING_IDS
]


FILTERED_BLAST_RUNS = [
    {
        "marker": marker,
        "dada2_id": dada2_id,
        "filtering_id": filtering_id,
    }
    for marker in MARKERS
    for dada2_id in DADA2_IDS
    for filtering_id in FILTERING_IDS
]


BLAST_RETRIEVAL_RUNS = [
    {
        "marker": marker,
        "retrieval_id": retrieval_id,
        "max_target_seqs": (
            BLAST_RETRIEVAL_CONFIGS[retrieval_id][
                "max_target_seqs"
            ]
        ),
    }
    for marker in MARKERS
    for retrieval_id in BLAST_RETRIEVAL_SENSITIVITY_IDS
]


TAXONOMY_RUNS = [
    {
        "marker": marker,
        "dada2_id": dada2_id,
        "filtering_id": filtering_id,
        "taxonomy_id": taxonomy_id,
    }
    for marker in MARKERS
    for dada2_id in DADA2_IDS
    for filtering_id in FILTERING_IDS
    for taxonomy_id in TAXONOMY_IDS
]


UNFILTERED_TAXONOMY_RUNS = [
    {
        "marker": marker,
        "retrieval_id": retrieval_id,
        "taxonomy_id": taxonomy_id,
    }
    for marker in MARKERS
    for retrieval_id in BLAST_RETRIEVAL_IDS
    for taxonomy_id in TAXONOMY_IDS
]


# ============================================================
# FIELD REPLICATE CONFIGURATION
# ============================================================

REPLICATE_CONFIG = EXPERIMENTS.get("replicates", {})

REPLICATES_ENABLED = bool(
    REPLICATE_CONFIG.get("enabled", False)
)

REPLICATE_METADATA_CONFIG = REPLICATE_CONFIG.get(
    "metadata",
    {},
)

REPLICATE_IDENTIFICATION = REPLICATE_CONFIG.get(
    "identification",
    {},
)

REPLICATE_GROUPS = REPLICATE_IDENTIFICATION.get(
    "groups",
    [],
)

if REPLICATES_ENABLED:

    if REPLICATE_IDENTIFICATION.get("method") != "explicit_groups":
        raise ValueError(
            "Replicate identification must use explicit_groups."
        )

    if not REPLICATE_GROUPS:
        raise ValueError(
            "Replicate evaluation is enabled but no groups "
            "are registered."
        )

    replicate_group_ids = [
        item.get("replicate_group")
        for item in REPLICATE_GROUPS
    ]

    if len(replicate_group_ids) != len(set(replicate_group_ids)):
        raise ValueError(
            "Duplicate replicate group identifiers detected."
        )

    replicate_sample_ids = [
        sample
        for group in REPLICATE_GROUPS
        for sample in group.get("samples", [])
    ]

    if len(replicate_sample_ids) != len(set(replicate_sample_ids)):
        raise ValueError(
            "A sample is assigned to multiple replicate groups."
        )


REPLICATE_MANIFEST = BASE_DIR / REPLICATE_CONFIG.get(
    "output", {}
).get(
    "file",
    "results/ofat/experiments/replicates.tsv",
)


# ============================================================
# INPUT VALIDATION
# ============================================================

REQUIRED_BASELINES = {
    "DADA2": DADA2_BASELINE,
    "filtering": FILTERING_BASELINE,
    "BLAST retrieval": BLAST_RETRIEVAL_BASELINE,
    "taxonomy": TAXONOMY_BASELINE,
}

for stage_name, baseline_parameters in REQUIRED_BASELINES.items():

    if not baseline_parameters:
        raise ValueError(
            f"Missing baseline.{stage_name} configuration."
        )

if not METADATA_FILE.exists():
    raise FileNotFoundError(
        f"Metadata file not found: {METADATA_FILE}"
    )

if not REGISTRY_SCRIPT.exists():
    raise FileNotFoundError(
        f"Registry generation script not found: {REGISTRY_SCRIPT}"
    )

if not FASTQ_DIR.exists():
    raise FileNotFoundError(
        f"FASTQ directory not found: {FASTQ_DIR}"
    )


# ============================================================
# DADA2 CONFIGURATION VALIDATION
# ============================================================

REQUIRED_DADA2 = [
    "max_ee_f",
    "max_ee_r",
    "trunc_q",
]

for experiment_id, settings in DADA2_CONFIGS.items():

    for parameter in REQUIRED_DADA2:

        if parameter not in settings:
            raise ValueError(
                f"DADA2 experiment '{experiment_id}' "
                f"is missing parameter: {parameter}"
            )

        value = settings[parameter]

        if (
            not isinstance(value, (int, float))
            or isinstance(value, bool)
            or value < 0
        ):
            raise ValueError(
                f"Invalid DADA2 parameter {parameter} "
                f"in experiment '{experiment_id}': {value}"
            )


# ============================================================
# ASV FILTERING CONFIGURATION VALIDATION
# ============================================================

REQUIRED_FILTERING = [
    "min_reads",
    "min_samples",
    "sample_min_reads",
    "ntc_multiplier",
]


def validate_filtering_registry(
    stage_name,
    configurations,
):
    for experiment_id, settings in configurations.items():

        for parameter in REQUIRED_FILTERING:

            if parameter not in settings:
                raise ValueError(
                    f"{stage_name} experiment '{experiment_id}' "
                    f"is missing parameter: {parameter}"
                )

            value = settings[parameter]

            if (
                not isinstance(value, int)
                or isinstance(value, bool)
                or value < 1
            ):
                raise ValueError(
                    f"Invalid {stage_name} parameter {parameter} "
                    f"in experiment '{experiment_id}': {value}"
                )


validate_filtering_registry(
    "Phase 1 filtering",
    FILTERING_CONFIGS,
)


# ============================================================
# TAXONOMY CONFIGURATION VALIDATION
# ============================================================

REQUIRED_TAXONOMY = [
    "min_identity",
    "min_query_coverage",
    "max_evalue",
]

for experiment_id, settings in TAXONOMY_CONFIGS.items():

    for parameter in REQUIRED_TAXONOMY:

        if parameter not in settings:
            raise ValueError(
                f"Taxonomy experiment '{experiment_id}' "
                f"is missing parameter: {parameter}"
            )

    for parameter in [
        "min_identity",
        "min_query_coverage",
    ]:

        value = settings[parameter]

        if (
            not isinstance(value, (int, float))
            or isinstance(value, bool)
            or not 0 <= value <= 100
        ):
            raise ValueError(
                f"Invalid taxonomy parameter {parameter} "
                f"in experiment '{experiment_id}': {value}"
            )

    evalue = settings["max_evalue"]

    if (
        not isinstance(evalue, (int, float))
        or isinstance(evalue, bool)
        or evalue <= 0
    ):
        raise ValueError(
            f"Invalid max_evalue in taxonomy experiment "
            f"'{experiment_id}': {evalue}"
        )


# ============================================================
# BLAST RETRIEVAL CONFIGURATION VALIDATION
# ============================================================

for experiment_id, settings in BLAST_RETRIEVAL_CONFIGS.items():

    if "max_target_seqs" not in settings:
        raise ValueError(
            f"BLAST retrieval experiment '{experiment_id}' "
            "is missing max_target_seqs."
        )

    value = settings["max_target_seqs"]

    if (
        not isinstance(value, int)
        or isinstance(value, bool)
        or value < 1
    ):
        raise ValueError(
            f"Invalid max_target_seqs in BLAST retrieval "
            f"experiment '{experiment_id}': {value}"
        )


# ============================================================
# EXPERIMENT IDENTIFIER VALIDATION
# ============================================================

EXPERIMENT_ID_GROUPS = {
    "DADA2": DADA2_IDS,
    "Phase 1 filtering": FILTERING_IDS,
    "BLAST retrieval": BLAST_RETRIEVAL_IDS,
    "taxonomy": TAXONOMY_IDS,
}

for group_name, identifiers in EXPERIMENT_ID_GROUPS.items():

    if len(identifiers) != len(set(identifiers)):
        raise ValueError(
            f"Duplicate experiment identifiers in {group_name}."
        )


# ============================================================
# EXPERIMENT REGISTRY GENERATION
# ============================================================

rule generate_experiment_registry:
    input:
        experiments=str(EXPERIMENTS_FILE),
        script=str(REGISTRY_SCRIPT)

    output:
        tsv=str(REGISTRY_TSV),
        json=str(REGISTRY_JSON),
        report=str(REGISTRY_REPORT)

    params:
        outdir=str(REGISTRY_DIR)

    threads: 1

    log:
        str(LOGS_ROOT / "experiments" / "registry.log")

    shell:
        r"""
        set -euo pipefail

        python {input.script:q} \
            --experiments {input.experiments:q} \
            --outdir {params.outdir:q} \
            --verbose \
            > {log:q} 2>&1
        """
