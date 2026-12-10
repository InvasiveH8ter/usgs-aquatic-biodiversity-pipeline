
# ============================================================
# STRINGENCY WORKFLOW CONFIGURATION
# ============================================================

# ============================================================
# EXPERIMENT CONFIGURATION
# ============================================================

if not EXPERIMENTS_FILE.exists():
    raise FileNotFoundError(
        f"Stringency experiment configuration not found: "
        f"{EXPERIMENTS_FILE}"
    )

with EXPERIMENTS_FILE.open("r", encoding="utf-8") as handle:
    STRINGENCY_EXPERIMENTS = yaml.safe_load(handle)

if not isinstance(STRINGENCY_EXPERIMENTS, dict):
    raise ValueError(
        "stringency_experiments.yml must contain a YAML mapping."
    )

STRINGENCY_SCHEMA_VERSION = STRINGENCY_EXPERIMENTS.get(
    "schema_version"
)

if STRINGENCY_SCHEMA_VERSION != 1:
    raise ValueError(
        "Expected stringency_experiments.yml schema_version 1. "
        f"Found: {STRINGENCY_SCHEMA_VERSION}"
    )

if STRINGENCY_EXPERIMENTS.get("design_type") != "stringency":
    raise ValueError(
        "Stringency experiment configuration must specify "
        "design_type: stringency."
    )

STRINGENCY_BASELINE_ID = STRINGENCY_EXPERIMENTS.get(
    "baseline_id",
    "medium",
)

STRINGENCY_FIXED = STRINGENCY_EXPERIMENTS.get(
    "fixed",
    {},
)

if not isinstance(STRINGENCY_FIXED, dict):
    raise ValueError(
        "Stringency fixed configuration must be a YAML mapping."
    )

STRINGENCY_PROFILES = STRINGENCY_EXPERIMENTS.get(
    "profiles",
    [],
)

if not isinstance(STRINGENCY_PROFILES, list):
    raise ValueError(
        "Stringency profiles must be a YAML list."
    )


# ============================================================
# EXPERIMENT REGISTRY
# ============================================================

STRINGENCY_REGISTRY_DIR = (
    STRINGENCY_RESULTS_ROOT
    / "experiments"
)

STRINGENCY_REGISTRY_TSV = (
    STRINGENCY_REGISTRY_DIR
    / "registry.tsv"
)

STRINGENCY_REGISTRY_JSON = (
    STRINGENCY_REGISTRY_DIR
    / "registry.json"
)

STRINGENCY_REGISTRY_REPORT = (
    STRINGENCY_REGISTRY_DIR
    / "registry_validation.txt"
)

STRINGENCY_REGISTRY_TARGETS = [
    str(STRINGENCY_REGISTRY_TSV),
    str(STRINGENCY_REGISTRY_JSON),
    str(STRINGENCY_REGISTRY_REPORT),
]


# ============================================================
# PROFILE CONFIGURATION REGISTRIES
# ============================================================

STRINGENCY_EXPECTED_PROFILE_IDS = [
    "permissive",
    "medium",
    "strict",
]

STRINGENCY_PROFILE_CONFIGS = {}

for profile in STRINGENCY_PROFILES:

    if not isinstance(profile, dict):
        raise ValueError(
            f"Invalid stringency profile record: {profile}"
        )

    if "experiment_id" not in profile:
        raise ValueError(
            "Stringency profile is missing experiment_id."
        )

    profile_id = str(profile["experiment_id"]).strip()

    if not profile_id:
        raise ValueError(
            "Stringency profile contains an empty experiment ID."
        )

    if profile_id in STRINGENCY_PROFILE_CONFIGS:
        raise ValueError(
            f"Duplicate stringency profile ID: {profile_id}"
        )

    STRINGENCY_PROFILE_CONFIGS[profile_id] = {
        "experiment_id": profile_id,
        "dada2": profile.get("dada2", {}),
        "filtering": profile.get("filtering", {}),
        "taxonomy": profile.get("taxonomy", {}),
    }


STRINGENCY_IDS = list(STRINGENCY_PROFILE_CONFIGS)

if set(STRINGENCY_IDS) != set(STRINGENCY_EXPECTED_PROFILE_IDS):
    raise ValueError(
        "Stringency configuration must contain exactly these "
        "three profiles: permissive, medium, strict. "
        f"Found: {STRINGENCY_IDS}"
    )

if STRINGENCY_BASELINE_ID not in STRINGENCY_PROFILE_CONFIGS:
    raise ValueError(
        f"Stringency baseline profile '{STRINGENCY_BASELINE_ID}' "
        "is not defined."
    )

STRINGENCY_BASELINE = STRINGENCY_PROFILE_CONFIGS[
    STRINGENCY_BASELINE_ID
]


# ============================================================
# STAGE-SPECIFIC CONFIGURATION REGISTRIES
# ============================================================

STRINGENCY_DADA2_CONFIGS = {
    profile_id: profile["dada2"]
    for profile_id, profile
    in STRINGENCY_PROFILE_CONFIGS.items()
}

STRINGENCY_FILTERING_CONFIGS = {
    profile_id: profile["filtering"]
    for profile_id, profile
    in STRINGENCY_PROFILE_CONFIGS.items()
}

STRINGENCY_TAXONOMY_CONFIGS = {
    profile_id: profile["taxonomy"]
    for profile_id, profile
    in STRINGENCY_PROFILE_CONFIGS.items()
}

STRINGENCY_DADA2_IDS = list(STRINGENCY_DADA2_CONFIGS)

STRINGENCY_FILTERING_IDS = list(
    STRINGENCY_FILTERING_CONFIGS
)

STRINGENCY_TAXONOMY_IDS = list(
    STRINGENCY_TAXONOMY_CONFIGS
)


# ============================================================
# FIXED BLAST RETRIEVAL CONFIGURATION
# ============================================================

STRINGENCY_BLAST_RETRIEVAL_CONFIG = STRINGENCY_FIXED.get(
    "blast_retrieval",
    {},
)

if not isinstance(STRINGENCY_BLAST_RETRIEVAL_CONFIG, dict):
    raise ValueError(
        "fixed.blast_retrieval must be a YAML mapping."
    )

if "max_target_seqs" not in STRINGENCY_BLAST_RETRIEVAL_CONFIG:
    raise ValueError(
        "Stringency configuration is missing fixed "
        "BLAST max_target_seqs."
    )

STRINGENCY_BLAST_MAX_TARGET_SEQS = (
    STRINGENCY_BLAST_RETRIEVAL_CONFIG["max_target_seqs"]
)


# ============================================================
# INPUT VALIDATION
# ============================================================

def validate_stringency_numeric(
    stage_name,
    profile_id,
    settings,
    required_parameters,
):
    """Validate required numeric parameters in a profile."""

    if not isinstance(settings, dict):
        raise ValueError(
            f"{stage_name} configuration for profile "
            f"'{profile_id}' must be a YAML mapping."
        )

    for parameter in required_parameters:

        if parameter not in settings:
            raise ValueError(
                f"{stage_name} profile '{profile_id}' "
                f"is missing parameter: {parameter}"
            )

        value = settings[parameter]

        if (
            not isinstance(value, (int, float))
            or isinstance(value, bool)
        ):
            raise ValueError(
                f"Invalid {stage_name} parameter '{parameter}' "
                f"in profile '{profile_id}': {value}. "
                "All profile parameters must be finalized "
                "numeric values before running stringency mode."
            )


# ------------------------------------------------------------
# DADA2 CONFIGURATION VALIDATION
# ------------------------------------------------------------

STRINGENCY_REQUIRED_DADA2 = [
    "max_ee_f",
    "max_ee_r",
    "trunc_q",
]

for profile_id, settings in STRINGENCY_DADA2_CONFIGS.items():

    validate_stringency_numeric(
        stage_name="DADA2",
        profile_id=profile_id,
        settings=settings,
        required_parameters=STRINGENCY_REQUIRED_DADA2,
    )

    for parameter in STRINGENCY_REQUIRED_DADA2:

        if settings[parameter] < 0:
            raise ValueError(
                f"Invalid DADA2 parameter '{parameter}' "
                f"in profile '{profile_id}': "
                f"{settings[parameter]}"
            )


# ------------------------------------------------------------
# ASV FILTERING CONFIGURATION VALIDATION
# ------------------------------------------------------------

STRINGENCY_REQUIRED_FILTERING = [
    "min_reads",
    "min_samples",
    "sample_min_reads",
    "ntc_multiplier",
]

for profile_id, settings in STRINGENCY_FILTERING_CONFIGS.items():

    validate_stringency_numeric(
        stage_name="ASV filtering",
        profile_id=profile_id,
        settings=settings,
        required_parameters=STRINGENCY_REQUIRED_FILTERING,
    )

    for parameter in STRINGENCY_REQUIRED_FILTERING:

        value = settings[parameter]

        if (
            not isinstance(value, int)
            or isinstance(value, bool)
            or value < 1
        ):
            raise ValueError(
                f"Invalid filtering parameter '{parameter}' "
                f"in profile '{profile_id}': {value}. "
                "Expected a positive integer."
            )


# ------------------------------------------------------------
# TAXONOMY CONFIGURATION VALIDATION
# ------------------------------------------------------------

STRINGENCY_REQUIRED_TAXONOMY = [
    "min_identity",
    "min_query_coverage",
    "max_evalue",
]

for profile_id, settings in STRINGENCY_TAXONOMY_CONFIGS.items():

    validate_stringency_numeric(
        stage_name="taxonomy",
        profile_id=profile_id,
        settings=settings,
        required_parameters=STRINGENCY_REQUIRED_TAXONOMY,
    )

    for parameter in [
        "min_identity",
        "min_query_coverage",
    ]:

        value = settings[parameter]

        if not 0 <= value <= 100:
            raise ValueError(
                f"Invalid taxonomy parameter '{parameter}' "
                f"in profile '{profile_id}': {value}. "
                "Expected a value between 0 and 100."
            )

    if settings["max_evalue"] <= 0:
        raise ValueError(
            f"Invalid max_evalue in taxonomy profile "
            f"'{profile_id}': {settings['max_evalue']}"
        )


# ------------------------------------------------------------
# BLAST RETRIEVAL CONFIGURATION VALIDATION
# ------------------------------------------------------------

if (
    not isinstance(STRINGENCY_BLAST_MAX_TARGET_SEQS, int)
    or isinstance(STRINGENCY_BLAST_MAX_TARGET_SEQS, bool)
    or STRINGENCY_BLAST_MAX_TARGET_SEQS < 1
):
    raise ValueError(
        "Invalid stringency BLAST max_target_seqs: "
        f"{STRINGENCY_BLAST_MAX_TARGET_SEQS}"
    )


# ------------------------------------------------------------
# EXPERIMENT IDENTIFIER VALIDATION
# ------------------------------------------------------------

if len(STRINGENCY_IDS) != len(set(STRINGENCY_IDS)):
    raise ValueError(
        "Duplicate stringency profile identifiers detected."
    )

if len(STRINGENCY_DADA2_IDS) != len(set(STRINGENCY_DADA2_IDS)):
    raise ValueError(
        "Duplicate stringency DADA2 identifiers detected."
    )

if len(STRINGENCY_FILTERING_IDS) != len(
    set(STRINGENCY_FILTERING_IDS)
):
    raise ValueError(
        "Duplicate stringency filtering identifiers detected."
    )

if len(STRINGENCY_TAXONOMY_IDS) != len(
    set(STRINGENCY_TAXONOMY_IDS)
):
    raise ValueError(
        "Duplicate stringency taxonomy identifiers detected."
    )


# ============================================================
# EXPERIMENTAL DESIGN
# ============================================================

# Each marker is processed independently under each complete
# stringency profile.

STRINGENCY_RUNS = [
    {
        "marker": marker,
        "profile_id": profile_id,
    }
    for marker in MARKERS
    for profile_id in STRINGENCY_IDS
]


# Stage-specific run definitions.

STRINGENCY_DADA2_RUNS = [
    {
        "marker": marker,
        "dada2_id": profile_id,
    }
    for marker in MARKERS
    for profile_id in STRINGENCY_DADA2_IDS
]


STRINGENCY_FILTERING_RUNS = [
    {
        "marker": marker,
        "filtering_id": profile_id,
    }
    for marker in MARKERS
    for profile_id in STRINGENCY_FILTERING_IDS
]


STRINGENCY_TAXONOMY_RUNS = [
    {
        "marker": marker,
        "taxonomy_id": profile_id,
    }
    for marker in MARKERS
    for profile_id in STRINGENCY_TAXONOMY_IDS
]


STRINGENCY_BLAST_RUNS = [
    {
        "marker": marker,
        "max_target_seqs": STRINGENCY_BLAST_MAX_TARGET_SEQS,
    }
    for marker in MARKERS
]


# ============================================================
# STRINGENCY REGISTRY GENERATION
# ============================================================

rule generate_stringency_registry:
    output:
        tsv=str(STRINGENCY_REGISTRY_TSV),
        json=str(STRINGENCY_REGISTRY_JSON),
        report=str(STRINGENCY_REGISTRY_REPORT)

    params:
        outdir=str(STRINGENCY_REGISTRY_DIR)

    run:
        import csv
        import json

        registry_dir = Path(params.outdir)
        registry_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        rows = []

        for marker in MARKERS:

            for profile_id in STRINGENCY_IDS:

                profile = STRINGENCY_PROFILE_CONFIGS[
                    profile_id
                ]

                dada2 = profile["dada2"]
                filtering = profile["filtering"]
                taxonomy = profile["taxonomy"]

                rows.append({
                    "marker": marker,
                    "profile_id": profile_id,
                    "baseline_id": STRINGENCY_BASELINE_ID,
                    "experiment_type": (
                        "baseline"
                        if profile_id == STRINGENCY_BASELINE_ID
                        else "stringency"
                    ),
                    "max_ee_f": dada2["max_ee_f"],
                    "max_ee_r": dada2["max_ee_r"],
                    "trunc_q": dada2["trunc_q"],
                    "min_reads": filtering["min_reads"],
                    "min_samples": filtering["min_samples"],
                    "sample_min_reads": filtering[
                        "sample_min_reads"
                    ],
                    "ntc_multiplier": filtering[
                        "ntc_multiplier"
                    ],
                    "min_identity": taxonomy["min_identity"],
                    "min_query_coverage": taxonomy[
                        "min_query_coverage"
                    ],
                    "max_evalue": taxonomy["max_evalue"],
                    "max_target_seqs": (
                        STRINGENCY_BLAST_MAX_TARGET_SEQS
                    ),
                })

        fieldnames = list(rows[0].keys())

        with Path(output.tsv).open(
            "w",
            encoding="utf-8",
            newline="",
        ) as handle:

            writer = csv.DictWriter(
                handle,
                fieldnames=fieldnames,
                delimiter="\t",
            )

            writer.writeheader()
            writer.writerows(rows)

        registry_json = {
            "schema_version": STRINGENCY_SCHEMA_VERSION,
            "design_type": "stringency",
            "baseline_id": STRINGENCY_BASELINE_ID,
            "fixed": STRINGENCY_FIXED,
            "profiles": STRINGENCY_PROFILE_CONFIGS,
            "registry": rows,
        }

        with Path(output.json).open(
            "w",
            encoding="utf-8",
        ) as handle:

            json.dump(
                registry_json,
                handle,
                indent=2,
            )

        report_lines = [
            "STRINGENCY EXPERIMENT REGISTRY VALIDATION",
            "=========================================",
            "",
            f"Schema version: {STRINGENCY_SCHEMA_VERSION}",
            f"Baseline profile: {STRINGENCY_BASELINE_ID}",
            f"Profiles: {', '.join(STRINGENCY_IDS)}",
            f"Markers: {', '.join(MARKERS)}",
            f"Total marker/profile combinations: {len(rows)}",
            "",
            "Fixed BLAST retrieval configuration:",
            (
                "  max_target_seqs: "
                f"{STRINGENCY_BLAST_MAX_TARGET_SEQS}"
            ),
            "",
            "Profile validation: PASSED",
            "Registry generation: PASSED",
        ]

        with Path(output.report).open(
            "w",
            encoding="utf-8",
        ) as handle:

            handle.write("\n".join(report_lines) + "\n")
