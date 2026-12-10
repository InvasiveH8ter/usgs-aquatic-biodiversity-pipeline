
# ============================================================
# STRINGENCY BLAST ASV REPRESENTATIVE SEQUENCES
#
# BLAST is the candidate-alignment retrieval stage.
#
# Taxonomic thresholds (identity, query coverage, and E-value)
# are applied downstream by the taxonomy assignment workflow.
#
# Two branches are generated:
#
# 1. Filtered stringency ASVs:
#    marker × stringency profile
#
# 2. Unfiltered stringency ASVs:
#    marker × stringency profile
#
# Both branches use the same fixed BLAST retrieval settings.
#
# FILTERED INPUT:
#   results/stringency/filtering/{marker}/{profile_id}/
#       filtered/rep-seqs.fasta
#
# UNFILTERED INPUT:
#   results/stringency/exports/dada2/{marker}/{profile_id}/
#       rep-seqs/dna-sequences.fasta
#
# FILTERED OUTPUT:
#   results/stringency/blast/{marker}/{profile_id}/filtered/
#       blast_results.tsv
#
# UNFILTERED OUTPUT:
#   results/stringency/blast/{marker}/{profile_id}/unfiltered/
#       blast_results.tsv
# ============================================================

from pathlib import Path
import re


# ============================================================
# CONFIGURATION
# ============================================================

if "MARKER_CONFIG" not in globals() or "MARKERS" not in globals():
    raise ValueError(
        "MARKER_CONFIG and MARKERS must be defined in the "
        "main Snakefile before including stringency_blast_asvs.smk."
    )


BLAST_CONFIG = config.get("blast", {})

STRINGENCY_BLAST_THREADS = int(
    BLAST_CONFIG.get(
        "threads",
        config.get("threads", 4)
    )
)

# Candidate retrieval threshold.
# This should be more permissive than the largest E-value
# threshold applied downstream during taxonomy assignment.
STRINGENCY_BLAST_EVALUE = str(
    BLAST_CONFIG.get("evalue", "10")
)

STRINGENCY_BLAST_TASK = BLAST_CONFIG.get(
    "task",
    "blastn"
)

STRINGENCY_BLAST_OUTFMT = (
    "6 qseqid sseqid pident length mismatch gapopen "
    "qstart qend sstart send evalue bitscore "
    "qlen slen qcovs stitle"
)


# ============================================================
# VALIDATE STRINGENCY REGISTRY
# ============================================================

required_registry_names = [
    "STRINGENCY_DADA2_IDS",
    "STRINGENCY_FILTERING_IDS",
    "STRINGENCY_RUNS",
    "STRINGENCY_BLAST_MAX_TARGET_SEQS",
    "MARKERS",
]

missing_registry_names = [
    name
    for name in required_registry_names
    if name not in globals()
]

if missing_registry_names:
    raise ValueError(
        "Missing required stringency BLAST registry definitions: "
        + ", ".join(missing_registry_names)
    )


if not STRINGENCY_DADA2_IDS:
    raise ValueError(
        "No stringency DADA2 profiles are registered."
    )

if not STRINGENCY_FILTERING_IDS:
    raise ValueError(
        "No stringency filtering profiles are registered."
    )

if not MARKERS:
    raise ValueError(
        "No markers are registered in config['markers']."
    )


# Each stringency profile must use the same ID across
# DADA2 and filtering.
if set(STRINGENCY_DADA2_IDS) != set(STRINGENCY_FILTERING_IDS):
    raise ValueError(
        "Stringency DADA2 and filtering profile IDs differ. "
        f"DADA2-only IDs: "
        f"{sorted(set(STRINGENCY_DADA2_IDS) - set(STRINGENCY_FILTERING_IDS))}; "
        f"filtering-only IDs: "
        f"{sorted(set(STRINGENCY_FILTERING_IDS) - set(STRINGENCY_DADA2_IDS))}"
    )


STRINGENCY_BLAST_MAX_TARGETS = STRINGENCY_BLAST_MAX_TARGET_SEQS

if (
    isinstance(STRINGENCY_BLAST_MAX_TARGETS, bool)
    or not isinstance(STRINGENCY_BLAST_MAX_TARGETS, int)
    or STRINGENCY_BLAST_MAX_TARGETS < 1
):
    raise ValueError(
        "STRINGENCY_BLAST_MAX_TARGET_SEQS must be a positive integer."
    )


if not STRINGENCY_BLAST_EVALUE:
    raise ValueError(
        "blast.evalue cannot be empty."
    )

if STRINGENCY_BLAST_THREADS < 1:
    raise ValueError(
        "blast.threads must be at least 1."
    )

if not STRINGENCY_BLAST_TASK:
    raise ValueError(
        "blast.task cannot be empty."
    )


# ============================================================
# MARKER-SPECIFIC BLAST DATABASE PREFIXES
# ============================================================

def build_stringency_blast_databases():
    """
    Build the marker-to-BLAST-database mapping from the
    centralized marker configuration.
    """

    databases = {}

    for marker in MARKERS:

        database = MARKER_CONFIG[marker].get("ref_db")

        if not database:
            raise ValueError(
                f"Missing BLAST database prefix for marker: {marker}"
            )

        database_path = Path(database)

        if not database_path.is_absolute():
            database_path = Path(BASE_DIR) / database_path

        databases[marker] = str(database_path.resolve())

    return databases


STRINGENCY_BLAST_DATABASES = build_stringency_blast_databases()


for marker in MARKERS:

    database = STRINGENCY_BLAST_DATABASES[marker]

    if not database:
        raise ValueError(
            f"Empty BLAST database path for marker: {marker}"
        )


# ============================================================
# VALIDATE STRINGENCY RUNS
# ============================================================

# STRINGENCY_RUNS is supplied by stringency_workflow.smk:
#
#   {
#       "marker": marker,
#       "profile_id": profile_id,
#   }
#
# Both filtered and unfiltered BLAST branches are generated
# for every registered marker/profile combination.

STRINGENCY_BLAST_VALID_RUNS = set()

for run in STRINGENCY_RUNS:

    if not isinstance(run, dict):
        raise ValueError(
            f"Invalid stringency run record: {run}"
        )

    required_fields = {
        "marker",
        "profile_id",
    }

    missing_fields = required_fields - set(run)

    if missing_fields:
        raise ValueError(
            "Stringency BLAST run is missing required fields: "
            f"{sorted(missing_fields)}"
        )

    marker = run["marker"]
    profile_id = run["profile_id"]

    if marker not in MARKERS:
        raise ValueError(
            f"Unknown marker in stringency BLAST run: {marker}"
        )

    if profile_id not in STRINGENCY_DADA2_IDS:
        raise ValueError(
            f"Unknown stringency profile in BLAST run: {profile_id}"
        )

    combination = (
        marker,
        profile_id,
    )

    if combination in STRINGENCY_BLAST_VALID_RUNS:
        raise ValueError(
            "Duplicate stringency BLAST run detected: "
            f"{combination}"
        )

    STRINGENCY_BLAST_VALID_RUNS.add(combination)


EXPECTED_STRINGENCY_BLAST_RUNS = (
    len(MARKERS)
    * len(STRINGENCY_DADA2_IDS)
)

if len(STRINGENCY_BLAST_VALID_RUNS) != EXPECTED_STRINGENCY_BLAST_RUNS:
    raise ValueError(
        "Incomplete marker × stringency profile BLAST design. "
        f"Expected {EXPECTED_STRINGENCY_BLAST_RUNS} runs; "
        f"found {len(STRINGENCY_BLAST_VALID_RUNS)}."
    )


for marker in MARKERS:
    for profile_id in STRINGENCY_DADA2_IDS:

        combination = (
            marker,
            profile_id,
        )

        if combination not in STRINGENCY_BLAST_VALID_RUNS:
            raise ValueError(
                "Missing stringency BLAST run: "
                f"{marker} / {profile_id}"
            )


# ============================================================
# PATH ROOTS
# ============================================================

STRINGENCY_BLAST_RESULTS_ROOT = (
    Path(STRINGENCY_RESULTS_ROOT)
)

# LOGS_ROOT already resolves to logs/stringency in stringency mode.
STRINGENCY_BLAST_LOGS_ROOT = (
    Path(LOGS_ROOT) / "blast"
)


# ============================================================
# PATH FUNCTIONS
# ============================================================

def stringency_filtered_rep_seqs(wildcards):
    """
    Return the filtered representative-sequence FASTA
    generated by the matching stringency profile.
    """

    return str(
        STRINGENCY_BLAST_RESULTS_ROOT
        / "filtering"
        / wildcards.marker
        / wildcards.profile_id
        / "filtered"
        / "rep-seqs.fasta"
    )


def stringency_unfiltered_rep_seqs(wildcards):
    """
    Return the unfiltered representative-sequence FASTA
    generated by the matching stringency DADA2 profile.
    """

    return str(
        STRINGENCY_BLAST_RESULTS_ROOT
        / "exports"
        / "dada2"
        / wildcards.marker
        / wildcards.profile_id
        / "rep-seqs"
        / "dna-sequences.fasta"
    )


def stringency_blast_filtered_results_path(
    marker,
    profile_id,
):
    """
    Return the filtered stringency BLAST output path.
    """

    return str(
        STRINGENCY_BLAST_RESULTS_ROOT
        / "blast"
        / marker
        / profile_id
        / "filtered"
        / "blast_results.tsv"
    )


def stringency_blast_unfiltered_results_path(
    marker,
    profile_id,
):
    """
    Return the unfiltered stringency BLAST output path.
    """

    return str(
        STRINGENCY_BLAST_RESULTS_ROOT
        / "blast"
        / marker
        / profile_id
        / "unfiltered"
        / "blast_results.tsv"
    )


# ============================================================
# BLAST TARGETS
# ============================================================

STRINGENCY_BLAST_FILTERED_TARGETS = [
    stringency_blast_filtered_results_path(
        marker,
        profile_id,
    )
    for marker, profile_id in sorted(
        STRINGENCY_BLAST_VALID_RUNS
    )
]


STRINGENCY_BLAST_UNFILTERED_TARGETS = [
    stringency_blast_unfiltered_results_path(
        marker,
        profile_id,
    )
    for marker, profile_id in sorted(
        STRINGENCY_BLAST_VALID_RUNS
    )
]


STRINGENCY_BLAST_TARGETS = [
    *STRINGENCY_BLAST_FILTERED_TARGETS,
    *STRINGENCY_BLAST_UNFILTERED_TARGETS,
]


# ============================================================
# VALIDATE BLAST DATABASE CONFIGURATION
# ============================================================

missing_databases = [
    marker
    for marker in MARKERS
    if not MARKER_CONFIG[marker].get("ref_db")
]

if missing_databases:
    raise ValueError(
        "No BLAST database prefix configured in marker "
        "configuration for marker(s): "
        + ", ".join(missing_databases)
    )


# ============================================================
# BLAST FILTERED STRINGENCY REPRESENTATIVE SEQUENCES
# ============================================================

rule blast_stringency_filtered_asvs:
    input:
        fasta=stringency_filtered_rep_seqs

    output:
        results=(
            str(STRINGENCY_BLAST_RESULTS_ROOT)
            + "/blast/{marker}/{profile_id}/filtered/"
            + "blast_results.tsv"
        )

    params:
        database=lambda wc: STRINGENCY_BLAST_DATABASES[wc.marker],
        evalue=STRINGENCY_BLAST_EVALUE,
        max_targets=STRINGENCY_BLAST_MAX_TARGETS,
        task=STRINGENCY_BLAST_TASK,
        outfmt=STRINGENCY_BLAST_OUTFMT

    threads:
        STRINGENCY_BLAST_THREADS

    log:
        str(
            STRINGENCY_BLAST_LOGS_ROOT
            / "{marker}"
            / "{profile_id}"
            / "filtered"
            / "blastn.log"
        )

    message:
        (
            "BLASTing filtered stringency {wildcards.marker} ASVs "
            "({wildcards.profile_id})"
        )

    wildcard_constraints:
        marker="|".join(
            re.escape(x)
            for x in MARKERS
        ),

        profile_id="|".join(
            re.escape(x)
            for x in STRINGENCY_DADA2_IDS
        )

    shell:
        r"""
        set -euo pipefail

        tmp_output={output.results:q}.tmp

        trap 'rm -f "$tmp_output"' EXIT

        echo "Branch: Stringency filtered" > {log:q}
        echo "Marker: {wildcards.marker}" >> {log:q}
        echo "Stringency profile: {wildcards.profile_id}" >> {log:q}
        echo "BLAST database: {params.database:q}" >> {log:q}
        echo "Filtered query FASTA: {input.fasta:q}" >> {log:q}
        echo "E-value retrieval threshold: {params.evalue}" >> {log:q}
        echo "Maximum target sequences: {params.max_targets}" >> {log:q}
        echo "BLAST task: {params.task}" >> {log:q}
        echo "Threads: {threads}" >> {log:q}

        # ----------------------------------------------------
        # VALIDATE INPUT FASTA
        # ----------------------------------------------------

        if [[ ! -s {input.fasta:q} ]]; then
            echo "ERROR: Filtered representative-sequence FASTA is missing or empty." >> {log:q}
            exit 1
        fi

        query_count=$(grep -c '^>' {input.fasta:q} || true)

        if [[ "$query_count" -eq 0 ]]; then
            echo "ERROR: No FASTA sequences found in filtered input." >> {log:q}
            exit 1
        fi

        echo "Number of query sequences: $query_count" >> {log:q}

        # ----------------------------------------------------
        # BLAST SEARCH
        # ----------------------------------------------------

        blastn \
            -task {params.task:q} \
            -query {input.fasta:q} \
            -db {params.database:q} \
            -evalue {params.evalue:q} \
            -max_target_seqs {params.max_targets} \
            -num_threads {threads} \
            -outfmt {params.outfmt:q} \
            -out "$tmp_output" \
            >> {log:q} 2>&1

        # ----------------------------------------------------
        # FINALIZE OUTPUT
        # ----------------------------------------------------

        mv "$tmp_output" {output.results:q}

        echo "BLAST completed." >> {log:q}
        echo "Number of alignment rows:" >> {log:q}

        if [[ -s {output.results:q} ]]; then
            wc -l < {output.results:q} >> {log:q}
        else
            echo "0" >> {log:q}
        fi

        echo "Output: {output.results:q}" >> {log:q}
        """


# ============================================================
# BLAST UNFILTERED STRINGENCY REPRESENTATIVE SEQUENCES
#
# Searches the representative sequences from each stringency
# DADA2 profile before ASV filtering.
#
# Uses the same fixed retrieval settings as the filtered
# branch.
#
# Runs once per:
#   marker × stringency profile
# ============================================================

rule blast_stringency_unfiltered_asvs:
    input:
        fasta=stringency_unfiltered_rep_seqs

    output:
        results=(
            str(STRINGENCY_BLAST_RESULTS_ROOT)
            + "/blast/{marker}/{profile_id}/unfiltered/"
            + "blast_results.tsv"
        )

    params:
        database=lambda wc: STRINGENCY_BLAST_DATABASES[wc.marker],
        evalue=STRINGENCY_BLAST_EVALUE,
        max_targets=STRINGENCY_BLAST_MAX_TARGETS,
        task=STRINGENCY_BLAST_TASK,
        outfmt=STRINGENCY_BLAST_OUTFMT

    threads:
        STRINGENCY_BLAST_THREADS

    log:
        str(
            STRINGENCY_BLAST_LOGS_ROOT
            / "{marker}"
            / "{profile_id}"
            / "unfiltered"
            / "blastn.log"
        )

    message:
        (
            "BLASTing unfiltered stringency {wildcards.marker} ASVs "
            "({wildcards.profile_id})"
        )

    wildcard_constraints:
        marker="|".join(
            re.escape(x)
            for x in MARKERS
        ),

        profile_id="|".join(
            re.escape(x)
            for x in STRINGENCY_DADA2_IDS
        )

    shell:
        r"""
        set -euo pipefail

        tmp_output={output.results:q}.tmp

        trap 'rm -f "$tmp_output"' EXIT

        echo "Branch: Stringency unfiltered" > {log:q}
        echo "Marker: {wildcards.marker}" >> {log:q}
        echo "Stringency profile: {wildcards.profile_id}" >> {log:q}
        echo "Filtering: none" >> {log:q}
        echo "BLAST database: {params.database:q}" >> {log:q}
        echo "Unfiltered query FASTA: {input.fasta:q}" >> {log:q}
        echo "E-value retrieval threshold: {params.evalue}" >> {log:q}
        echo "Maximum target sequences: {params.max_targets}" >> {log:q}
        echo "BLAST task: {params.task}" >> {log:q}
        echo "Threads: {threads}" >> {log:q}

        # ----------------------------------------------------
        # VALIDATE INPUT FASTA
        # ----------------------------------------------------

        if [[ ! -s {input.fasta:q} ]]; then
            echo "ERROR: Unfiltered representative-sequence FASTA is missing or empty." >> {log:q}
            exit 1
        fi

        query_count=$(grep -c '^>' {input.fasta:q} || true)

        if [[ "$query_count" -eq 0 ]]; then
            echo "ERROR: No FASTA sequences found in unfiltered input." >> {log:q}
            exit 1
        fi

        echo "Number of query sequences: $query_count" >> {log:q}

        # ----------------------------------------------------
        # BLAST SEARCH
        # ----------------------------------------------------

        blastn \
            -task {params.task:q} \
            -query {input.fasta:q} \
            -db {params.database:q} \
            -evalue {params.evalue:q} \
            -max_target_seqs {params.max_targets} \
            -num_threads {threads} \
            -outfmt {params.outfmt:q} \
            -out "$tmp_output" \
            >> {log:q} 2>&1

        # ----------------------------------------------------
        # FINALIZE OUTPUT
        # ----------------------------------------------------

        mv "$tmp_output" {output.results:q}

        echo "BLAST completed." >> {log:q}
        echo "Number of alignment rows:" >> {log:q}

        if [[ -s {output.results:q} ]]; then
            wc -l < {output.results:q} >> {log:q}
        else
            echo "0" >> {log:q}
        fi

        echo "Output: {output.results:q}" >> {log:q}
        """


# ============================================================
# REPORT STRINGENCY BLAST DESIGN
# ============================================================

print(
    "Stringency BLAST markers:",
    len(MARKERS)
)

print(
    "Stringency BLAST filtered branch: "
    "marker × stringency profile"
)

print(
    "Stringency BLAST unfiltered branch: "
    "marker × stringency profile"
)

print(
    "Stringency BLAST runs per branch:",
    len(STRINGENCY_BLAST_VALID_RUNS)
)

print(
    "Total stringency BLAST runs:",
    len(STRINGENCY_BLAST_TARGETS)
)

print(
    "Stringency BLAST retrieval settings:",
    {
        "evalue": STRINGENCY_BLAST_EVALUE,
        "max_target_seqs": STRINGENCY_BLAST_MAX_TARGETS,
        "task": STRINGENCY_BLAST_TASK,
        "threads": STRINGENCY_BLAST_THREADS,
    }
)
