
# ============================================================
# BLAST ASV REPRESENTATIVE SEQUENCES
#
# BLAST is the candidate-alignment retrieval stage.
#
# Taxonomic thresholds (identity, query coverage, and E-value)
# are applied downstream by the taxonomy assignment workflow.
#
# Two branches are generated:
#
# 1. Phase 1 filtered ASVs:
#    marker × DADA2 configuration × filtering experiment
#
# 2. Unfiltered baseline ASVs:
#    marker × baseline DADA2 configuration
#
# The unfiltered branch provides the pre-Phase-1-filtering
# taxonomy reference used by downstream evaluation.
#
# FILTERED INPUT:
#   results/filtering/{marker}/{dada2_id}/{filtering_id}/
#       filtered/rep-seqs.fasta
#
# UNFILTERED INPUT:
#   results/exports/dada2/{marker}/{BASELINE_ID}/
#       rep-seqs/dna-sequences.fasta
#
# FILTERED OUTPUT:
#   results/blast/{marker}/{dada2_id}/{filtering_id}/
#       blast_results.tsv
#
# UNFILTERED OUTPUT:
#   results/blast/{marker}/{BASELINE_ID}/unfiltered/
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
        "main Snakefile before including blast_asvs.smk."
    )

BLAST_CONFIG = config.get("blast", {})

BLAST_THREADS = int(
    BLAST_CONFIG.get(
        "threads",
        config.get("threads", 4)
    )
)

# Candidate retrieval threshold.
#
# This should be more permissive than the largest E-value
# threshold evaluated downstream during taxonomy assignment.
BLAST_EVALUE = str(
    BLAST_CONFIG.get("evalue", "10")
)

# Retain enough candidate matches for downstream taxonomy
# evaluation and potential lowest-common-ancestor assignment.
BLAST_MAX_TARGETS = int(
    BLAST_CONFIG.get("max_target_seqs", 500)
)

# ------------------------------------------------------------
# BLAST retrieval-depth experiment registry
# ------------------------------------------------------------

if "BLAST_RETRIEVAL_CONFIGS" not in globals():
    raise ValueError(
        "BLAST_RETRIEVAL_CONFIGS must be defined in the "
        "main Snakefile before including blast_asvs.smk."
    )

if "BLAST_RETRIEVAL_SENSITIVITY_IDS" not in globals():
    raise ValueError(
        "BLAST_RETRIEVAL_SENSITIVITY_IDS must be defined in "
        "the main Snakefile before including blast_asvs.smk."
    )

BLAST_RETRIEVAL_BASELINE = BLAST_RETRIEVAL_CONFIGS.get(
    BASELINE_ID,
    {}
)

if not BLAST_RETRIEVAL_BASELINE:
    raise ValueError(
        "Missing baseline BLAST retrieval configuration."
    )

if BLAST_RETRIEVAL_BASELINE["max_target_seqs"] != BLAST_MAX_TARGETS:
    raise ValueError(
        "Mismatch between config.yml blast.max_target_seqs "
        "and experiments.yml baseline.blast_retrieval.max_target_seqs: "
        f"{BLAST_MAX_TARGETS} != "
        f"{BLAST_RETRIEVAL_BASELINE['max_target_seqs']}"
    )

BLAST_TASK = BLAST_CONFIG.get("task", "blastn")

BLAST_OUTFMT = (
    "6 qseqid sseqid pident length mismatch gapopen "
    "qstart qend sstart send evalue bitscore "
    "qlen slen qcovs stitle"
)


# ------------------------------------------------------------
# Marker-specific BLAST database prefixes
# ------------------------------------------------------------

def build_blast_databases():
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
            database_path = BASE_DIR / database_path

        databases[marker] = str(database_path.resolve())

    return databases


BLAST_DATABASES = build_blast_databases()
# ------------------------------------------------------------
# Baseline DADA2 configuration
# ------------------------------------------------------------

if "BASELINE_ID" not in globals():
    raise ValueError(
        "BASELINE_ID must be defined in the main Snakefile "
        "before including blast_asvs.smk."
    )

if "DADA2_IDS" not in globals():
    raise ValueError(
        "DADA2_IDS must be defined in the main Snakefile "
        "before including blast_asvs.smk."
    )

if BASELINE_ID not in DADA2_IDS:
    raise ValueError(
        f"Baseline DADA2 configuration {BASELINE_ID!r} "
        "is not registered in DADA2_IDS."
    )


# ============================================================
# PATH FUNCTIONS
# ============================================================

def filtering_rep_seqs(wildcards):
    """
    Return the Phase 1 filtered representative-sequence FASTA.
    """

    return str(
        RESULTS_ROOT
        / "filtering"
        / wildcards.marker
        / wildcards.dada2_id
        / wildcards.filtering_id
        / "filtered"
        / "rep-seqs.fasta"
    )

def blast_results_path(marker, dada2_id, filtering_id):
    """
    Return the BLAST output path for a Phase 1 filtering run.
    """

    return str(
        RESULTS_ROOT
        / "blast"
        / marker
        / dada2_id
        / filtering_id
        / "blast_results.tsv"
    )

def baseline_unfiltered_rep_seqs(marker, dada2_id):
    """
    Return representative sequences for a specified DADA2
    configuration before any Phase 1 ASV filtering.
    """

    return str(
        RESULTS_ROOT
        / "exports"
        / "dada2"
        / marker
        / dada2_id
        / "rep-seqs"
        / "dna-sequences.fasta"
    )


def blast_unfiltered_baseline_results_path(marker, dada2_id):
    """
    Return the baseline-retrieval BLAST output path for a
    specified marker and DADA2 configuration.
    """

    return str(
        RESULTS_ROOT
        / "blast"
        / marker
        / dada2_id
        / "unfiltered"
        / "blast_results.tsv"
    )

def blast_unfiltered_retrieval_results_path(
    marker,
    retrieval_id,
):
    """
    Return the BLAST output path for an unfiltered baseline
    retrieval-depth sensitivity experiment.
    """

    return str(
        RESULTS_ROOT
        / "blast"
        / marker
        / BASELINE_ID
        / "unfiltered"
        / retrieval_id
        / "blast_results.tsv"
    )
    
# ============================================================
# BLAST TARGETS
# ============================================================

# ------------------------------------------------------------
# Phase 1 filtered ASVs
# ------------------------------------------------------------

BLAST_FILTERED_TARGETS = [
    blast_results_path(
        marker,
        dada2_id,
        filtering_id,
    )
    for marker in MARKERS
    for dada2_id in DADA2_IDS
    for filtering_id in FILTERING_IDS
]


# ------------------------------------------------------------
# Unfiltered baseline ASVs
# ------------------------------------------------------------

BLAST_UNFILTERED_BASELINE_TARGETS = [
    blast_unfiltered_baseline_results_path(
        marker,
        dada2_id,
    )
    for marker in MARKERS
    for dada2_id in DADA2_IDS
]


# ------------------------------------------------------------
# Unfiltered retrieval-depth sensitivity
# ------------------------------------------------------------

BLAST_RETRIEVAL_TARGETS = [
    blast_unfiltered_retrieval_results_path(
        marker,
        retrieval_id,
    )
    for marker in MARKERS
    for retrieval_id in BLAST_RETRIEVAL_SENSITIVITY_IDS
]


# ------------------------------------------------------------
# Aggregate BLAST targets
# ------------------------------------------------------------

BLAST_TARGETS = [
    *BLAST_FILTERED_TARGETS,
    *BLAST_UNFILTERED_BASELINE_TARGETS,
    *BLAST_RETRIEVAL_TARGETS,
]    
    
# ============================================================
# VALIDATE CONFIGURATION
# ============================================================

if not MARKERS:
    raise ValueError(
        "No markers are registered in config['markers']."
    )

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

for marker in MARKERS:

    database = BLAST_DATABASES[marker]

    if not database:
        raise ValueError(
            f"Empty BLAST database path for marker: {marker}"
        )

if BLAST_MAX_TARGETS < 1:
    raise ValueError(
        "blast.max_target_seqs must be at least 1."
    )
if not BLAST_RETRIEVAL_SENSITIVITY_IDS:
    raise ValueError(
        "No BLAST retrieval-depth sensitivity experiments "
        "are registered."
    )

for retrieval_id in BLAST_RETRIEVAL_SENSITIVITY_IDS:

    if retrieval_id not in BLAST_RETRIEVAL_CONFIGS:
        raise ValueError(
            f"Unregistered BLAST retrieval experiment: "
            f"{retrieval_id}"
        )

    max_targets = BLAST_RETRIEVAL_CONFIGS[
        retrieval_id
    ].get("max_target_seqs")

    if (
        not isinstance(max_targets, int)
        or isinstance(max_targets, bool)
        or max_targets < 1
    ):
        raise ValueError(
            f"Invalid max_target_seqs for BLAST retrieval "
            f"experiment '{retrieval_id}': {max_targets}"
        )
if not BLAST_EVALUE:
    raise ValueError(
        "blast.evalue cannot be empty."
    )

if BLAST_THREADS < 1:
    raise ValueError(
        "blast.threads must be at least 1."
    )

if not BLAST_TASK:
    raise ValueError(
        "blast.task cannot be empty."
    )


# ============================================================
# BLAST PHASE 1 FILTERED REPRESENTATIVE SEQUENCES
# ============================================================

rule blast_asvs:
    input:
        fasta=filtering_rep_seqs

    output:
        results=blast_results_path(
            "{marker}",
            "{dada2_id}",
            "{filtering_id}"
        )

    params:
        database=lambda wc: MARKER_CONFIG[wc.marker]["ref_db"],
        evalue=BLAST_EVALUE,
        max_targets=BLAST_MAX_TARGETS,
        task=BLAST_TASK,
        outfmt=BLAST_OUTFMT

    threads:
        BLAST_THREADS

    log:
        str(
            LOGS_ROOT
            / "blast"
            / "{marker}"
            / "{dada2_id}"
            / "{filtering_id}"
            / "blastn.log"
        )

    message:
        (
            "BLASTing filtered {wildcards.marker} ASVs "
            "({wildcards.dada2_id} / "
            "{wildcards.filtering_id})"
        )

    wildcard_constraints:
        marker="|".join(
            re.escape(x)
            for x in MARKERS
        )

    shell:
        r"""
        set -euo pipefail

        tmp_output={output.results:q}.tmp

        trap 'rm -f "$tmp_output"' EXIT

        echo "Branch: Phase 1 filtered" > {log:q}
        echo "Marker: {wildcards.marker}" >> {log:q}
        echo "DADA2 configuration: {wildcards.dada2_id}" >> {log:q}
        echo "Filtering experiment: {wildcards.filtering_id}" >> {log:q}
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
# BLAST UNFILTERED BASELINE REPRESENTATIVE SEQUENCES
#
# Searches the representative sequences from each DADA2
# configuration before Phase 1 ASV filtering.
#
# Uses baseline BLAST retrieval settings (500 targets).
#
# Runs once per:
#   marker × DADA2 configuration
# ============================================================

rule blast_unfiltered_baseline_asvs:
    input:
        fasta=lambda wc: baseline_unfiltered_rep_seqs(
            wc.marker,
            wc.dada2_id
        )

    output:
        results=(
            str(RESULTS_ROOT)
            + "/blast/{marker}/{dada2_id}/unfiltered/"
            + "blast_results.tsv"
        )

    params:
        database=lambda wc: MARKER_CONFIG[wc.marker]["ref_db"],
        evalue=BLAST_EVALUE,
        max_targets=BLAST_MAX_TARGETS,
        task=BLAST_TASK,
        outfmt=BLAST_OUTFMT

    threads:
        BLAST_THREADS

    log:
        str(
            LOGS_ROOT
            / "blast"
            / "{marker}"
            / "{dada2_id}"
            / "unfiltered"
            / "blastn.log"
        )

    message:
        (
            "BLASTing unfiltered {wildcards.marker} ASVs "
            "({wildcards.dada2_id}; baseline retrieval)"
        )

    wildcard_constraints:
        marker="|".join(
            re.escape(x)
            for x in MARKERS
        ),

        dada2_id="|".join(
            re.escape(x)
            for x in DADA2_IDS
        )

    shell:
        r"""
        set -euo pipefail

        tmp_output={output.results:q}.tmp

        trap 'rm -f "$tmp_output"' EXIT

        mkdir -p "$(dirname {output.results:q})"
        mkdir -p "$(dirname {log:q})"

        echo "Branch: Unfiltered baseline retrieval" > {log:q}
        echo "Marker: {wildcards.marker}" >> {log:q}
        echo "DADA2 configuration: {wildcards.dada2_id}" >> {log:q}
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
# BLAST UNFILTERED BASELINE RETRIEVAL-DEPTH SENSITIVITY
#
# This branch searches the same baseline DADA2 representative
# sequences used by blast_unfiltered_baseline_asvs.
#
# It varies only max_target_seqs.
#
# Runs once per:
#   marker × BLAST retrieval-depth sensitivity experiment
#
# The baseline retrieval output (500 targets) is generated by
# blast_unfiltered_baseline_asvs and is not repeated here.
# ============================================================

rule blast_unfiltered_retrieval_asvs:
    input:
        fasta=lambda wc: baseline_unfiltered_rep_seqs(
            wc.marker,
            BASELINE_ID
        )

    output:
        results=str(
            RESULTS_ROOT
            / "blast"
            / "{marker}"
            / BASELINE_ID
            / "unfiltered"
            / "{retrieval_id}"
            / "blast_results.tsv"
        )

    params:
        database=lambda wc: MARKER_CONFIG[wc.marker]["ref_db"],
        evalue=BLAST_EVALUE,
        max_targets=lambda wc: (
            BLAST_RETRIEVAL_CONFIGS[
                wc.retrieval_id
            ]["max_target_seqs"]
        ),
        task=BLAST_TASK,
        outfmt=BLAST_OUTFMT,
        dada2_id=BASELINE_ID

    threads:
        BLAST_THREADS

    log:
        str(
            LOGS_ROOT
            / "blast"
            / "{marker}"
            / BASELINE_ID
            / "unfiltered"
            / "{retrieval_id}"
            / "blastn.log"
        )

    message:
        (
            "BLASTing unfiltered baseline "
            "{wildcards.marker} ASVs "
            "({wildcards.retrieval_id})"
        )

    wildcard_constraints:
        marker="|".join(
            re.escape(x)
            for x in MARKERS
        ),
        retrieval_id="|".join(
            re.escape(x)
            for x in BLAST_RETRIEVAL_SENSITIVITY_IDS
        )

    shell:
        r"""
        set -euo pipefail

        tmp_output={output.results:q}.tmp

        trap 'rm -f "$tmp_output"' EXIT

        echo "Branch: Unfiltered baseline retrieval-depth sensitivity" > {log:q}
        echo "Marker: {wildcards.marker}" >> {log:q}
        echo "DADA2 configuration: {params.dada2_id}" >> {log:q}
        echo "Filtering: none" >> {log:q}
        echo "Retrieval experiment: {wildcards.retrieval_id}" >> {log:q}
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
            echo "ERROR: Unfiltered baseline representative-sequence FASTA is missing or empty." >> {log:q}
            exit 1
        fi

        query_count=$(grep -c '^>' {input.fasta:q} || true)

        if [[ "$query_count" -eq 0 ]]; then
            echo "ERROR: No FASTA sequences found in unfiltered baseline input." >> {log:q}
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
# REPORT BRANCH DESIGN
# ============================================================

print(
    "BLAST markers:",
    len(MARKERS)
)

print(
    "BLAST filtered branch: "
    "marker × DADA2 configuration × filtering experiment"
)

print(
    "BLAST unfiltered baseline branch: "
    f"{len(MARKERS) * len(DADA2_IDS)} runs"
)

print(
    "BLAST unfiltered retrieval-depth sensitivity branch: "
    f"{len(MARKERS) * len(BLAST_RETRIEVAL_SENSITIVITY_IDS)} runs"
)

print(
    "BLAST retrieval-depth experiments:",
    {
        retrieval_id: BLAST_RETRIEVAL_CONFIGS[
            retrieval_id
        ]["max_target_seqs"]
        for retrieval_id in BLAST_RETRIEVAL_SENSITIVITY_IDS
    }
)

print(
    "BLAST baseline DADA2 configuration:",
    BASELINE_ID
)

print(
    "BLAST retrieval settings:",
    {
        "evalue": BLAST_EVALUE,
        "max_target_seqs": BLAST_MAX_TARGETS,
        "task": BLAST_TASK,
        "threads": BLAST_THREADS,
    }
)
