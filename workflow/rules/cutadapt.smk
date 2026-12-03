# ============================================================
# QIIME 2 IMPORT TARGETS
# ============================================================

IMPORT_TARGETS = [
    str(RESULTS_ROOT / "imported" / "demux.qza")
]

# ============================================================
# QIIME 2 IMPORT
# ============================================================

rule import_paired_end:
    input:
        manifest=f"{RESULTS_ROOT}/preparation/manifest.tsv"

    output:
        demux=f"{RESULTS_ROOT}/imported/demux.qza"

    log:
        f"{LOGS_ROOT}/import/import.log"

    shell:
        """

        {QIIME} tools import \
            --type 'SampleData[PairedEndSequencesWithQuality]' \
            --input-path {input.manifest} \
            --input-format PairedEndFastqManifestPhred33V2 \
            --output-path {output.demux} \
            > {log} 2>&1
        """


# ============================================================
# CUTADAPT TARGETS
# ============================================================

CUTADAPT_TARGETS = [
    str(RESULTS_ROOT / "cutadapt" / marker / "trimmed.qza")
    for marker in MARKERS
] + [
    str(RESULTS_ROOT / "cutadapt" / marker / "trimmed-summary.qzv")
    for marker in MARKERS
]

# ============================================================
# MARKER-SPECIFIC CUTADAPT
# ============================================================

rule cutadapt:
    input:
        demux=f"{RESULTS_ROOT}/imported/demux.qza"

    output:
        trimmed=f"{RESULTS_ROOT}/cutadapt/{{marker}}/trimmed.qza",
        summary=f"{RESULTS_ROOT}/cutadapt/{{marker}}/trimmed-summary.qzv"

    params:
        primer_f=lambda wc: MARKER_CONFIG[wc.marker]["primer_f"],

        primer_r=lambda wc: MARKER_CONFIG[wc.marker]["primer_r"],

        error_rate=lambda wc: MARKER_CONFIG[wc.marker]["cutadapt"]["error_rate"],

        overlap=lambda wc: MARKER_CONFIG[wc.marker]["cutadapt"]["overlap"],

        discard_flag=lambda wc: (
            "--p-discard-untrimmed"
            if MARKER_CONFIG[wc.marker]["cutadapt"]["discard_untrimmed"]
            else "--p-no-discard-untrimmed"
        )

    log:
        f"{LOGS_ROOT}/cutadapt/{{marker}}/cutadapt.log"

    threads: 1

    shell:
        """

        # ----------------------------------------------------
        # Remove marker-specific primers
        # ----------------------------------------------------

        {QIIME} cutadapt trim-paired \
            --i-demultiplexed-sequences {input.demux} \
            --p-front-f '{params.primer_f}' \
            --p-front-r '{params.primer_r}' \
            --p-error-rate {params.error_rate} \
            --p-overlap {params.overlap} \
            --p-cores {threads} \
            {params.discard_flag} \
            --o-trimmed-sequences {output.trimmed} \
            > {log} 2>&1

        # ----------------------------------------------------
        # Generate trimmed-read quality summary
        # ----------------------------------------------------

        {QIIME} demux summarize \
            --i-data {output.trimmed} \
            --o-visualization {output.summary} \
            >> {log} 2>&1
        """
