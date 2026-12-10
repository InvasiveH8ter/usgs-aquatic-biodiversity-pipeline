
# ============================================================
# STRINGENCY DADA2 TARGETS
# ============================================================

STRINGENCY_DADA2_RESULTS_DIR = (
    STRINGENCY_RESULTS_ROOT / "dada2"
)

STRINGENCY_DADA2_TARGETS = expand(
    str(
        STRINGENCY_DADA2_RESULTS_DIR
        / "{marker}"
        / "{profile_id}"
        / "{artifact}"
    ),
    marker=MARKERS,
    profile_id=STRINGENCY_DADA2_IDS,
    artifact=[
        "table.qza",
        "rep-seqs.qza",
        "denoising-stats.qza",
        "stats_export/stats.tsv",
    ],
)


# ============================================================
# STRINGENCY DADA2 PAIRED-END DENOISING
# ============================================================

rule dada2_denoise_stringency:
    input:
        trimmed=(
            f"{RESULTS_ROOT}/cutadapt/"
            "{marker}/trimmed.qza"
        )

    output:
        table=(
            f"{STRINGENCY_DADA2_RESULTS_DIR}/"
            "{marker}/{profile_id}/table.qza"
        ),

        rep_seqs=(
            f"{STRINGENCY_DADA2_RESULTS_DIR}/"
            "{marker}/{profile_id}/rep-seqs.qza"
        ),

        stats=(
            f"{STRINGENCY_DADA2_RESULTS_DIR}/"
            "{marker}/{profile_id}/denoising-stats.qza"
        ),

        base_transition_stats=(
            f"{STRINGENCY_DADA2_RESULTS_DIR}/"
            "{marker}/{profile_id}/base-transition-stats.qza"
        ),

        stats_tsv=(
            f"{STRINGENCY_DADA2_RESULTS_DIR}/"
            "{marker}/{profile_id}/stats_export/stats.tsv"
        ),

        base_transition_stats_export=directory(
            f"{STRINGENCY_DADA2_RESULTS_DIR}/"
            "{marker}/{profile_id}/base_transition_stats_export"
        )

    params:
        trunc_len_f=lambda wc: (
            MARKER_CONFIG[wc.marker]["trunc_len_f"]
        ),

        trunc_len_r=lambda wc: (
            MARKER_CONFIG[wc.marker]["trunc_len_r"]
        ),

        trim_left_f=lambda wc: (
            MARKER_CONFIG[wc.marker]["trimleft_f"]
        ),

        trim_left_r=lambda wc: (
            MARKER_CONFIG[wc.marker]["trimleft_r"]
        ),

        max_ee_f=lambda wc: (
            STRINGENCY_DADA2_CONFIGS[
                wc.profile_id
            ]["max_ee_f"]
        ),

        max_ee_r=lambda wc: (
            STRINGENCY_DADA2_CONFIGS[
                wc.profile_id
            ]["max_ee_r"]
        ),

        trunc_q=lambda wc: (
            STRINGENCY_DADA2_CONFIGS[
                wc.profile_id
            ]["trunc_q"]
        )

    threads: THREADS

    log:
        (
            f"{LOGS_ROOT}/dada2/"
            "{marker}/{profile_id}/dada2.log"
        )

    shell:
        r"""
        set -euo pipefail

        # ----------------------------------------------------
        # DADA2 PAIRED-END DENOISING
        # ----------------------------------------------------

        {QIIME} dada2 denoise-paired \
            --i-demultiplexed-seqs {input.trimmed:q} \
            --p-trim-left-f {params.trim_left_f} \
            --p-trim-left-r {params.trim_left_r} \
            --p-trunc-len-f {params.trunc_len_f} \
            --p-trunc-len-r {params.trunc_len_r} \
            --p-max-ee-f {params.max_ee_f} \
            --p-max-ee-r {params.max_ee_r} \
            --p-trunc-q {params.trunc_q} \
            --p-n-threads {threads} \
            --o-table {output.table:q} \
            --o-representative-sequences {output.rep_seqs:q} \
            --o-denoising-stats {output.stats:q} \
            --o-base-transition-stats {output.base_transition_stats:q} \
            > {log:q} 2>&1

        # ----------------------------------------------------
        # EXPORT DADA2 DENOISING STATISTICS
        # ----------------------------------------------------

        {QIIME} tools export \
            --input-path {output.stats:q} \
            --output-path $(dirname {output.stats_tsv:q}) \
            >> {log:q} 2>&1

        # ----------------------------------------------------
        # EXPORT BASE-TRANSITION STATISTICS
        # ----------------------------------------------------

        {QIIME} tools export \
            --input-path {output.base_transition_stats:q} \
            --output-path {output.base_transition_stats_export:q} \
            >> {log:q} 2>&1
        """
