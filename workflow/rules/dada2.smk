# ============================================================
# DADA2 TARGETS
# ============================================================

DADA2_TARGETS = expand(
    str(
        RESULTS_ROOT
        / "dada2"
        / "{marker}"
        / "{dada2_id}"
        / "{artifact}"
    ),
    marker=MARKERS,
    dada2_id=DADA2_IDS,
    artifact=[
        "table.qza",
        "rep-seqs.qza",
        "denoising-stats.qza",
        "stats_export/stats.tsv",
    ],
)


# ============================================================
# DADA2 PAIRED-END DENOISING
# ============================================================

rule dada2_denoise:
    input:
        trimmed=f"{RESULTS_ROOT}/cutadapt/{{marker}}/trimmed.qza"

    output:
        table=f"{RESULTS_ROOT}/dada2/{{marker}}/{{dada2_id}}/table.qza",

        rep_seqs=f"{RESULTS_ROOT}/dada2/{{marker}}/{{dada2_id}}/rep-seqs.qza",

        stats=f"{RESULTS_ROOT}/dada2/{{marker}}/{{dada2_id}}/denoising-stats.qza",

        base_transition_stats=f"{RESULTS_ROOT}/dada2/{{marker}}/{{dada2_id}}/base-transition-stats.qza",

        stats_tsv=f"{RESULTS_ROOT}/dada2/{{marker}}/{{dada2_id}}/stats_export/stats.tsv",

        base_transition_stats_export=directory(
            f"{RESULTS_ROOT}/dada2/{{marker}}/{{dada2_id}}/base_transition_stats_export"
        )

    params:
        trunc_len_f=lambda wc: MARKER_CONFIG[wc.marker]["trunc_len_f"],

        trunc_len_r=lambda wc: MARKER_CONFIG[wc.marker]["trunc_len_r"],

        trim_left_f=lambda wc: MARKER_CONFIG[wc.marker]["trimleft_f"],

        trim_left_r=lambda wc: MARKER_CONFIG[wc.marker]["trimleft_r"],

        max_ee_f=lambda wc: DADA2_CONFIGS[wc.dada2_id]["max_ee_f"],

        max_ee_r=lambda wc: DADA2_CONFIGS[wc.dada2_id]["max_ee_r"],

        trunc_q=lambda wc: DADA2_CONFIGS[wc.dada2_id]["trunc_q"]

    threads: THREADS

    log:
        f"{LOGS_ROOT}/dada2/{{marker}}/{{dada2_id}}/dada2.log"

    shell:
        """

        # ----------------------------------------------------
        # DADA2 PAIRED-END DENOISING
        # ----------------------------------------------------

        {QIIME} dada2 denoise-paired \
            --i-demultiplexed-seqs {input.trimmed} \
            --p-trim-left-f {params.trim_left_f} \
            --p-trim-left-r {params.trim_left_r} \
            --p-trunc-len-f {params.trunc_len_f} \
            --p-trunc-len-r {params.trunc_len_r} \
            --p-max-ee-f {params.max_ee_f} \
            --p-max-ee-r {params.max_ee_r} \
            --p-trunc-q {params.trunc_q} \
            --p-n-threads {threads} \
            --o-table {output.table} \
            --o-representative-sequences {output.rep_seqs} \
            --o-denoising-stats {output.stats} \
            --o-base-transition-stats {output.base_transition_stats} \
            > {log} 2>&1

        # ----------------------------------------------------
        # EXPORT DADA2 DENOISING STATISTICS
        # ----------------------------------------------------

        {QIIME} tools export \
            --input-path {output.stats} \
            --output-path $(dirname {output.stats_tsv}) \
            >> {log} 2>&1

        # ----------------------------------------------------
        # EXPORT BASE-TRANSITION STATISTICS
        # ----------------------------------------------------

        {QIIME} tools export \
            --input-path {output.base_transition_stats} \
            --output-path {output.base_transition_stats_export} \
            >> {log} 2>&1
        """
