# ============================================================
# DADA2 EXPORT TARGETS
# ============================================================

def expand_marker_export(pattern):
    return expand(
        str(RESULTS_ROOT / pattern),
        marker=MARKERS,
        dada2_id=DADA2_IDS,
    )


FEATURE_TABLE_TARGETS = expand_marker_export(
    "exports/dada2/{marker}/{dada2_id}/feature-table/feature-table.tsv"
)

REP_SEQS_EXPORT_TARGETS = expand_marker_export(
    "exports/dada2/{marker}/{dada2_id}/rep-seqs/dna-sequences.fasta"
)

DENOISING_STATS_EXPORT_TARGETS = expand_marker_export(
    "exports/dada2/{marker}/{dada2_id}/denoising-stats.tsv"
)


EXPORT_TARGETS = [
    *FEATURE_TABLE_TARGETS,
    *REP_SEQS_EXPORT_TARGETS,
    *DENOISING_STATS_EXPORT_TARGETS,
]



# ============================================================
# EXPORT DADA2 OUTPUTS
# ============================================================

rule export_dada2:
    input:
        table=f"{RESULTS_ROOT}/dada2/{{marker}}/{{dada2_id}}/table.qza",

        rep_seqs=f"{RESULTS_ROOT}/dada2/{{marker}}/{{dada2_id}}/rep-seqs.qza",

        denoising_stats=f"{RESULTS_ROOT}/dada2/{{marker}}/{{dada2_id}}/denoising-stats.qza",

        base_transition_stats=f"{RESULTS_ROOT}/dada2/{{marker}}/{{dada2_id}}/base-transition-stats.qza",

        demux=f"{RESULTS_ROOT}/cutadapt/{{marker}}/trimmed.qza"

    output:
        table_biom=directory(
            f"{RESULTS_ROOT}/exports/dada2/{{marker}}/{{dada2_id}}/feature-table"
        ),

        table_tsv=f"{RESULTS_ROOT}/exports/dada2/{{marker}}/{{dada2_id}}/feature-table/feature-table.tsv",

        rep_seqs=(
            f"{RESULTS_ROOT}/exports/dada2/{{marker}}/{{dada2_id}}/"
            "rep-seqs/dna-sequences.fasta"
        ),

        denoising_stats_tsv=(
            f"{RESULTS_ROOT}/exports/dada2/{{marker}}/{{dada2_id}}/"
            "denoising-stats.tsv"
        ),

        base_transition_stats_export=directory(
            f"{RESULTS_ROOT}/exports/dada2/{{marker}}/{{dada2_id}}/"
            "base-transition-stats"
        ),

        denoising_stats_qzv=(
            f"{RESULTS_ROOT}/exports/dada2/{{marker}}/{{dada2_id}}/"
            "denoising-stats.qzv"
        ),

        feature_table_qzv=(
            f"{RESULTS_ROOT}/exports/dada2/{{marker}}/{{dada2_id}}/"
            "feature-table.qzv"
        ),

        demux_qzv=(
            f"{RESULTS_ROOT}/exports/dada2/{{marker}}/{{dada2_id}}/"
            "demux.qzv"
        ),
        
        feature_frequencies=(
            f"{RESULTS_ROOT}/exports/dada2/{{marker}}/{{dada2_id}}/"
            "feature-frequencies.qza"
        ),

        sample_frequencies=(
            f"{RESULTS_ROOT}/exports/dada2/{{marker}}/{{dada2_id}}/"
            "sample-frequencies.qza"
        ),
               

    log:
        f"{LOGS_ROOT}/exports/dada2/{{marker}}/{{dada2_id}}/export.log"

    shell:
        """

        # ----------------------------------------------------
        # EXPORT FEATURE TABLE
        # ----------------------------------------------------

        {QIIME} tools export \
            --input-path {input.table} \
            --output-path {output.table_biom} \
            > {log} 2>&1

        # ----------------------------------------------------
        # CONVERT BIOM TO TSV
        # ----------------------------------------------------

        conda run --no-capture-output \
            -n rachis-qiime2-2026.4 \
            biom convert \
            -i {output.table_biom}/feature-table.biom \
            -o {output.table_tsv} \
            --to-tsv \
            >> {log} 2>&1

        # ----------------------------------------------------
        # EXPORT REPRESENTATIVE SEQUENCES
        # ----------------------------------------------------

        {QIIME} tools export \
            --input-path {input.rep_seqs} \
            --output-path $(dirname {output.rep_seqs}) \
            >> {log} 2>&1

        # ----------------------------------------------------
        # EXPORT DENOISING STATISTICS
        # ----------------------------------------------------

        {QIIME} tools export \
            --input-path {input.denoising_stats} \
            --output-path $(dirname {output.denoising_stats_tsv}) \
            >> {log} 2>&1

        mv $(dirname {output.denoising_stats_tsv})/stats.tsv \
            {output.denoising_stats_tsv} \
            >> {log} 2>&1

        # ----------------------------------------------------
        # EXPORT BASE-TRANSITION STATISTICS
        # ----------------------------------------------------

        {QIIME} tools export \
            --input-path {input.base_transition_stats} \
            --output-path {output.base_transition_stats_export} \
            >> {log} 2>&1

        # ----------------------------------------------------
        # VISUALIZE DENOISING STATISTICS
        # ----------------------------------------------------

        {QIIME} metadata tabulate \
            --m-input-file {input.denoising_stats} \
            --o-visualization {output.denoising_stats_qzv} \
            >> {log} 2>&1

        # ----------------------------------------------------
        # VISUALIZE FEATURE TABLE
        # ----------------------------------------------------

        {QIIME} feature-table summarize \
            --i-table {input.table} \
            --o-feature-frequencies {output.feature_frequencies} \
            --o-sample-frequencies {output.sample_frequencies} \
            --o-summary {output.feature_table_qzv} \
            >> {log} 2>&1

        # ----------------------------------------------------
        # VISUALIZE DEMULTIPLEXED INPUT
        # ----------------------------------------------------

        {QIIME} demux summarize \
            --i-data {input.demux} \
            --o-visualization {output.demux_qzv} \
            >> {log} 2>&1
        """

