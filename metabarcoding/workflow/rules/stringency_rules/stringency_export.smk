
# ============================================================
# STRINGENCY DADA2 EXPORT TARGETS
# ============================================================

STRINGENCY_EXPORT_RESULTS_DIR = (
    STRINGENCY_RESULTS_ROOT / "exports" / "dada2"
)


def expand_stringency_export(pattern):
    return expand(
        str(STRINGENCY_EXPORT_RESULTS_DIR / pattern),
        marker=MARKERS,
        profile_id=STRINGENCY_DADA2_IDS,
    )


STRINGENCY_FEATURE_TABLE_TARGETS = expand_stringency_export(
    "{marker}/{profile_id}/feature-table/feature-table.tsv"
)


STRINGENCY_REP_SEQS_EXPORT_TARGETS = expand_stringency_export(
    "{marker}/{profile_id}/rep-seqs/dna-sequences.fasta"
)


STRINGENCY_DENOISING_STATS_EXPORT_TARGETS = expand_stringency_export(
    "{marker}/{profile_id}/denoising-stats.tsv"
)


STRINGENCY_EXPORT_TARGETS = [
    *STRINGENCY_FEATURE_TABLE_TARGETS,
    *STRINGENCY_REP_SEQS_EXPORT_TARGETS,
    *STRINGENCY_DENOISING_STATS_EXPORT_TARGETS,
]


# ============================================================
# EXPORT STRINGENCY DADA2 OUTPUTS
# ============================================================

rule export_dada2_stringency:
    input:
        table=(
            f"{STRINGENCY_RESULTS_ROOT}/dada2/"
            "{marker}/{profile_id}/table.qza"
        ),

        rep_seqs=(
            f"{STRINGENCY_RESULTS_ROOT}/dada2/"
            "{marker}/{profile_id}/rep-seqs.qza"
        ),

        denoising_stats=(
            f"{STRINGENCY_RESULTS_ROOT}/dada2/"
            "{marker}/{profile_id}/denoising-stats.qza"
        ),

        base_transition_stats=(
            f"{STRINGENCY_RESULTS_ROOT}/dada2/"
            "{marker}/{profile_id}/base-transition-stats.qza"
        ),

        demux=(
            f"{RESULTS_ROOT}/cutadapt/"
            "{marker}/trimmed.qza"
        )

    output:
        table_biom=directory(
            f"{STRINGENCY_EXPORT_RESULTS_DIR}/"
            "{marker}/{profile_id}/feature-table"
        ),

        table_tsv=(
            f"{STRINGENCY_EXPORT_RESULTS_DIR}/"
            "{marker}/{profile_id}/feature-table/feature-table.tsv"
        ),

        rep_seqs=(
            f"{STRINGENCY_EXPORT_RESULTS_DIR}/"
            "{marker}/{profile_id}/rep-seqs/dna-sequences.fasta"
        ),

        denoising_stats_tsv=(
            f"{STRINGENCY_EXPORT_RESULTS_DIR}/"
            "{marker}/{profile_id}/denoising-stats.tsv"
        ),

        base_transition_stats_export=directory(
            f"{STRINGENCY_EXPORT_RESULTS_DIR}/"
            "{marker}/{profile_id}/base-transition-stats"
        ),

        denoising_stats_qzv=(
            f"{STRINGENCY_EXPORT_RESULTS_DIR}/"
            "{marker}/{profile_id}/denoising-stats.qzv"
        ),

        feature_table_qzv=(
            f"{STRINGENCY_EXPORT_RESULTS_DIR}/"
            "{marker}/{profile_id}/feature-table.qzv"
        ),

        demux_qzv=(
            f"{STRINGENCY_EXPORT_RESULTS_DIR}/"
            "{marker}/{profile_id}/demux.qzv"
        ),

        feature_frequencies=(
            f"{STRINGENCY_EXPORT_RESULTS_DIR}/"
            "{marker}/{profile_id}/feature-frequencies.qza"
        ),

        sample_frequencies=(
            f"{STRINGENCY_EXPORT_RESULTS_DIR}/"
            "{marker}/{profile_id}/sample-frequencies.qza"
        )

    log:
        (
            f"{LOGS_ROOT}/exports/dada2/"
            "{marker}/{profile_id}/export.log"
        )

    shell:
        r"""
        set -euo pipefail

        # ----------------------------------------------------
        # EXPORT FEATURE TABLE
        # ----------------------------------------------------

        {QIIME} tools export \
            --input-path {input.table:q} \
            --output-path {output.table_biom:q} \
            > {log:q} 2>&1

        # ----------------------------------------------------
        # CONVERT BIOM TO TSV
        # ----------------------------------------------------

        conda run --no-capture-output \
            -n rachis-qiime2-2026.4 \
            biom convert \
            -i {output.table_biom:q}/feature-table.biom \
            -o {output.table_tsv:q} \
            --to-tsv \
            >> {log:q} 2>&1

        # ----------------------------------------------------
        # EXPORT REPRESENTATIVE SEQUENCES
        # ----------------------------------------------------

        {QIIME} tools export \
            --input-path {input.rep_seqs:q} \
            --output-path $(dirname {output.rep_seqs:q}) \
            >> {log:q} 2>&1

        # ----------------------------------------------------
        # EXPORT DENOISING STATISTICS
        # ----------------------------------------------------

        {QIIME} tools export \
            --input-path {input.denoising_stats:q} \
            --output-path $(dirname {output.denoising_stats_tsv:q}) \
            >> {log:q} 2>&1

        mv \
            $(dirname {output.denoising_stats_tsv:q})/stats.tsv \
            {output.denoising_stats_tsv:q} \
            >> {log:q} 2>&1

        # ----------------------------------------------------
        # EXPORT BASE-TRANSITION STATISTICS
        # ----------------------------------------------------

        {QIIME} tools export \
            --input-path {input.base_transition_stats:q} \
            --output-path {output.base_transition_stats_export:q} \
            >> {log:q} 2>&1

        # ----------------------------------------------------
        # VISUALIZE DENOISING STATISTICS
        # ----------------------------------------------------

        {QIIME} metadata tabulate \
            --m-input-file {input.denoising_stats:q} \
            --o-visualization {output.denoising_stats_qzv:q} \
            >> {log:q} 2>&1

        # ----------------------------------------------------
        # VISUALIZE FEATURE TABLE
        # ----------------------------------------------------

        {QIIME} feature-table summarize \
            --i-table {input.table:q} \
            --o-feature-frequencies {output.feature_frequencies:q} \
            --o-sample-frequencies {output.sample_frequencies:q} \
            --o-summary {output.feature_table_qzv:q} \
            >> {log:q} 2>&1

        # ----------------------------------------------------
        # VISUALIZE DEMULTIPLEXED INPUT
        # ----------------------------------------------------

        {QIIME} demux summarize \
            --i-data {input.demux:q} \
            --o-visualization {output.demux_qzv:q} \
            >> {log:q} 2>&1
        """
