// Per-sample alignment statistics (bin/alignment_stats.py): header + one row.
// Reads per --filter_bed region name are counted in <id>_md.bam first, then excluded
// from all other md.bam counts (Mapped, After_rm_duplicates, spike-in, NRF/PBC).
process STATS {
    tag "${id}"

    input:
    tuple val(id), path(cutadapt_json), path(md_bam), path(md_bai), path(md_metrics), path(bam), path(bai)
    path filter_bed

    output:
    tuple val(id), path("${id}.stats.tsv"), emit: tsv

    script:
    def spike = params.spikein_ref_seq ? "--spikein ${params.spikein_ref_seq}" : ''
    """
    alignment_stats.py --id ${id} --cutadapt ${cutadapt_json} \\
        --md-bam ${md_bam} --bam ${bam} --metrics ${md_metrics} \\
        --regions ${filter_bed} \\
        --min-mapq ${params.min_mapq} --threads ${task.cpus} ${spike} \\
        > ${id}.stats.tsv
    """

    stub:
    """
    printf 'Name\\n${id}\\n' > ${id}.stats.tsv
    """
}
