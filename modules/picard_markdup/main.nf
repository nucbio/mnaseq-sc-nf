// Flag duplicates with Picard (replaces GATK MarkDuplicates). Duplicates are
// flagged (0x400), never removed here; <id>md.bam keeps every alignment.
process PICARD_MARKDUP {
    tag "${id}"

    input:
    tuple val(id), path(bam)

    output:
    tuple val(id), path("${id}_md.bam"), path("${id}_md.bam.bai"), emit: bam
    tuple val(id), path("${id}_md_metrics.txt"),                    emit: metrics

    script:
    // leave ~4 GB of the task memory for the JVM itself
    def heap = Math.max(1, (task.memory.toGiga() as int) - 4)
    """
    mkdir -p tmp
    PICARD_JAVA_OPTS="-Xmx${heap}g -Djava.io.tmpdir=tmp" \\
    picard MarkDuplicates \\
        --INPUT ${bam} \\
        --OUTPUT ${id}_md.bam \\
        --METRICS_FILE ${id}_md_metrics.txt \\
        --VALIDATION_STRINGENCY SILENT \\
        --ASSUME_SORT_ORDER coordinate \\
        --REMOVE_DUPLICATES false \\
        --TMP_DIR tmp
    samtools index -@ ${task.cpus} ${id}_md.bam
    rm -rf tmp
    """

    stub:
    """
    touch ${id}_md.bam ${id}_md.bam.bai ${id}_md_metrics.txt
    """
}
