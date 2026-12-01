// FastQC on both mates of one sample (used for raw and trimmed reads).
process FASTQC {
    tag "${id}"

    input:
    tuple val(id), path(reads)

    output:
    tuple val(id), path('*_fastqc.{html,zip}'), emit: reports

    script:
    """
    fastqc -t ${task.cpus} --outdir . ${reads}
    """

    stub:
    """
    for f in ${reads}; do
        b=\$(basename "\$f" .fastq.gz)
        touch "\${b}_fastqc.html" "\${b}_fastqc.zip"
    done
    """
}
