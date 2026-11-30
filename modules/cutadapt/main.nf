// Adapter and quality trimming of one read pair (same settings as the bash pipeline).
// The JSON report feeds the alignment statistics.
process CUTADAPT {
    tag "${id}"

    input:
    tuple val(id), path(reads)

    output:
    tuple val(id), path("${id}_{1,2}_trimmed.fastq.gz"), emit: reads
    tuple val(id), path("${id}.cutadapt.log"),           emit: log
    tuple val(id), path("${id}.cutadapt.json"),          emit: json

    script:
    """
    cutadapt -j ${task.cpus} -e 0.1 -q ${params.trim_qual} -O 1 \\
        -a ${params.adapter_r1} \\
        -A ${params.adapter_r2} \\
        -m ${params.min_len} \\
        --json ${id}.cutadapt.json \\
        -o ${id}_1_trimmed.fastq.gz \\
        -p ${id}_2_trimmed.fastq.gz \\
        ${reads[0]} ${reads[1]} > ${id}.cutadapt.log
    """

    stub:
    """
    touch ${id}_1_trimmed.fastq.gz ${id}_2_trimmed.fastq.gz ${id}.cutadapt.log
    echo '{}' > ${id}.cutadapt.json
    """
}
