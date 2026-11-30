// Paired-end alignment, coordinate-sorted. The read group (@RG) is required by
// Picard MarkDuplicates >= 3.2 (NullPointerException without it).
// No region filtering here: reads on chrM/rDNA are removed in FILTER_BAM.
process BOWTIE2_ALIGN {
    tag "${id}"

    input:
    tuple val(id), path(reads)
    path index

    output:
    tuple val(id), path("${id}_in.bam"),       emit: bam
    tuple val(id), path("${id}.bowtie2.log"), emit: log

    script:
    """
    set -o pipefail
    bowtie2 -p ${task.cpus} -x ${index}/genome -X ${params.max_insert} ${params.bowtie2_args} \\
        --rg-id ${id} --rg SM:${id} --rg LB:${id} --rg PL:ILLUMINA \\
        -1 ${reads[0]} -2 ${reads[1]} 2> ${id}.bowtie2.log \\
        | samtools sort -@ ${task.cpus} -m 1G -O bam -o ${id}_in.bam -
    """

    stub:
    """
    touch ${id}_in.bam ${id}.bowtie2.log
    """
}
