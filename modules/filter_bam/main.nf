// Final BAM for downstream analysis:
//  1. drop reads overlapping --filter_bed (chrM, rDNA): -L selects them and
//     -U writes all other reads (-L must be the only filter in that call)
//  2. drop unmapped/mate-unmapped/secondary/QC-fail (0x30C = 780) and MAPQ < min_mapq;
//     with --rm_dups also duplicates (0x71C = 1804)
//  3. keep complete proper pairs only: fixmate clears 0x2 for reads whose mate
//     was removed, -f 2 drops them
process FILTER_BAM {
    tag "${id}"

    input:
    tuple val(id), path(bam), path(bai)
    path filter_bed

    output:
    tuple val(id), path("${id}.bam"), path("${id}.bam.bai"), emit: bam

    script:
    def flags = params.rm_dups ? params.flags_rm_dups : params.flags_keep_dups
    """
    set -o pipefail
    samtools view -@ ${task.cpus} -u -L ${filter_bed} -U - -o /dev/null ${bam} \\
        | samtools view -@ ${task.cpus} -hu -F ${flags} -q ${params.min_mapq} - \\
        | samtools sort -n -@ ${task.cpus} -m 1G -u -T tmp_n - \\
        | samtools fixmate -u - - \\
        | samtools view -@ ${task.cpus} -hu -f 2 - \\
        | samtools sort -@ ${task.cpus} -m 1G -T tmp_c -o ${id}.bam -
    samtools index -@ ${task.cpus} ${id}.bam
    """

    stub:
    """
    touch ${id}.bam ${id}.bam.bai
    """
}
