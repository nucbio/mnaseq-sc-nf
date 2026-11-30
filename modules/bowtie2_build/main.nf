// bowtie2 index of the reference genome (--reference_genome), built once per run.
process BOWTIE2_BUILD {
    tag "${fasta.name}"

    input:
    path fasta

    output:
    path 'bt2_index', emit: index

    script:
    """
    mkdir bt2_index
    bowtie2-build --threads ${task.cpus} ${fasta} bt2_index/genome > bt2_index/bowtie2-build.log
    """

    stub:
    """
    mkdir bt2_index
    touch bt2_index/genome.1.bt2
    """
}
