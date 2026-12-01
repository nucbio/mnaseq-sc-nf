#!/usr/bin/env nextflow
/*
 * mnaseq-sc-nf
 * Paired-end MNase-seq: FASTQ -> trimmed FASTQ -> BAM
 *   FastQC (raw) -> cutadapt -> FastQC (trimmed) -> bowtie2 -> Picard MarkDuplicates
 *   -> filter (drop --filter_bed regions, flags/MAPQ, proper pairs) -> statistics
 *      (reads per --filter_bed region name counted in <id>_md.bam)
 * --rm_dups: drop duplicate-flagged reads in the final BAM (default: keep them, flagged)
 */

include { FASTQC as FASTQC_RAW     } from './modules/fastqc/main.nf'
include { FASTQC as FASTQC_TRIMMED } from './modules/fastqc/main.nf'
include { CUTADAPT                 } from './modules/cutadapt/main.nf'
include { BOWTIE2_BUILD            } from './modules/bowtie2_build/main.nf'
include { BOWTIE2_ALIGN            } from './modules/bowtie2_align/main.nf'
include { PICARD_MARKDUP           } from './modules/picard_markdup/main.nf'
include { FILTER_BAM               } from './modules/filter_bam/main.nf'
include { STATS                    } from './modules/stats/main.nf'

// Contig lengths of a FASTA (plain or gzipped): [name: length]
def fastaLengths(fasta) {
    def lengths = [:]
    def name = null
    def stream = fasta.name.endsWith('.gz')
        ? new java.util.zip.GZIPInputStream(fasta.newInputStream())
        : fasta.newInputStream()
    stream.withReader { reader ->
        reader.eachLine { line ->
            if (line.startsWith('>')) {
                name = line.substring(1).trim().split(/\s+/)[0]
                lengths[name] = 0L
            } else if (name != null) {
                lengths[name] += line.trim().length()
            }
        }
    }
    return lengths
}

// Check --filter_bed against the genome: "chr start end [name]" per line,
// contig present, 0 <= start < end <= contig length, name usable as a column name.
// The same BED excludes reads in FILTER_BAM and names the region columns in STATS.
def checkBed(bed, fasta) {
    def lengths = fastaLengths(fasta)
    def problems = []
    bed.readLines().eachWithIndex { line, i ->
        if (!line.trim() || line =~ /^(#|track|browser)/) return
        def f = line.split('\t')
        def where = "line ${i + 1}: '${line}'"
        if (f.size() < 3) { problems << "${where}: needs at least 3 tab-separated columns"; return }
        if (!lengths.containsKey(f[0])) { problems << "${where}: contig '${f[0]}' not in the genome"; return }
        if (!(f[1] ==~ /\d+/) || !(f[2] ==~ /\d+/)) { problems << "${where}: start/end must be integers"; return }
        def start = f[1] as long
        def end   = f[2] as long
        if (start >= end) problems << "${where}: start must be < end"
        if (end > lengths[f[0]]) problems << "${where}: end > length of ${f[0]} (${lengths[f[0]]})"
        if (f.size() > 3 && !(f[3] ==~ /[A-Za-z0-9_]+/)) problems << "${where}: name must match [A-Za-z0-9_]+"
    }
    if (problems) {
        error "Invalid --filter_bed ${bed}:\n  " + problems.join('\n  ') +
              "\nGenome contigs: ${lengths.keySet().join(', ')}"
    }
}

// Create the output directory up front and fail fast if it is unusable,
// instead of failing at publish time after all processes have run.
def checkOutDir(outDir) {
    if (outDir.exists() && !outDir.isDirectory()) {
        error "Output directory ${outDir} exists and is not a directory (--outdir)"
    }
    if (!outDir.exists() && !outDir.mkdirs()) {
        error "Cannot create output directory ${outDir} (--outdir)"
    }
    if (!java.nio.file.Files.isWritable(outDir)) {
        error "Output directory ${outDir} is not writable (--outdir)"
    }
}

// "wt_" / "wt_R" / "wt." -> "wt" (fromFilePairs keeps the text before the 1/2)
def sampleId(String prefix) {
    def id = prefix.replaceAll(/([_.-]R?)$/, '')
    return id ?: prefix
}

workflow {
    main:
    if (!params.fastq_dir) {
        error "Missing --fastq_dir (directory with paired <name>1.fastq.gz / <name>2.fastq.gz files)"
    }
    def fasta = file(params.reference_genome, checkIfExists: true)
    def bed   = file(params.filter_bed, checkIfExists: true)
    checkBed(bed, fasta)
    checkOutDir(workflow.outputDir)

    log.info """\
        mnaseq-sc-nf ${workflow.manifest.version}
          fastq_dir        : ${params.fastq_dir}/${params.fastq_pattern}
          reference_genome : ${params.reference_genome}
          filter_bed       : ${params.filter_bed} (excluded from <id>.bam, counted in statistics)
          duplicates       : ${params.rm_dups ? "removed (-F ${params.flags_rm_dups})" : "kept, flagged (-F ${params.flags_keep_dups})"}
          output dir       : ${workflow.outputDir}
          work dir         : ${workflow.workDir}
        """.stripIndent()

    def reads = channel.fromFilePairs("${params.fastq_dir}/${params.fastq_pattern}", checkIfExists: true)
        .map { prefix, fq -> tuple(sampleId(prefix), fq) }

    def qc_raw   = FASTQC_RAW(reads)
    def trimmed  = CUTADAPT(reads)
    def qc_trim  = FASTQC_TRIMMED(trimmed.reads)
    def index    = BOWTIE2_BUILD(fasta)
    def aligned  = BOWTIE2_ALIGN(trimmed.reads, index.index)
    def md       = PICARD_MARKDUP(aligned.bam)
    def filtered = FILTER_BAM(md.bam, bed)

    // [id, json, md.bam, md.bai, metrics, bam, bai]
    def stats_in = trimmed.json
        .join(md.bam)
        .join(md.metrics)
        .join(filtered.bam)
    def stats = STATS(stats_in, bed)
    def stats_all = stats.tsv
        .map { _id, tsv -> tsv }
        .collectFile(name: 'alignment_statistics.tsv', keepHeader: true, skip: 1, sort: { f -> f.name })

    publish:
    fq_qc_raw            = qc_raw.reports
    fastq_trimmed        = trimmed.reads
    fq_qc_trimmed        = qc_trim.reports
    md_bam               = md.bam
    md_metrics           = md.metrics
    bam                  = filtered.bam.map { id, bam, bai -> [id: id, bam: bam, bai: bai] }
    logs                 = trimmed.log.mix(trimmed.json, aligned.log)
    alignment_statistics = stats_all
}

output {
    fq_qc_raw {
        path 'fq_qc_raw'
    }
    fastq_trimmed {
        path 'fastq_trimmed'
    }
    fq_qc_trimmed {
        path 'fq_qc_trimmed'
    }
    md_bam {
        path 'bam'
    }
    md_metrics {
        path 'bam'
    }
    bam {
        path 'bam'
        index {
            path 'bam/samples.csv'
            header true
        }
    }
    logs {
        path 'logs'
    }
    alignment_statistics {
        path 'alignment_statistics'
    }
}
