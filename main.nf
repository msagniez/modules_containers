// Fusion detection from long reads with LongGF (https://github.com/WGLab/LongGF)
process LONGGF {
    tag "${meta.id}"
    label 'process_single_cpu'              // LongGF uses one thread
    label 'process_medium_memory'
    label 'process_medium_high_time'

    container "ghcr.io/msagniez/modules-containers/longgf:latest"

    input:
    // bam: sorted by name (samtools sort -n), not by position. gtf: annotation of the same genome, .gz or not
    tuple val(meta), path(bam), path(gtf)

    output:
    // Output of LongGF, unchanged. The fusions are the lines SumGF (summary) and GF (with all the reads).
    // Its positions are 0-based and the order of the genes has no meaning
    tuple val(meta), path("${prefix}_LongGF.log"),          emit: log
    // Same fusions with 1-based positions, and the 5' gene first (see scripts/longgf_tools.py). Only a
    // header if no fusion
    tuple val(meta), path("${prefix}_longgf_oriented.tsv"), emit: oriented
    path "versions.yml",                                    emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // <min-overlap-len> <bin_size> <min-map-len> [pseudogene] [secondary alignments] [min_sup_read]
    def args = task.ext.args ?: '100 30 100'
    prefix   = task.ext.prefix ?: "${meta.id}"
    """
    longgf_tools.py gtf --gtf ${gtf} --out annotation.gtf

    LongGF ${bam} annotation.gtf ${args} > ${prefix}_LongGF.log

    longgf_tools.py orient --log ${prefix}_LongGF.log --gtf annotation.gtf --out ${prefix}_longgf_oriented.tsv

    rm annotation.gtf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        longgf: 0.1.2 (\$(git -c safe.directory=/opt/LongGF -C /opt/LongGF rev-parse --short HEAD))
    END_VERSIONS
    """
}
