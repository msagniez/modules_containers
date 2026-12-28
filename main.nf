// Fusion detection from long reads with FusionSeeker (https://github.com/Maggi-Chen/FusionSeeker).
process FUSIONSEEKER {
    tag "${meta.id}"

    container "ghcr.io/msagniez/modules-containers/fusionseeker:latest"

    label 'process_medium_low_cpu'
    label 'process_medium_memory'           // Aligns to the whole genome, to refine the breakpoints
    label 'process_medium_high_time'

    input:
    // bam: sorted, aligned to fasta. gtf: annotation of the same genome, .gz or not
    tuple val(meta), path(bam), path(bai), path(fasta), path(gtf)

    output:
    // Results of FusionSeeker, unchanged: only a header if no fusion. Its positions are 0-based and the
    // genes are in the order of the genome
    tuple val(meta), path("${prefix}_confident_genefusion.txt"),                    emit: fusions
    tuple val(meta), path("${prefix}_confident_genefusion_transcript_sequence.fa"), emit: sequences
    // Same fusions with 1-based positions, and the 5' gene first (see scripts/fusionseeker_tools.py)
    tuple val(meta), path("${prefix}_fusionseeker_oriented.tsv"),                   emit: oriented
    path "versions.yml",                                                            emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''          // e.g. '--minsupp 2'
    prefix   = task.ext.prefix ?: "${meta.id}"
    """
    # FusionSeeker only uses the position of the genes
    fusionseeker_tools.py genes --gtf ${gtf} --out genes.gtf

    run_fusionseeker() {
        rm -rf results
        fusionseeker \\
            --bam ${bam} \\
            --datatype nanopore \\
            --gtf genes.gtf \\
            --thread ${task.cpus} \\
            -o results \\
            ${args} \\
            "\$@"
        cat results/log.txt
    }
    complete() { head -n 1 results/confident_genefusion.txt | grep -q '^ID'; }

    # When the breakpoints can't be refined, FusionSeeker ends without an error but its table has no
    # header and other columns: it is then run again without this step
    run_fusionseeker --ref ${fasta}
    if ! complete; then
        echo "WARNING: the breakpoints of ${prefix} could not be refined by FusionSeeker" >&2
        run_fusionseeker
        complete
    fi

    mv results/confident_genefusion.txt ${prefix}_confident_genefusion.txt
    mv results/confident_genefusion_transcript_sequence.fa ${prefix}_confident_genefusion_transcript_sequence.fa

    fusionseeker_tools.py orient \\
        --fusions ${prefix}_confident_genefusion.txt \\
        --bam ${bam} \\
        --gtf ${gtf} \\
        --out ${prefix}_fusionseeker_oriented.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fusionseeker: \$(fusionseeker --version | sed 's/.* v//')
        minimap2: \$(minimap2 --version)
    END_VERSIONS
    """
}
