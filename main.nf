process FUSILLI_PREDICT {
    tag "${meta.id}"
    // FUSILLI uses a single thread
    label 'process_single_cpu'
    label 'process_medium_low_memory'
    label 'process_medium_low_time'

    container "ghcr.io/msagniez/modules-containers/fusilli:latest"

    input:
    // All the alignments of the reads (with the supplementary ones) to GRCh38, with RefSeq
    // chromosome names (NC_000001.11): any other name is ignored by FUSILLI
    tuple val(meta), path(paf)
    // Genes to look for: chromosome (RefSeq name), start, end, gene (tab-separated, no header).
    // Give [] to use the B-ALL genes provided with FUSILLI
    path gene_bed

    output:
    // One line per fusion, no header: sample, gene 1, gene 2, number of supporting reads.
    // Empty if there is no fusion
    tuple val(meta), path("*_fusilli.txt"), emit: fusilli_fusion_list
    path "versions.yml",                    emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // With the genes provided with FUSILLI, only the pairs listed in its B-ALL fusions are reported
    // (default mode). With another BED file, any pair of its genes is reported: a gene that is not
    // in FUSILLI's list would otherwise never be. Other options can be given in ext.args
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def bed    = gene_bed ?: '/opt/fusilli/data/fusilli.bed'
    def pairs  = gene_bed ? '--no_fusion_master' : ''
    """
    set -o pipefail

    python /opt/fusilli/fusilli.py \\
        --paf ${paf} \\
        --bed ${bed} \\
        --fusionmaster /opt/fusilli/data/ball_fusion_master.txt \\
        --prefix ${prefix} \\
        --outpath . \\
        ${pairs} ${args} | tee fusilli.log

    # FUSILLI only warns when it can't read a line, and ignores the rest of the file
    if grep -q 'PAF file has bad format or is truncated' fusilli.log; then
        echo "ERROR: FUSILLI could not read the whole file ${paf}" >&2
        exit 1
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        fusilli: \$(git --git-dir=/opt/fusilli/.git rev-parse --short HEAD)
        python: \$(python --version | sed 's/Python //')
    END_VERSIONS
    """
}
