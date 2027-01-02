// Immune infiltration of solid and brain tumours with quanTIseq and MCP-counter.
// Not for leukemias and lymphomas: their malignant cells would be counted as infiltration
process IMMUNE_INFILTRATION {
    tag "${meta.id}"
    label 'process_single_cpu'
    label 'process_low_memory'
    label 'process_low_time'

    container "ghcr.io/msagniez/modules-containers/immune_infiltration:latest"

    input:
    // expression: gene names and their expression (read counts, CPM or TPM: scaled to 1 million). counts: gene names and
    // read counts, only used to give the number of reads. Tab-separated, one sample, with a header.
    // brain: true if macrophages can be microglia
    tuple val(meta), path(expression, stageAs: 'expression/*'), path(counts, stageAs: 'counts/*'), val(brain)

    output:
    tuple val(meta), path("${prefix}_immune-infiltration.tsv"), emit: scores
    tuple val(meta), path("${prefix}_immune-infiltration.png"), emit: figure
    // Number of reads and of genes detected
    tuple val(meta), path("${prefix}_immune-depth.tsv"),        emit: depth
    path "versions.yml",                                        emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix    = task.ext.prefix ?: "${meta.id}"
    def label = task.ext.label ?: "${meta.id}"     // title of the figure
    """
    immune_infiltration.R \\
        --expression ${expression} \\
        --counts ${counts} \\
        --prefix ${prefix} \\
        --label "${label}" ${brain ? '--brain' : ''}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        quantiseqr: \$(Rscript -e 'cat(as.character(packageVersion("quantiseqr")))')
        MCPcounter: \$(Rscript -e 'cat(as.character(packageVersion("MCPcounter")))')
    END_VERSIONS
    """
}
