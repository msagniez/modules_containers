// Cell composition of leukemias, as the normal cells of the bone marrow that they resemble most.
// Not for lymphomas and solid tumours, whose cells are not in the reference
process LEUKEMIA_COMPOSITION {
    tag "${meta.id}"
    label 'process_single_cpu'
    label 'process_low_memory'
    label 'process_low_time'

    container "ghcr.io/msagniez/modules-containers/leukemia_composition:latest"

    input:
    // Gene names and read counts (not TPM). Tab-separated, one sample, with a header
    tuple val(meta), path(counts)

    output:
    tuple val(meta), path("${prefix}_cell-composition.tsv"),  emit: composition
    tuple val(meta), path("${prefix}_cell-states.tsv"),       emit: states
    tuple val(meta), path("${prefix}_cell-composition.png"),  emit: figure
    // Number of reads, and of reads and genes used
    tuple val(meta), path("${prefix}_composition-depth.tsv"), emit: depth
    path "versions.yml",                                      emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix    = task.ext.prefix ?: "${meta.id}"
    def label = task.ext.label ?: "${meta.id}"     // title of the figure
    """
    leukemia_composition.R \\
        --counts ${counts} \\
        --prefix ${prefix} \\
        --label "${label}"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(Rscript -e 'cat(as.character(getRversion()))')
        reference: \$(head -n 1 /opt/reference/VERSION)
    END_VERSIONS
    """
}
