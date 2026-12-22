process ALLCATCHR {
    tag "${meta.id}"
    label 'process_medium'

    container "ghcr.io/msagniez/modules-containers/allcatchr:latest"

    input:
    // ALLcatchR_predict.R scans a directory for .tsv files, so stage the matrix as one
    tuple val(meta), path(quant_file, stageAs: 'input/ALLcatchR.tsv')

    output:
    tuple val(meta), path("${meta.id}/*_lineage-prediction.tsv"),  emit: lineage
    tuple val(meta), path("${meta.id}/*_ball-prediction.tsv"),     emit: ball
    tuple val(meta), path("${meta.id}/*_ball-prediction_plot*"),   emit: ball_plot, optional: true   // ALLCatchR2 only draws plots for T-ALL
    tuple val(meta), path("${meta.id}/*_bcrabl1-prediction.tsv"),  emit: bcrabl1
    tuple val(meta), path("${meta.id}/*_tall-prediction.tsv"),     emit: tall
    tuple val(meta), path("${meta.id}/*_tall-prediction_plot*"),   emit: tall_plot
    path "versions.yml",                                           emit: versions

    script:
    def prefix = meta.id
    """
    mkdir -p ${prefix}

    Rscript /opt/scripts/ALLcatchR_predict.R \\
        input \\
        ${prefix}
    
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ALLcatchR: \$(Rscript -e 'cat(as.character(packageVersion("ALLCatchR")))')
    END_VERSIONS
    """
}