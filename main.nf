process MDALL_PREDICT {

    tag "${meta.id}"
    label 'process_medium'

    container "ghcr.io/msagniez/modules-containers/mdall:latest"

    input:
    tuple val(meta), path(quant)   // one quantification file, several files, or a directory (.quant or .tsv)
    val mode                       // 'svm' or 'phenograph'
    val feature_ns                 // phenograph mode only, e.g. '100,1000,1058'; ignored for svm

    output:
    tuple val(meta), path("${prefix}/*_umap.pdf"),                emit: umap
    tuple val(meta), path("${prefix}/*_expression-boxplot.pdf"),  emit: boxplot
    tuple val(meta), path("${prefix}/*_prediction-heatmap.pdf"),  emit: heatmap
    tuple val(meta), path("${prefix}/MD-ALL_predictions.csv"),    emit: predictions
    tuple val(meta), path("${prefix}/failed_samples.txt"),        emit: failed, optional: true
    path "versions.yml",                                          emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def feature_arg = (mode == 'phenograph' && feature_ns) ? "${feature_ns}" : ""
    """
    mkdir -p ${prefix} counts

    # MD-ALL reads the counts without a header and fails if there is one: drop it if present
    find -L ${quant} -type f \\( -name '*.tsv' -o -name '*.quant' \\) | while read -r f; do
        name=\$(basename "\$f")
        awk -F'\\t' 'NR==1 && (\$1 ~ /^gene(_id|_name)?\$/ || \$2 !~ /^[0-9.eE+-]+\$/) {next} 1' "\$f" > "counts/\${name%.*}.tsv"
    done

    Rscript /opt/scripts/MDALL_predict.R \\
        counts \\
        ${prefix} \\
        ${mode} \\
        ${feature_arg}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        MD-ALL: \$(Rscript -e 'cat(as.character(packageVersion("MDALL")))')
    END_VERSIONS
    """
}
