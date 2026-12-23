process SIGNATURE_PREDICT {
    tag "${meta.id}"
    label 'process_medium'

    container "ghcr.io/msagniez/modules-containers/signature:latest"

    input:
    // Gene-level counts of one sample: two columns (gene ID without version, count) and a header
    tuple val(meta), path(quant_file, stageAs: 'input/gene_counts.tsv')
    // Private directory holding the models and reference data (B-ALL/ and T-ALL/), see README.md.
    // It must not be part of the outputs, as it cannot be shared.
    path models, stageAs: 'signature_models'

    output:
    // The T-ALL file only holds a result if the B-ALL model predicts 'T-cell'
    tuple val(meta), path("${meta.id}/SIGNATURE_B_predictions.csv"),                    emit: ball
    tuple val(meta), path("${meta.id}/SIGNATURE_T_predictions.csv"),                    emit: tall
    tuple val(meta), path("${meta.id}/*_model_output_prediction/*.class.{graph,table}.pdf"), emit: plots
    path "versions.yml",                                                                emit: versions

    script:
    def prefix = meta.id
    """
    mkdir -p ${prefix}

    # Name the sample after meta.id: the runner fails if its name is also in the reference
    # data, which has simple names such as Sample1
    awk 'BEGIN { FS = OFS = "\\t" } NR == 1 { if (NF != 2) exit 1; \$2 = "${prefix}" } 1' input/gene_counts.tsv > gene_counts.tsv

    Rscript /opt/scripts/SIGNATURE_runner.R \\
        --input gene_counts.tsv \\
        --output ${prefix} \\
        --resources signature_models \\
        --threads ${task.cpus} \\
        --verbose

    # The runner only warns when it skips a sample, and ends without an error
    if ! ls ${prefix}/B-ALL_model_output_prediction/*.nnet.predictions.tsv > /dev/null 2>&1; then
        echo "ERROR: SIGNATURE gave no B-ALL prediction for ${prefix}, see the warnings above" >&2
        exit 1
    fi
    if awk -F'\\t' 'NR > 1 && (top == "" || \$2 + 0 > max) { max = \$2 + 0; top = \$1 } END { exit top != "T-cell" }' \\
            ${prefix}/B-ALL_model_output_prediction/*.nnet.predictions.tsv \\
        && ! ls ${prefix}/T-ALL_model_output_prediction/*.nnet.T.predictions.tsv > /dev/null 2>&1; then
        echo "ERROR: SIGNATURE gave no T-ALL prediction for ${prefix}, see the warnings above" >&2
        exit 1
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: \$(Rscript -e 'cat(as.character(getRversion()))')
        nnet: \$(Rscript -e 'cat(as.character(packageVersion("nnet")))')
        DESeq2: \$(Rscript -e 'cat(as.character(packageVersion("DESeq2")))')
    END_VERSIONS
    """
}
