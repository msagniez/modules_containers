process CLASSIF_SUMMARY {
    tag "${meta.id}"
    label 'process_single'

    container "ghcr.io/msagniez/modules-containers/summary:latest"
    // The image has an entrypoint for standalone use, which docker/podman would run instead of the task
    containerOptions { workflow.containerEngine in ['docker', 'podman'] ? '--entrypoint ""' : '' }

    input:
    // All classifier files of one sample. Each goes in its own directory, as some share the same name
    // all_models: true to report every ALLcatchR model, false to report the one matching the predicted lineage
    tuple val(meta), val(all_models), path(results, stageAs: 'results/?/*')

    output:
    tuple val(meta), path("${prefix}_Classification-summary.csv"), emit: csv
    tuple val(meta), path("${prefix}_Classification-summary.pdf"), emit: pdf
    tuple val(meta), path("${prefix}_Classification-summary.png"), emit: png
    path "versions.yml",                                           emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def all_models_flag = all_models ? "--all-models" : ""
    """
    python /opt/scripts/summarize_workflow_results.py \\
        ${all_models_flag} \\
        --results-dir results \\
        --sample "${meta.id}" \\
        --output "${prefix}_Classification-summary.csv"

    Rscript /opt/scripts/plot_workflow_summary.R \\
        --input "${prefix}_Classification-summary.csv" \\
        --output "${prefix}_Classification-summary.pdf"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //')
        pandas: \$(python -c 'import pandas; print(pandas.__version__)')
        ggplot2: \$(Rscript -e 'cat(as.character(packageVersion("ggplot2")))')
    END_VERSIONS
    """
}
