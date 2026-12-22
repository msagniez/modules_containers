process CLASSIF_SUMMARY {
    tag "${meta.id}"
    label 'process_single'

    container "ghcr.io/msagniez/modules-containers/summary:latest"
    // The image has an entrypoint for standalone use, which docker/podman would run instead of the task
    containerOptions { workflow.containerEngine in ['docker', 'podman'] ? '--entrypoint ""' : '' }

    input:
    // All classifier files of one sample. Each goes in its own directory, as some share the same name
    tuple val(meta), path(results, stageAs: 'results/?/*')

    output:
    tuple val(meta), path("${prefix}_Classification-summary.csv"), emit: csv
    tuple val(meta), path("${prefix}_Classification-summary.pdf"), emit: pdf
    path "versions.yml",                                           emit: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    python /opt/scripts/summarize_workflow_results.py \\
        --results-dir results \\
        --sample "${meta.id}" \\
        --output "${prefix}_Classification-summary.csv"

    Rscript /opt/scripts/plot_classification_summary.R \\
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
