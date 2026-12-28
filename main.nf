// Prepare the inputs of FIGENO_SV_FIGURE from the results of JAFFAL: the regions to draw (one line per
// pair of genes) and the breakpoints, as a VCF
process JAFFAL_FIGENO_INPUTS {
    tag "${meta.id}"
    label 'process_single_cpu'
    label 'process_low_memory'
    label 'process_low_time'

    container "ghcr.io/msagniez/modules-containers/jaffal:latest"

    input:
    // fusions: csv of JAFFAL, with the fusions to draw
    // gtf: annotation of the same genome (GTF, .gz or not), to draw the whole genes. Give [] to draw a
    // fixed distance around the breakpoints
    tuple val(meta), path(fusions, stageAs: 'input/*'), path(gtf)

    output:
    // <prefix>_fusions.txt: name, region of the 5' gene, region of the 3' gene
    tuple val(meta), path("${prefix}_fusions.txt"), emit: regions
    tuple val(meta), path("${prefix}.vcf"),         emit: vcf
    path "versions.yml",                            emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args  = task.ext.args  ?: ''    // jaffal2fusions.py, e.g. '--pad 5000'
    def args2 = task.ext.args2 ?: ''    // jaffal2vcf.py
    def genes = gtf ? "--gtf ${gtf}" : ''
    prefix    = task.ext.prefix ?: "${meta.id}"
    """
    # JAFFA writes GENE1::GENE2 since version 2.5, and GENE1:GENE2 before: the scripts read the latter
    sed 's/::/:/g' ${fusions} > fusions.csv

    jaffal2fusions.py fusions.csv --out ${prefix}_fusions.txt --prefix ${prefix}_ ${genes} ${args}
    jaffal2vcf.py fusions.csv --out ${prefix}.vcf ${args2}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | sed 's/Python //')
    END_VERSIONS
    """
}
