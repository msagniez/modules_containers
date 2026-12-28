// Prepare the reference files of AGFusion from the files downloaded by Nextflow:
// Ensembl (GTF, cDNA, ncRNA and protein sequences) and the AGFusion database of the same release.
// The result is about 3.4 GB and only has to be made once: give a storeDir to this process to keep it
process AGFUSION_REFERENCES {
    tag "${species} ${release}"
    label 'process_single_cpu'
    label 'process_medium_mid_memory'    // peak seen: 13 GB, to index the Ensembl files
    label 'process_medium_low_time'

    container "ghcr.io/msagniez/modules-containers/agfusion:latest"

    input:
    // files: with the names given by Ensembl and AGFusion. md5: one line per file, as printed by md5sum
    tuple val(species), val(release), val(genome), val(md5), path(files, stageAs: 'downloads/*')

    output:
    // The second file shows that the references are complete
    tuple val(species), val(release), path("${species}_${release}"), path("${species}_${release}.complete"), emit: references

    script:
    def name = "${species}_${release}"
    """
    cat > files.md5 <<'END_MD5'
${md5.trim()}
END_MD5
    if ! (cd downloads && md5sum -c ../files.md5); then
        echo "ERROR: the download of the AGFusion reference files is incomplete or has changed" >&2
        exit 1
    fi

    ensembl=${name}/pyensembl/${genome}/ensembl${release}
    mkdir -p \$ensembl
    cp -L downloads/*.gtf.gz downloads/*.fa.gz \$ensembl/
    gzip -dc downloads/agfusion.${species}.${release}.db.gz > ${name}/agfusion.${species}.${release}.db

    export HOME=\$PWD MPLCONFIGDIR=\$PWD/.matplotlib PYENSEMBL_CACHE_DIR=\$PWD/${name}
    pyensembl install --species ${species} --release ${release}

    chmod -R a+rX ${name}
    echo "Ensembl ${release}" > ${name}.complete
    """
}

// Predicted effect, protein domains and figures (exons and protein) of gene fusions
process AGFUSION_ANNOTATE {
    tag "${meta.id}"
    label 'process_single_cpu'
    label 'process_medium_low_memory'
    label 'process_medium_low_time'

    container "ghcr.io/msagniez/modules-containers/agfusion:latest"

    input:
    // Tab-separated with a header: id (unique, used in the file names), gene5, junction5, gene3,
    // junction3. The junctions are the last base of the 5' gene and the first base of the 3' gene
    // that are in the fusion (1-based)
    tuple val(meta), path(fusions), val(species), val(release), path(references)

    output:
    tuple val(meta), path("${prefix}_agfusion.tsv"),        emit: summary   // One line per fusion
    tuple val(meta), path("${prefix}_agfusion"),            emit: results   // Files of AGFusion, one directory per fusion
    tuple val(meta), path("${prefix}_*.png"),               emit: figures, optional: true  // Exons and protein: <prefix>_<id>.png
    path "versions.yml",                                    emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix   = task.ext.prefix ?: "${meta.id}"
    """
    export HOME=\$PWD MPLCONFIGDIR=\$PWD/.matplotlib PYENSEMBL_CACHE_DIR=\$PWD/${references}

    agfusion_runner.py \\
        --fusions ${fusions} \\
        --database ${references}/agfusion.${species}.${release}.db \\
        --species ${species} \\
        --release ${release} \\
        --prefix ${prefix} \\
        ${args}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        agfusion: \$(python -c "import importlib.metadata as m; print(m.version('agfusion'))")
        pyensembl: \$(python -c "import importlib.metadata as m; print(m.version('pyensembl'))")
        ensembl: ${release}
    END_VERSIONS
    """
}
