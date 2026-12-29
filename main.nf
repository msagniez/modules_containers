// Fusion detection from long reads with CTAT-LR-fusion (https://github.com/TrinityCTAT/CTAT-LR-fusion)

// Download the files of a CTAT genome library that CTAT-LR-fusion reads: only these parts of the archive are
// downloaded. Only has to be made once: give a storeDir to this process to keep it
process CTAT_GENOME_LIBRARY {
    tag "${name}"
    label 'local'                           // needs the internet, which the nodes of a cluster may not have
    label 'process_single_cpu'
    label 'process_low_memory'
    label 'process_medium_high_time'        // 7.7 GB to download

    container "ghcr.io/msagniez/modules-containers/ctat-lr-fusion:latest"

    input:
    val name                                // one of the files of scripts/libraries, without .json

    output:
    // The second file shows that the library is complete
    tuple val(name), path("${name}"), path("${name}.complete"), emit: library

    script:
    """
    ctat_lr_fusion_tools.py library --name ${name} --out ${name}

    chmod -R a+rX ${name}
    touch ${name}.complete
    """
}

// Tell if CTAT-LR-fusion can use the alignments of a BAM: same genome as the one of the library, and
// supplementary alignments
process CTAT_LR_FUSION_MODE {
    tag "${meta.id}"
    label 'process_single_cpu'
    label 'process_low_memory'
    label 'process_low_time'

    container "ghcr.io/msagniez/modules-containers/ctat-lr-fusion:latest"

    input:
    tuple val(meta), path(bam), path(library, stageAs: 'ctat_genome_lib')

    output:
    // One line, separated by tabs: 'bam' (use the BAM) or 'reads' (align the reads again), genome of the
    // library (hg38, hg19, hs1 or unknown) and reason
    tuple val(meta), path("${prefix}_mode.txt"), emit: mode

    when:
    task.ext.when == null || task.ext.when

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    ctat_lr_fusion_tools.py mode --bam ${bam} --library ctat_genome_lib > ${prefix}_mode.txt
    """
}

process CTAT_LR_FUSION {
    tag "${meta.id}"
    label 'process_medium_low_cpu'
    label 'process_medium_memory'           // Aligns to the whole genome, unless a BAM is given
    label 'process_medium_high_time'

    container "ghcr.io/msagniez/modules-containers/ctat-lr-fusion:latest"

    input:
    // reads: one BAM of minimap2, or one or several fastq files (.fastq or .fq, .gz or not)
    // library: CTAT genome library (ctat_genome_lib_build_dir)
    tuple val(meta), path(reads, stageAs: 'input/*'), path(library, stageAs: 'ctat_genome_lib')

    output:
    // Results of CTAT-LR-fusion, with and without the names of the supporting reads. Only a header if no fusion
    tuple val(meta), path("${prefix}_ctat-LR-fusion.fusion_predictions.tsv"),          emit: fusions
    tuple val(meta), path("${prefix}_ctat-LR-fusion.fusion_predictions.abridged.tsv"), emit: abridged
    // Same fusions, in the format of the other fusion tools (see scripts/ctat_lr_fusion_tools.py)
    tuple val(meta), path("${prefix}_ctat_lr_fusion_oriented.tsv"),                    emit: oriented
    // Alignments of the supporting reads, only with --vis in ext.args
    tuple val(meta), path("${prefix}_ctat-LR-fusion.fusion_inspector_web.html"),       emit: html, optional: true
    path "versions.yml",                                                               emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args  = task.ext.args ?: ''         // options of CTAT-LR-fusion
    def args2 = task.ext.args2 ?: ''        // options of 'ctat_lr_fusion_tools.py results'
    prefix    = task.ext.prefix ?: "${meta.id}"
    def files = reads instanceof List ? reads : [reads]
    def bam   = files.size() == 1 && files[0].name.endsWith('.bam')
    """
    for index in ref_genome.fa.mm2 ref_annot.gtf.mm2.splice.bed; do
        if [ ! -e ctat_genome_lib/\$index ]; then
            echo "ERROR: \$index is missing in the CTAT genome library. Make it with ctat-LR-fusion --prep_reference_only" >&2
            exit 1
        fi
    done

    # Only one file of reads is accepted
    if ${bam}; then
        input="--LR_bam ${files[0]}"
    elif [ ${files.size()} -eq 1 ]; then
        input="--transcripts ${files[0]}"
    else
        find -L input -type f | sort | tr '\\n' '\\0' | xargs -0 zcat -f | gzip -1 > all_reads.fastq.gz
        input="--transcripts all_reads.fastq.gz"
    fi

    ctat-LR-fusion \\
        \$input \\
        --genome_lib_dir ctat_genome_lib \\
        --CPU ${task.cpus} \\
        --output ctat_out \\
        ${args} 2>&1 | tee ctat-LR-fusion.log

    # Without candidate, CTAT-LR-fusion ends without an error and writes no result
    none_found=""
    if grep -q "no chimeric candidates to pursue" ctat-LR-fusion.log; then none_found="--none-found"; fi

    ctat_lr_fusion_tools.py results --outdir ctat_out --prefix "${prefix}" \$none_found ${args2}

    if [ -f ctat_out/ctat-LR-fusion.fusion_inspector_web.html ]; then
        mv ctat_out/ctat-LR-fusion.fusion_inspector_web.html "${prefix}_ctat-LR-fusion.fusion_inspector_web.html"
    fi

    # Copies of the reads and of their alignments
    rm -rf ctat_out all_reads.fastq.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        ctat-LR-fusion: \$(ctat-LR-fusion --version | sed -n 's/^ctat-LR-fusion v//p')
    END_VERSIONS
    """
}
