process INFERNAL_CMSCAN {
    tag "$meta.id"
    label 'process_high'

    conda "bioconda::infernal=1.1.5"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/infernal:1.1.5--pl5321h7b50bb2_4' :
        'quay.io/biocontainers/infernal:1.1.5--pl5321h7b50bb2_4' }"

    input:
    tuple val(meta), path(fasta)
    path rfam_cm      // Rfam covariance models (Rfam.cm or Rfam.cm.gz)
    path rfam_clanin  // optional: Rfam.clanin, used to resolve overlapping hits of the same clan

    output:
    tuple val(meta), path("*.rfam.tblout"), emit: tblout
    tuple val(meta), path("*.rfam.txt.gz"), emit: output
    path "versions.yml"                   , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def clan   = rfam_clanin ? "--clanin ${rfam_clanin} --oclan" : ''
    def unpack = rfam_cm.name.endsWith('.gz') ? "gzip -cd ${rfam_cm} > rfam_db.cm" : "cp -L ${rfam_cm} rfam_db.cm"
    """
    # cmscan needs an indexed (pressed) CM database; the index is written next to the CM file,
    # so the database is copied into the task directory first.
    ${unpack}
    cmpress -F rfam_db.cm

    # --cut_ga   : report only hits above each family's curated gathering threshold
    # --rfam     : filter settings used by Rfam for large searches
    # --toponly  : search only the transcript strand (transcripts are already stranded)
    # --fmt 2    : tabular output with overlap and sequence-length columns
    cmscan \\
        --cut_ga \\
        --rfam \\
        --nohmmonly \\
        --toponly \\
        --fmt 2 \\
        ${clan} \\
        --cpu ${task.cpus} \\
        --tblout ${prefix}.rfam.tblout \\
        -o ${prefix}.rfam.txt \\
        ${args} \\
        rfam_db.cm \\
        ${fasta}

    gzip --no-name ${prefix}.rfam.txt

    # Remove the local copy of the database and its index
    rm -f rfam_db.cm rfam_db.cm.i1f rfam_db.cm.i1i rfam_db.cm.i1m rfam_db.cm.i1p

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        infernal: \$(cmscan -h | grep -o '^# INFERNAL [0-9.]*' | sed 's/^# INFERNAL *//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.rfam.tblout
    echo "" | gzip > ${prefix}.rfam.txt.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        infernal: "1.1.5"
    END_VERSIONS
    """
}
