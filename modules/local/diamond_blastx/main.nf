process DIAMOND_BLASTX {
    tag "$meta.id"
    label 'process_high'

    conda "bioconda::diamond=2.1.25"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/diamond:2.1.25--he361c42_0' :
        'quay.io/biocontainers/diamond:2.1.25--he361c42_0' }"

    input:
    tuple val(meta), path(fasta)
    path protein_db   // protein FASTA (optionally gzipped) or a prebuilt DIAMOND database (.dmnd)
    val evalue

    output:
    tuple val(meta), path("*.protein_hits.tsv"), emit: hits
    tuple val(meta), path("*.diamond.log")     , emit: log
    path "versions.yml"                        , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args    = task.ext.args ?: ''
    def prefix  = task.ext.prefix ?: "${meta.id}"
    def is_dmnd = protein_db.name.endsWith('.dmnd')
    def makedb  = is_dmnd ? '' : "diamond makedb --in ${protein_db} --db protein_db --threads ${task.cpus} > ${prefix}.diamond.log 2>&1"
    def db      = is_dmnd ? "${protein_db}" : 'protein_db'
    """
    ${makedb}

    # --strand plus : translate only the transcript strand (transcripts are already stranded),
    #                 so an antisense transcript does not inherit the hit of the gene it overlaps
    # --sensitive   : mode suited to homologs below ~70% identity
    diamond blastx \\
        --query ${fasta} \\
        --db ${db} \\
        --strand plus \\
        --sensitive \\
        --evalue ${evalue} \\
        --max-target-seqs 1 \\
        --outfmt 6 qseqid sseqid pident length qlen qstart qend evalue bitscore \\
        --out ${prefix}.protein_hits.tsv \\
        --threads ${task.cpus} \\
        ${args} \\
        >> ${prefix}.diamond.log 2>&1

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        diamond: \$(diamond version | sed 's/diamond version //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.protein_hits.tsv
    touch ${prefix}.diamond.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        diamond: "2.1.25"
    END_VERSIONS
    """
}
