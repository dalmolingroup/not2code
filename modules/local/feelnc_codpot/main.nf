process FEELNC_CODPOT {
    tag "$meta.id"
    label 'process_high'

    conda "bioconda::feelnc=0.2"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/feelnc:0.2--pl526_0' :
        'quay.io/biocontainers/feelnc:0.2--pl526_0' }"

    input:
    tuple val(meta), path(fasta)   // candidate transcripts
    path mrna_fasta                // mRNAs of the reference annotation, used as the coding training set

    output:
    tuple val(meta), path("*.feelnc.tsv")       , emit: results
    tuple val(meta), path("feelnc_codpot_out")  , emit: outdir
    tuple val(meta), path("*.feelnc.log")       , emit: log
    path "versions.yml"                         , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    # FEELnc looks for its R scripts under \$FEELNCPATH, which is only set when the conda
    # environment is activated (not the case under Singularity/Apptainer).
    export FEELNCPATH=\${FEELNCPATH:-\$(dirname \$(dirname \$(which FEELnc_codpot.pl)))/}
    export LC_ALL=C

    # --mode=shuffle: the non-coding training set is simulated by shuffling the reference
    # mRNAs (preserving 7-mer frequencies), so no known lncRNAs of the species are needed.
    FEELnc_codpot.pl \\
        -i ${fasta} \\
        -a ${mrna_fasta} \\
        --mode=shuffle \\
        --processor=${task.cpus} \\
        -o ${prefix} \\
        --outdir feelnc_codpot_out/ \\
        ${args} \\
        > ${prefix}.feelnc.log 2>&1

    if [ ! -s feelnc_codpot_out/${prefix}_RF.txt ]; then
        echo "ERROR: FEELnc did not produce feelnc_codpot_out/${prefix}_RF.txt (see ${prefix}.feelnc.log)" >&2
        exit 1
    fi

    # One line per transcript: transcript_id, FEELnc call, coding-potential score.
    # In the FEELnc table, label 1 = coding and 0 = non-coding.
    awk 'BEGIN { FS = OFS = "\\t" }
         NR == 1 { for (i = 1; i <= NF; i++) { if (\$i == "coding_potential") c = i; if (\$i == "label") l = i }
                   print "transcript_id", "FEELnc", "feelnc_score"; next }
         { print \$1, (\$l == 1 ? "coding" : "noncoding"), \$c }' \\
        feelnc_codpot_out/${prefix}_RF.txt > ${prefix}.feelnc.tsv

    # Transcripts in which FEELnc found no ORF at all are not scored: they are reported as non-coding.
    if [ -s feelnc_codpot_out/${prefix}.noORF.fa ]; then
        grep '^>' feelnc_codpot_out/${prefix}.noORF.fa | sed 's/^>//' | awk '{ print \$1 "\\tnoncoding\\tNA" }' >> ${prefix}.feelnc.tsv
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        feelnc: "0.2"
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p feelnc_codpot_out
    printf 'transcript_id\\tFEELnc\\tfeelnc_score\\n' > ${prefix}.feelnc.tsv
    touch ${prefix}.feelnc.log

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        feelnc: "0.2"
    END_VERSIONS
    """
}
