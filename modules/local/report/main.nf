process REPORT {
    tag "$meta.id"
    label 'process_single'
    
    // We use a container that has R, tidyverse, and quarto. 
    // We'll install rtracklayer and plotly dynamically if they aren't present.
    // rocker/verse has tidyverse and quarto pre-installed.
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'community.wave.seqera.io/library/bioconductor-rtracklayer_quarto_r-base_r-ggplot2_pruned:6894bafbf31d3979' :
        'community.wave.seqera.io/library/bioconductor-rtracklayer_quarto_r-base_r-ggplot2_pruned:6894bafbf31d3979' }"
    
    publishDir "${params.outdir}/report", mode: 'copy'
    
    input:
    tuple val(meta), path(gtf_complete)
    tuple val(meta2), path(combined_gtf)
    path quarto_script
    
    output:
    path "*.html", emit: report
    path "versions.yml", emit: versions
    
    when:
    task.ext.when == null || task.ext.when
    
    script:
    def args = task.ext.args ?: ''
    def min_length = task.ext.min_length ?: params.min_transcript_length
    def class_codes = task.ext.class_codes ?: params.lncrna_class_codes
    def rfam_run = params.rfam_cm ? 'true' : 'false'
    def protein_run = params.protein_db ? 'true' : 'false'
    def codpot_tools = task.ext.coding_potential_tools ?: params.coding_potential_tools
    def rfam_min_coverage = task.ext.rfam_min_coverage ?: params.rfam_min_coverage
    
    """
    # Install required packages if not present in rocker/verse
    #Rscript -e 'if (!requireNamespace("plotly", quietly = TRUE)) install.packages("plotly", repos="http://cran.us.r-project.org")'
    #Rscript -e 'if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos="http://cran.us.r-project.org")'
    #Rscript -e 'if (!requireNamespace("rtracklayer", quietly = TRUE)) BiocManager::install("rtracklayer")'

    # Export environmental variables for Quarto to pick up
    export GTF_COMPLETE="${gtf_complete}"
    export COMBINED_GTF="${combined_gtf}"
    export MIN_LENGTH="${min_length}"
    export CLASS_CODES="${class_codes}"
    export RFAM_RUN="${rfam_run}"
    export PROTEIN_RUN="${protein_run}"
    export CODPOT_TOOLS="${codpot_tools}"
    export RFAM_MIN_COVERAGE="${rfam_min_coverage}"
    
    # Under Singularity/Apptainer the conda environment is not activated, so the
    # variables Quarto needs (QUARTO_DENO, QUARTO_SHARE_PATH, ...) are not set.
    if [ -f /opt/conda/etc/conda/activate.d/quarto.sh ]; then
        . /opt/conda/etc/conda/activate.d/quarto.sh
    fi

    # Quarto and Deno write caches under HOME, which can be read-only inside the container.
    export XDG_CACHE_HOME="\$PWD/.cache"
    export XDG_DATA_HOME="\$PWD/.local/share"
    export DENO_DIR="\$PWD/.cache/deno"

    # Render the Quarto document
    quarto render ${quarto_script} --to html --output not2code_report_${meta.id}.html
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        quarto: \$(quarto --version)
        r-base: \$(Rscript -e 'cat(as.character(getRversion()))')
    END_VERSIONS
    """
}
