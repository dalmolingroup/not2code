#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

process SELECT_LNCRNAS {
    tag "$meta.id"
    label 'process_medium'
    
    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'community.wave.seqera.io/library/bioconductor-rtracklayer_r-tidyverse:4e377b50350447f9' :
        'community.wave.seqera.io/library/bioconductor-rtracklayer_r-tidyverse:4e377b50350447f9' }"
    
    publishDir "${params.outdir}/lncrnas", mode: 'copy'
    
    input:
    tuple val(meta), path(annotated_gtf)
    tuple val(meta2), path(cpc2_results)
    path plek_results      // optional: [] when PLEK is not among --coding_potential_tools
    tuple val(meta4), path(pfam_domtblout)
    path reference_gtf
    path lncselect_script  // Adicionar o script como input
    path rfam_tblout       // optional: Infernal cmscan --fmt 2 table ([] when Rfam is not run)
    path feelnc_results    // optional: [] when FEELnc is not among --coding_potential_tools
    path protein_hits      // optional: DIAMOND blastx table ([] when --protein_db is not given)
    
    output:
    tuple val(meta), path("gtf_lncRNA.gtf"), emit: lncrna_gtf
    tuple val(meta), path("gtf_complete.gtf"), emit: complete_gtf
    tuple val(meta), path("combined_stringtie_ncbi.gtf"), emit: combined_gtf
    tuple val(meta), path("combined_stringtie_ncbi_new_names.gtf"), emit: final_gtf
    //tuple val(meta), path("*.log"), emit: log
    path "versions.yml", emit: versions
    
    when:
    task.ext.when == null || task.ext.when
    
    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: params.lncrna_prefix ?: "${meta.id}"
    def min_length = task.ext.min_length ?: params.min_transcript_length
    def pfam_evalue = task.ext.pfam_evalue ?: params.pfam_evalue
    def class_codes = task.ext.class_codes ?: params.lncrna_class_codes
    def rfam = rfam_tblout ? "${rfam_tblout}" : ''
    def plek = plek_results ? "${plek_results}" : ''
    def feelnc = feelnc_results ? "${feelnc_results}" : ''
    def protein = protein_hits ? "${protein_hits}" : ''
    def codpot_tools = task.ext.coding_potential_tools ?: params.coding_potential_tools
    def rfam_min_coverage = task.ext.rfam_min_coverage ?: params.rfam_min_coverage
    
    """
    # Executar o script R com as variáveis de ambiente
    export ANNOTATED_GTF="${annotated_gtf}"
    export CPC2_RESULTS="${cpc2_results}"
    export PLEK_RESULTS="${plek}"
    export FEELNC_RESULTS="${feelnc}"
    export PROTEIN_HITS="${protein}"
    export CODPOT_TOOLS="${codpot_tools}"
    export PFAM_DOMTBLOUT="${pfam_domtblout}"
    export REFERENCE_GTF="${reference_gtf}"
    export PREFIX="${prefix}"
    export MIN_LENGTH="${min_length}"
    export PFAM_EVALUE="${pfam_evalue}"
    export CLASS_CODES="${class_codes}"
    export RFAM_TBLOUT="${rfam}"
    export RFAM_MIN_COVERAGE="${rfam_min_coverage}"
    
    Rscript ${lncselect_script}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch gtf_lncRNA.gtf
    touch gtf_complete.gtf
    touch combined_stringtie_ncbi.gtf
    touch combined_stringtie_ncbi_new_names.gtf
    touch ${prefix}.log
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        r-base: "4.3.0"
        tidyverse: "2.0.0"
        rtracklayer: "1.60.0"
    END_VERSIONS
    """
}