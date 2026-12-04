#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

//include { FASTQC                 } from '../modules/nf-core/fastqc/main'
include { SAMPLESHEET_CHECK      } from '../modules/local/samplesheet_check/main'
include { GTF_FILTER_TPM         } from '../modules/local/gtf_filter_tpm/main'
include { STRINGTIE_MERGE        } from '../modules/nf-core/stringtie/merge/main'
include { GFFCOMPARE             } from '../modules/nf-core/gffcompare/main'
include { COMPARE_TRANSCRIPTOMES } from '../modules/local/compare_transcriptomes/main'
include { GFFREAD                } from '../modules/nf-core/gffread/main'
include { CPC2                   } from '../modules/local/cpc2/main'
include { PLEK                   } from '../modules/local/plek/main'
include { TRANSDECODER_LONGORFS  } from '../modules/local/transdecoder/main'
include { HMMER_HMMSEARCH        } from '../modules/nf-core/hmmer/hmmsearch/main'
include { INFERNAL_CMSCAN        } from '../modules/local/infernal_cmscan/main'
include { DIAMOND_BLASTX         } from '../modules/local/diamond_blastx/main'
include { FEELNC_CODPOT          } from '../modules/local/feelnc_codpot/main'
include { GFFREAD as GFFREAD_MRNA } from '../modules/nf-core/gffread/main'
include { SELECT_LNCRNAS         } from '../modules/local/selectlnc/main'
include { XZ_DECOMPRESS          } from '../modules/nf-core/xz/decompress/main'  
include { UNTAR                  } from '../modules/nf-core/untar/main'  
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { REPORT                 } from '../modules/local/report/main'
include { paramsSummaryMap       } from 'plugin/nf-validation'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_nottocode_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow NOTTOCODE {

    take:
    ch_samplesheet // channel: samplesheet read in from --input

    main:

    ch_versions = Channel.empty()
    ch_multiqc_files = Channel.empty()

    //
    // Verificar parâmetros obrigatórios
    //
    if (!params.input) {
        error "ERROR: missing --input samplesheet.csv"
    }

    if (!params.reference_genome) {
        error "ERROR: missing --reference_genome fasta"
    }

    if (!params.reference_gff) {
        error "ERROR: missing --reference_gff annotation file"
    }

    if (!params.reference_gtf) {
    error "ERROR: missing --reference_gtf annotation file"
    }

    if (!params.pfam_db) {
        error "ERROR: missing --pfam_db pfam file. you can download it with: wget https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz then gunzip Pfam-A.hmm.gz"
    }

    //
    // Coding-potential tools whose non-coding call is required for an lncRNA candidate
    //
    def valid_codpot_tools = ['cpc2', 'plek', 'feelnc']
    def codpot_tools = params.coding_potential_tools.toString().toLowerCase().split(',').collect { it.trim() }.findAll { it }
    if (!codpot_tools || (codpot_tools - valid_codpot_tools)) {
        error "ERROR: --coding_potential_tools must be a comma-separated list of: ${valid_codpot_tools.join(', ')} (got '${params.coding_potential_tools}')"
    }
    def run_plek   = codpot_tools.contains('plek')
    def run_feelnc = codpot_tools.contains('feelnc')

    ch_plek_db = Channel.empty()
    if (run_plek) {
        ch_plek_archive = Channel.fromPath(params.plek, checkIfExists: true)
        .map { file -> 
            def meta = [id: 'plek_db']
            [meta, file]
        }

        XZ_DECOMPRESS (
            ch_plek_archive
        )

        UNTAR (
            XZ_DECOMPRESS.out.file
        )
        ch_plek_db = UNTAR.out.untar.map { meta, path -> path }
    }

    //
    // Validate samplesheet
    //
    SAMPLESHEET_CHECK(ch_samplesheet)
    ch_versions = ch_versions.mix(SAMPLESHEET_CHECK.out.versions)

    //
    // Criar canal de entrada a partir da samplesheet
    //
    ch_input = SAMPLESHEET_CHECK.out.csv
        .splitCsv(header:true, sep:',')
        .map { row ->
            def meta = [:]
            meta.id = row.sample
            meta.single_end = true
            
            // Resolve GTF path: absolute, URL, or relative to projectDir
            def gtf_path = row.gtf.trim()
            def gtf_file
            if (gtf_path.startsWith('http://') || gtf_path.startsWith('https://') || gtf_path.startsWith('s3://')) {
                gtf_file = file(gtf_path)
            } else if (gtf_path.startsWith('/')) {
                gtf_file = file(gtf_path)
                if (!gtf_file.exists()) {
                    error("ERROR: Arquivo GTF não encontrado: ${gtf_path}")
                }
            } else {
                // Path relativo: resolver relativo ao projectDir
                gtf_file = file("${projectDir}/${gtf_path}")
                if (!gtf_file.exists()) {
                    error("ERROR: Arquivo GTF não encontrado: ${projectDir}/${gtf_path}")
                }
            }
            
            return [meta, gtf_file]
        }

    //
    // Refence files
    //
    ch_genome_fasta = file(params.reference_genome)
    ch_reference_gff = file(params.reference_gff)
    ch_reference_gtf = file(params.reference_gtf)

    //
    // Filter GTF by TPM
    //
    if (params.filter_by_tpm) {
        GTF_FILTER_TPM(
            ch_input,
            params.tpm_threshold
        )
        ch_filtered_gtf = GTF_FILTER_TPM.out.filtered_gtf
        ch_versions = ch_versions.mix(GTF_FILTER_TPM.out.versions)
    } else {
        ch_filtered_gtf = ch_input
    }

    ch_filtered_gtf.view { meta, gtf_file ->
        def status = params.filter_by_tpm ? "TPM-filtered" : "original"
        log.info "Using ${status} GTF file: ${gtf_file} for sample: ${meta.id}"
    }

    //
    // Preparar GTFs para StringTie Merge
    //
    ch_gtf_files = ch_filtered_gtf
        .map { meta, gtf -> gtf }  // Extrair apenas os arquivos GTF
        .collect()                 // Coletar todos em uma lista

    // Debug opcional
    ch_gtf_files.view { gtf_list ->
        log.info "StringTie Merge will process ${gtf_list.size()} GTF files: ${gtf_list}"
    }

    

    //
    // StringTie Merge all GTFs
    //
    
    STRINGTIE_MERGE (
        ch_gtf_files,    
        ch_reference_gff    
    )
    ch_versions = ch_versions.mix(STRINGTIE_MERGE.out.versions)


    //
    // Preapare gffcompare entry
    //

    ch_merged_gtf = STRINGTIE_MERGE.out.gtf.map { gtf ->
        def meta = [id: 'merged_all_samples']
        [meta, gtf]
    }

    //
    // Compare, merge, annotate and estimate accuracy of generated gtf files0
    //

    GFFCOMPARE (
        ch_merged_gtf,
        ch_reference_gff
    )
    ch_versions = ch_versions.mix(GFFCOMPARE.out.versions)

    //
    // Debug: Ver saídas do GFFCOMPARE
    //

    GFFCOMPARE.out.tmap.view { "TMAP: ${it}" }
    GFFCOMPARE.out.refmap.view { "REFMAP: ${it}" }
    GFFCOMPARE.out.annotated_gtf.view { "ANNOTATED_GTF: ${it}" }

    //
    // Combinar saídas do GFFCOMPARE
    //

    ch_gffcompare_combined = GFFCOMPARE.out.tmap
        .join(GFFCOMPARE.out.refmap, by: 0)      // Join por meta (índice 0)
        .join(GFFCOMPARE.out.annotated_gtf, by: 0)
        .map { meta, tmap, refmap, annotated_gtf ->
            // Verificar se todos os arquivos existem
            log.info "Combining for ${meta.id}: tmap=${tmap}, refmap=${refmap}, annotated=${annotated_gtf}"
            return [meta, tmap, refmap, annotated_gtf]
        }

    //
    // Debug: Ver canal combinado
    //
    ch_gffcompare_combined.view { "Combined channel: ${it}" }


    //
    // Transcipts compare and coding proteins remove
    //

    COMPARE_TRANSCRIPTOMES (
        ch_gffcompare_combined
    )
    ch_versions = ch_versions.mix(COMPARE_TRANSCRIPTOMES.out.versions)

    //
    // Validate, filter, convert and perform various other operations on GFF
    //

    GFFREAD (
        COMPARE_TRANSCRIPTOMES.out.filtered_gtf,
        ch_genome_fasta
    )
    ch_versions = ch_versions.mix(GFFREAD.out.versions)

    //
    // Protein coding potential
    //

    CPC2 (
        GFFREAD.out.gffread_fasta
    )
    ch_versions = ch_versions.mix(CPC2.out.versions)


    //
    // PLEK - Coding potential analysis
    //

    ch_plek_results = Channel.value([])
    if (run_plek) {
        PLEK (
            GFFREAD.out.gffread_fasta,
            ch_plek_db,
        )
        ch_plek_results = PLEK.out.plek_results.map { meta, results -> results }
        ch_versions = ch_versions.mix(PLEK.out.versions)
    }

    //
    // FEELnc - coding potential with a model trained on the mRNAs of the reference annotation
    // (non-coding training set simulated by shuffling those mRNAs, so no known lncRNAs are needed)
    //
    ch_feelnc_results = Channel.value([])
    if (run_feelnc) {
        GFFREAD_MRNA (
            Channel.of([ [id: 'reference_mrna'], ch_reference_gff ]),
            ch_genome_fasta
        )
        ch_versions = ch_versions.mix(GFFREAD_MRNA.out.versions)

        FEELNC_CODPOT (
            GFFREAD.out.gffread_fasta,
            GFFREAD_MRNA.out.gffread_fasta.map { meta, fasta -> fasta }
        )
        ch_feelnc_results = FEELNC_CODPOT.out.results.map { meta, results -> results }
        ch_versions = ch_versions.mix(FEELNC_CODPOT.out.versions)
    }

    //
    // TransDecoder LongOrfs
    //

    TRANSDECODER_LONGORFS (
        GFFREAD.out.gffread_fasta
    )
    ch_versions = ch_versions.mix(TRANSDECODER_LONGORFS.out.versions)   

    //
    // HMMER HMMSEARCH
    //

    // hmmsearch lê o arquivo HMM diretamente (não precisa de hmmpress).
    // O banco é passado como arquivo para ser preparado (staged) no diretório da tarefa.
    ch_pfam_db = file(params.pfam_db, checkIfExists: true)

    // Definir os parâmetros booleanos
    def write_align = false
    def write_target = false  
    def write_domain = true

    ch_hmmsearch_input = TRANSDECODER_LONGORFS.out.longest_orfs_pep
        .map { meta, seqdb ->
            [meta, ch_pfam_db, seqdb, write_align, write_target, write_domain]
        }

    HMMER_HMMSEARCH (
        ch_hmmsearch_input
    )
    ch_versions = ch_versions.mix(HMMER_HMMSEARCH.out.versions)



    //
    // Infernal cmscan against Rfam (optional, runs when --rfam_cm is given):
    // flags transcripts that are known structured ncRNAs (rRNA, tRNA, snRNA, snoRNA...)
    //
    ch_rfam_tblout = Channel.value([])
    if (params.rfam_cm) {
        INFERNAL_CMSCAN (
            GFFREAD.out.gffread_fasta,
            file(params.rfam_cm, checkIfExists: true),
            params.rfam_clanin ? file(params.rfam_clanin, checkIfExists: true) : []
        )
        ch_rfam_tblout = INFERNAL_CMSCAN.out.tblout.map { meta, tblout -> tblout }
        ch_versions = ch_versions.mix(INFERNAL_CMSCAN.out.versions)
    }

    //
    // DIAMOND blastx against a protein database (optional, runs when --protein_db is given):
    // flags transcripts with similarity to known proteins
    //
    ch_protein_hits = Channel.value([])
    if (params.protein_db) {
        DIAMOND_BLASTX (
            GFFREAD.out.gffread_fasta,
            file(params.protein_db, checkIfExists: true),
            params.protein_evalue
        )
        ch_protein_hits = DIAMOND_BLASTX.out.hits.map { meta, hits -> hits }
        ch_versions = ch_versions.mix(DIAMOND_BLASTX.out.versions)
    }

    lncselect_script_ch = Channel.fromPath(params.lncselect)
    SELECT_LNCRNAS (
        GFFCOMPARE.out.annotated_gtf,
        CPC2.out.cpc2_results,
        ch_plek_results,
        HMMER_HMMSEARCH.out.domain_summary,
        ch_reference_gtf,
        lncselect_script_ch,
        ch_rfam_tblout,
        ch_feelnc_results,
        ch_protein_hits
    )
     ch_versions = ch_versions.mix(SELECT_LNCRNAS.out.versions)

    //
    // MODULE: Report
    //
    ch_report_script = file("${projectDir}/assets/not2code_report.qmd")
    
    REPORT (
        SELECT_LNCRNAS.out.complete_gtf,
        SELECT_LNCRNAS.out.final_gtf,
        ch_report_script
    )
    ch_versions = ch_versions.mix(REPORT.out.versions)

    //
    // Collate and save software versions
    //
    softwareVersionsToYAML(ch_versions)
        .collectFile(
            storeDir: "${params.outdir}/pipeline_info",
            name: 'nf_core_pipeline_software_mqc_versions.yml',
            sort: true,
            newLine: true
        ).set { ch_collated_versions }

    //
    // MODULE: MultiQC
    //
    ch_multiqc_config        = Channel.fromPath(
        "$projectDir/assets/multiqc_config.yml", checkIfExists: true)
    ch_multiqc_custom_config = params.multiqc_config ?
        Channel.fromPath(params.multiqc_config, checkIfExists: true) :
        Channel.empty()
    ch_multiqc_logo          = params.multiqc_logo ?
        Channel.fromPath(params.multiqc_logo, checkIfExists: true) :
        Channel.empty()

    // Add the missing channels
    ch_multiqc_replace_names = params.multiqc_replace_names ?
        Channel.fromPath(params.multiqc_replace_names, checkIfExists: true) :
        Channel.empty()
    ch_multiqc_sample_names  = params.multiqc_sample_names ?
        Channel.fromPath(params.multiqc_sample_names, checkIfExists: true) :
        Channel.empty()

    summary_params      = paramsSummaryMap(
        workflow, parameters_schema: "nextflow_schema.json")
    ch_workflow_summary = Channel.value(paramsSummaryMultiqc(summary_params))

    ch_multiqc_custom_methods_description = params.multiqc_methods_description ?
        file(params.multiqc_methods_description, checkIfExists: true) :
        file("$projectDir/assets/methods_description_template.yml", checkIfExists: true)
    ch_methods_description                = Channel.value(
        methodsDescriptionText(ch_multiqc_custom_methods_description))

    ch_multiqc_files = ch_multiqc_files.mix(
        ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    ch_multiqc_files = ch_multiqc_files.mix(
        ch_methods_description.collectFile(
            name: 'methods_description_mqc.yaml',
            sort: true
        )
    )

    MULTIQC (
        ch_multiqc_files.collect(),
        ch_multiqc_config.toList(),
        ch_multiqc_custom_config.toList(),
        ch_multiqc_logo.toList(),
        ch_multiqc_replace_names.toList(),  // Added
        ch_multiqc_sample_names.toList()    // Added
    )

    emit:
    multiqc_report = MULTIQC.out.report.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
