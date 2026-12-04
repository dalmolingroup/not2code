################################################################################
###################### Select lncRNAs (back to shell) ##########################
################################################################################
library(tidyverse)
library(dplyr)
library(stringr)

    annotated_gtf <- Sys.getenv("ANNOTATED_GTF")
    cpc2_results <- Sys.getenv("CPC2_RESULTS")
    plek_results <- Sys.getenv("PLEK_RESULTS")
    pfam_domtblout <- Sys.getenv("PFAM_DOMTBLOUT")
    reference_gtf <- Sys.getenv("REFERENCE_GTF")
    prefix <- Sys.getenv("PREFIX")
    min_length <- as.numeric(Sys.getenv("MIN_LENGTH"))
    pfam_evalue <- as.numeric(Sys.getenv("PFAM_EVALUE"))
    class_codes <- trimws(strsplit(Sys.getenv("CLASS_CODES", unset = "x,i,u"), ",")[[1]])
    rfam_tblout <- Sys.getenv("RFAM_TBLOUT")
    feelnc_results <- Sys.getenv("FEELNC_RESULTS")
    protein_hits <- Sys.getenv("PROTEIN_HITS")
    codpot_tools <- tolower(trimws(strsplit(Sys.getenv("CODPOT_TOOLS", unset = "cpc2,plek"), ",")[[1]]))
    rfam_min_coverage <- as.numeric(Sys.getenv("RFAM_MIN_COVERAGE", unset = "0.5"))

dup_reference_annot <- as.data.frame(rtracklayer::import(annotated_gtf))

# dup_reference_annot <- dup_reference_annot %>%
#   mutate(
#     gene_id = ifelse(
#       str_detect(gene_id, "gene-PADG_"),
#       str_extract(gene_id, "gene-PADG_[0-9]+"),
#       gene_id  # mantém MSTRG.xxx se não tiver gene-PADG
#     )
#   )

CPC2 <- read.delim(cpc2_results)
colnames(CPC2) <- c("transcript_id", "transcript_length", "peptide_length", "Fickett_score",
                    "pI", "ORF_integrity", "coding_probability", "CPC2")

# PLEK and FEELnc are optional: they run only when listed in --coding_potential_tools
plek_run <- nzchar(plek_results) && file.exists(plek_results)
if (plek_run) {
  PLEK <- read.delim(plek_results, header = F)
  PLEK <- PLEK %>% mutate(transcript_id = str_extract(V3, "(?<=\\>).*?(?= loc:)"))
  colnames(PLEK) <- c("PLEK", "value", "features", "transcript_id")
}

# FEELnc table written by the FEELNC_CODPOT module: transcript_id, FEELnc (coding/noncoding), feelnc_score
feelnc_run <- nzchar(feelnc_results) && file.exists(feelnc_results)
if (feelnc_run) {
  FEELNC <- read.delim(feelnc_results, header = TRUE, stringsAsFactors = FALSE)
}

# Protein homology (optional): DIAMOND blastx best hit per transcript
# columns: qseqid sseqid pident length qlen qstart qend evalue bitscore
protein_run <- nzchar(protein_hits) && file.exists(protein_hits)
protein_tab <- data.frame(transcript_id = character(0), protein_hit = character(0),
                          protein_evalue = numeric(0))
if (protein_run && file.size(protein_hits) > 0) {
  dmnd <- read.delim(protein_hits, header = FALSE, stringsAsFactors = FALSE)
  protein_tab <- data.frame(transcript_id = dmnd$V1, protein_hit = dmnd$V2, protein_evalue = dmnd$V8) %>%
    arrange(protein_evalue) %>%
    distinct(transcript_id, .keep_all = TRUE)
}

pfam <- readr::read_table(pfam_domtblout, comment = "#", col_names = FALSE)



# colnames(pfam) <- c(
#  "target_name", "target_accession", "tlen",
#  "query_name", "query_accession", "qlen",
#  "full_seq_Evalue", "full_seq_score", "full_seq_bias",
#  "domain_num", "domain_total",
#  "domain_c_Evalue", "domain_i_Evalue", "domain_score", "domain_bias",
#  "hmm_from", "hmm_to", "ali_from", "ali_to", "env_from", "env_to",
#  "acc", "description"
# )

# Handle empty pfam file (no Pfam domain hits - common with test data)
if (nrow(pfam) == 0 || !("X7" %in% colnames(pfam))) {
  transcripts_with_domain <- data.frame(transcript_id = character(0),
                                        domain_present = character(0))
} else {
  transcripts_with_domain <- as.data.frame(pfam) %>%
    dplyr::filter(X7 <= pfam_evalue) %>%
    mutate(transcript_id = str_remove(X1, "\\.p[0-9]+$")) %>% # Remove .p1, .p2 etc
    distinct(transcript_id) %>%
    mutate(domain_present = "yes")
}

# Rfam (optional): known structured ncRNAs found by Infernal cmscan (--fmt 2 table).
# Columns used: 2 = Rfam family, 4 = transcript, 10/11 = hit start/end on the transcript,
# 20 = overlap flag ("=" means the hit is overlapped by a better hit of the same clan),
# 28 = transcript length.
# rfam_coverage is the fraction of the transcript covered by Rfam hits. A transcript is
# excluded only when that fraction reaches rfam_min_coverage: a long transcript that merely
# hosts a small RNA (e.g. a snoRNA host gene) is kept and annotated with the family name.
rfam_run <- nzchar(rfam_tblout) && file.exists(rfam_tblout)
rfam_hits <- data.frame(transcript_id = character(0), rfam_family = character(0),
                        rfam_coverage = numeric(0))
if (rfam_run) {
  rfam_lines <- readLines(rfam_tblout)
  rfam_lines <- rfam_lines[!grepl("^#", rfam_lines) & nzchar(trimws(rfam_lines))]
  if (length(rfam_lines) > 0) {
    rfam_fields <- strsplit(trimws(rfam_lines), "[[:space:]]+")
    rfam <- data.frame(
      family        = sapply(rfam_fields, `[`, 2),
      transcript_id = sapply(rfam_fields, `[`, 4),
      from          = as.integer(sapply(rfam_fields, `[`, 10)),
      to            = as.integer(sapply(rfam_fields, `[`, 11)),
      olp           = sapply(rfam_fields, `[`, 20),
      seq_len       = as.integer(sapply(rfam_fields, `[`, 28))
    ) %>% dplyr::filter(olp != "=")
    rfam_hits <- rfam %>%
      group_by(transcript_id) %>%
      summarise(
        rfam_family   = paste(unique(family), collapse = ","),
        rfam_coverage = round(sum(IRanges::width(IRanges::reduce(
          IRanges::IRanges(pmin(from, to), pmax(from, to))))) / seq_len[1], 3),
        .groups = "drop") %>%
      as.data.frame()
  }
}

gtf_complete <- merge(dup_reference_annot, transcripts_with_domain, by = "transcript_id", all.x = T)
if (rfam_run) {
  gtf_complete <- merge(gtf_complete, rfam_hits, by = "transcript_id", all.x = T)
} else {
  gtf_complete$rfam_coverage <- NA_real_
}
if (plek_run) {
  gtf_complete <- merge(gtf_complete, PLEK[,c("transcript_id", "PLEK")], by = "transcript_id", all.x = T)
}
if (feelnc_run) {
  gtf_complete <- merge(gtf_complete, FEELNC[,c("transcript_id", "FEELnc", "feelnc_score")], by = "transcript_id", all.x = T)
}
if (protein_run) {
  gtf_complete <- merge(gtf_complete, protein_tab, by = "transcript_id", all.x = T)
} else {
  gtf_complete$protein_hit <- NA_character_
}
gtf_complete <- merge(gtf_complete, CPC2[,c("transcript_id", "transcript_length", "peptide_length", "CPC2")], by = "transcript_id", all.x = T)

rm(pfam, CPC2, transcripts_with_domain)

candidates <- gtf_complete %>% 
  dplyr::filter(class_code %in% class_codes) %>% 
  dplyr::filter(transcript_length >= min_length)

# Every tool listed in --coding_potential_tools must call the transcript non-coding
codpot_calls <- list(cpc2   = c(column = "CPC2",   noncoding = "noncoding"),
                     plek   = c(column = "PLEK",   noncoding = "Non-coding"),
                     feelnc = c(column = "FEELnc", noncoding = "noncoding"))
for (tool in codpot_tools) {
  if (!(tool %in% names(codpot_calls))) stop("Unknown coding-potential tool: ", tool)
  column <- codpot_calls[[tool]][["column"]]
  if (!(column %in% colnames(candidates))) stop("No results found for coding-potential tool: ", tool)
  candidates <- candidates[!is.na(candidates[[column]]) &
                           candidates[[column]] == codpot_calls[[tool]][["noncoding"]], , drop = FALSE]
}

lncRNA <- candidates %>% 
  dplyr::filter(is.na(domain_present)) %>% 
  dplyr::filter(is.na(protein_hit)) %>% 
  dplyr::filter(is.na(rfam_coverage) | rfam_coverage < rfam_min_coverage) %>% 
  pull(transcript_id) %>% unique()

if (!rfam_run) gtf_complete$rfam_coverage <- NULL
if (!protein_run) gtf_complete$protein_hit <- NULL
rm(candidates)

gtf_lncRNA <- gtf_complete %>% filter(transcript_id %in% lncRNA) %>% 
  mutate(transcript_biotype = dplyr::if_else(type == "transcript", "lncRNA", ""))


# With no lncRNA candidate left, rtracklayer cannot export an empty table: write an empty file.
if (nrow(gtf_lncRNA) == 0) {
  message("WARNING: no transcript passed the lncRNA selection filters.")
  file.create("gtf_lncRNA.gtf")
} else {
  rtracklayer::export(gtf_lncRNA, "gtf_lncRNA.gtf", format = "GTF")
}
rtracklayer::export(gtf_complete, "gtf_complete.gtf", format = "GTF")

rm(dup_reference_annot, gtf_complete, lncRNA)

################################################################################
#################### Combine reference gtf and stringtie #######################
################################################################################

## Check gene equal with different class
lncRNAs_check <- gtf_lncRNA %>% 
  dplyr::filter(type == "transcript") %>% 
  dplyr::select(class_code, gene_id) %>% 
  distinct()

## 15 genes with different class
nrow(lncRNAs_check) - length(unique(gtf_lncRNA$gene_id))

## Select genes
cut_lncRNA <- lncRNAs_check %>% dplyr::filter(duplicated(lncRNAs_check$gene_id)) %>% pull(gene_id)

#gtf_lncRNA %>% dplyr::filter(gene_id %in% cut_lncRNA) %>% 
#  dplyr::filter(type == "transcript") %>% 
#  dplyr::select(start, end, strand, gene_id, transcript_id, class_code, xloc, transcript_length)



rm(lncRNAs_check, cut_lncRNA)

## Filter transcript and exon from reference
reference <- as.data.frame(rtracklayer::import(reference_gtf))
reference_filter <- reference %>% filter(type %in% c("transcript", "exon"))

#gtf_lncRNA <- GenomicRanges::makeGRangesFromDataFrame(gtf_lncRNA, keep.extra.columns = TRUE)

# reference_filter <- makeGRangesFromDataFrame(
#   reference_filter,
#   seqnames.field = "seqnames",
#   start.field = "start",
#   end.field = "end",
#   strand.field = "strand",
#   keep.extra.columns = TRUE
# )

combined_stringtie_ncbi <- dplyr::bind_rows(reference_filter, gtf_lncRNA)
# combined_stringtie_ncbi <- c(reference_filter, gtf_lncRNA)



sum(gtf_lncRNA$transcript_id %in% reference$transcript_id) #0 is expected

# Exportar como novo GTF
rtracklayer::export(combined_stringtie_ncbi, "combined_stringtie_ncbi.gtf", format = "GTF")

#rm(combined_stringtie_ncbi, gtf_lncRNA, reference, reference_filter)

################################################################################
################################# Change name ##################################
################################################################################

combined_stringtie_ncbi_new_names <- as.data.frame(combined_stringtie_ncbi)

new_names <- combined_stringtie_ncbi_new_names %>% 
  dplyr::filter(type == "transcript") %>% 
  mutate(transcript_id_new = ifelse(source == "StringTie",
                                    paste0(prefix, "_lncRNA_", class_code, "_", gsub("MSTRG.", "", transcript_id)), 
                                    transcript_id)) %>% 
  mutate(gene_id_new = ifelse(source == "StringTie",
                              paste0(prefix, "_lncRNA_", gsub("MSTRG.", "", gene_id)), 
                              gene_id)) %>% 
  dplyr::select(transcript_id, transcript_id_new, gene_id, gene_id_new) %>% distinct()


combined_stringtie_ncbi_new_names <- left_join(combined_stringtie_ncbi_new_names, 
                                               new_names %>% dplyr::select(transcript_id, transcript_id_new) %>% distinct(), by = "transcript_id")

combined_stringtie_ncbi_new_names <- left_join(combined_stringtie_ncbi_new_names, 
                                               new_names %>% dplyr::select(gene_id, gene_id_new) %>% distinct(), by = "gene_id")

combined_stringtie_ncbi_new_names <- combined_stringtie_ncbi_new_names %>% 
  dplyr::rename(transcript_id_stringtie = transcript_id) %>% 
  dplyr::rename(gene_id_stringtie = gene_id) %>% 
  dplyr::rename(transcript_id = transcript_id_new) %>%
  dplyr::rename(gene_id = gene_id_new) %>% 
  dplyr::select(any_of(c(seqnames="seqnames", start="start", end="end", width="width", strand="strand",
                source="source", type="type", score="score", phase="phase", gene_id="gene_id",
                transcript_id="transcript_id", db_xref="db_xref", gbkey="gbkey", locus_tag="locus_tag", partial="partial",
                orig_protein_id="orig_protein_id", orig_transcript_id="orig_transcript_id", product="product",
                transcript_biotype="transcript_biotype", exon_number="exon_number",
                pseudo="pseudo", PLEK="PLEK", transcript_length="transcript_length",
                peptide_length="peptide_length", CPC2="CPC2",
                FEELnc="FEELnc", feelnc_score="feelnc_score",
                protein_hit="protein_hit", protein_evalue="protein_evalue",
                rfam_family="rfam_family", rfam_coverage="rfam_coverage",
                xloc="xloc", class_code="class_code", tss_id="tss_id", gene_name="gene_name", cmp_ref="cmp_ref",
                transcript_id_stringtie="transcript_id_stringtie", gene_id_stringtie="gene_id_stringtie")))

combined_stringtie_ncbi_new_names %>% dplyr::select(gene_id,gene_id_stringtie,
                                                    transcript_id, transcript_id_stringtie, class_code)

rtracklayer::export(combined_stringtie_ncbi_new_names, "combined_stringtie_ncbi_new_names.gtf", format = "GTF")

    cat('"', Sys.getenv("TASK_PROCESS", "SELECT_LNCRNAS"), '":\n', file="versions.yml", sep="")
    cat('    r-base: "', R.version.string, '"\n', file="versions.yml", append=TRUE, sep="")
    cat('    tidyverse: "', as.character(packageVersion("tidyverse")), '"\n', file = "versions.yml", append = TRUE, sep="")
    cat('    rtracklayer: "', as.character(packageVersion("rtracklayer")), '"\n', file = "versions.yml", append = TRUE, sep="")
    