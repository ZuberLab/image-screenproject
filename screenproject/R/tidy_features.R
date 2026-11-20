#' Read Library File
#'
#' Reads features from library file.
#'
#' @importFrom magrittr "%>%"
#' @export

tidy_features <- function(path, keep_original_guide_id=F) {
  
  if(keep_original_guide_id){
    readr::read_tsv(path, guess_max = 3e6,
                      col_types = readr::cols(id = readr::col_character(), group = readr::col_character())) %>%
      dplyr::rename(guide_id = id, gene_id = group) %>%
      dplyr::mutate(guide_id = as.character(guide_id),
                    guide_id_new = guide_id,
                    id_entrez_23mer = NA,
                    gene_id = as.character(gene_id),
                    sequence = as.character(sequence),
                    symbol = as.character(symbol),
                    entrez_id = as.character(entrez_id)
      )
  }else{
    readr::read_tsv(path, guess_max = 3e6,
                      col_types = readr::cols(id = readr::col_character(), group = readr::col_character())) %>%
      dplyr::rename(guide_id = id, gene_id = group) %>%
      dplyr::rowwise() %>%
      dplyr::mutate(guide_id = as.character(guide_id),
                    guide_id_new = ifelse(("context" %in% names(.)) & !gene_id %in% c("NOFEATURE", "UNMAPPED", "AMBIGUOUS", "SAFETARGETING", "NONTARGETING"), 
                                          paste0(entrez_id, "_", sequence), 
                                          paste0(gene_id, "_", sequence)),
                    id_entrez_23mer = ifelse(("context" %in% names(.)) & !gene_id %in% c("NOFEATURE", "UNMAPPED", "AMBIGUOUS", "SAFETARGETING", "NONTARGETING"), 
                                             paste0(entrez_id, "_", substr(context, 5, 27)), 
                                             paste0(gene_id, "_", sequence)),
                    id_entrez_23mer = ifelse(("context" %in% names(.) & "class" %in% names(.) & "entrez_id" %in% names(.)) & 
                                               is.na(context) & class=="multi_same_cds" & !gene_id %in% c("NOFEATURE", "UNMAPPED", "AMBIGUOUS", "SAFETARGETING", "NONTARGETING"), 
                                             paste0(entrez_id, "_", sequence), 
                                             id_entrez_23mer),
                    id_entrez_23mer = ifelse("sgRNA_23mer" %in% names(.), 
                                             paste0(entrez_id, "_", sgRNA_23mer), 
                                             id_entrez_23mer),
                    gene_id = as.character(gene_id),
                    sequence = as.character(sequence),
                    symbol = as.character(symbol),
                    entrez_id = as.character(entrez_id)
      )
  }
  
  #               chromosome = as.character(chromosome),
  #               strand = as.character(strand),
  #               start = as.integer(start),
  #               end = as.integer(end),
  #               pm_total = as.integer(pm_total),
  #               pm_pam = as.integer(pm_pam),
  #               pm_pam_cds = as.integer(pm_pam_cds),
  #               pm_pam_cds_unique = as.integer(pm_pam_cds_unique),
  #               context = as.character(context),
  #               legacy_id = as.character(legacy_id),
  #               legacy_group = as.character(legacy_group),
  #               class = as.character(class))
}
