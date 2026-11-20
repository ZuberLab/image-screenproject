#' Read Guide Stats File
#'
#' Reads guide stats file.
#'
#' @importFrom magrittr "%>%"
#' @export

tidy_guide_stats <- function(path, essentialome, calc_scaled_LFCs_essentialome) {
  guide_stats <- dir(path = path, pattern = "guides_stats.txt", recursive = TRUE, full.names = TRUE) %>%
    purrr::set_names(basename(dirname(.))) %>%
    purrr::map_df(readr::read_tsv, col_types = "cccc--ddd---dd", .id = "contrast_id") %>%
    dplyr::select(contrast_id, guide_id = id, gene_id = group, control_count, treatment_count, control_var, adjusted_var, lfc, p = p_twosided, fdr) %>%
    dplyr::mutate(gene_id = as.character(gene_id))
  
  if(calc_scaled_LFCs_essentialome==1) {
    guide_stats %>%
      dplyr::mutate(gene_id_essentialome_join = stringr::str_extract(gene_id, pattern = "[^_]+")) %>%
      scale_essentialome(essentialome, contrast_id) %>%
      dplyr::select(-gene_id_essentialome_join)
  }else{
    guide_stats
  }
}
