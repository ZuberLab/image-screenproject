#' Read Gene Stats File
#'
#' Reads gene stats file.
#'
#' @importFrom magrittr "%>%"
#' @export

tidy_gene_stats <- function(path, essentialome, calc_scaled_LFCs_essentialome) {
  gene_stats <- dir(path, pattern = "^genes_", recursive = TRUE) %>%
    basename %>%
    unique %>%
    purrr::set_names(format_direction(.)) %>%
    purrr::map_df(~ read_gene_stats_file(path, .x), .id = "direction") %>%
    dplyr::select(contrast_id, gene_id, direction, lfc, score, p, fdr, guides, guides_good) %>%
    dplyr::group_by(contrast_id, gene_id) %>%
    dplyr::mutate(lfc = lfc[which.min(p)]) %>%
    dplyr::ungroup() %>%
    tidyr::gather(metric, value, score, p, fdr, guides, guides_good) %>%
    tidyr::unite(col = stats, metric, direction, sep = "_") %>%
    tidyr::spread(stats, value) %>%
    dplyr::select(contrast_id, gene_id, lfc, dplyr::starts_with("score_"), dplyr::starts_with("p_"), dplyr::starts_with("fdr_"), dplyr::starts_with("guides_"), dplyr::starts_with("guides_good_")) %>%
    dplyr::mutate(gene_id = as.character(gene_id)) %>%
    dplyr::mutate(score_negative = -log(score_negative), score_positive = -log(score_positive)) %>%
    dplyr::mutate(p_negative = ifelse(!is.na(p_negative) & p_negative == 0, min(p_negative), p_negative), 
                  p_positive = ifelse(!is.na(p_positive) & p_positive == 0, min(p_positive), p_positive)) 
  
  if(calc_scaled_LFCs_essentialome==1) {
    gene_stats %>%
      dplyr::mutate(gene_id_essentialome_join = stringr::str_extract(gene_id, pattern = "[^_]+")) %>%
      scale_essentialome(essentialome, contrast_id) %>%
      dplyr::mutate(fdr_buff = ifelse(effect_essentialome <= 0, fdr_negative, fdr_positive), guides_good_buff = ifelse(effect_essentialome <= 0, guides_good_negative, guides_good_positive)) %>%
      dplyr::mutate(adjusted_effect_essentialome = effect_essentialome * (((1-(fdr_buff)^2 - 0)/(1 - 0))*(1 - (guides_good_buff+0.1)/(guides_negative+0.1)) + (guides_good_buff+0.1)/(guides_negative+0.1))) %>%
      dplyr::select(-fdr_buff, -guides_good_buff, -gene_id_essentialome_join)
  }else{
    gene_stats
  }
}

format_direction <- function(files) {
  dplyr::case_when(files == "genes_neg_stats.txt" ~ "negative",
                   files == "genes_pos_stats.txt" ~ "positive",
                   TRUE ~ "unknown")
}

read_gene_stats_file <- function(path, pattern) {
  dir(path = path, pattern = pattern, recursive = TRUE, full.names = TRUE) %>%
    purrr::set_names(basename(dirname(.))) %>%
    purrr::map_df(readr::read_tsv, col_types = "ciidddd", .id = "contrast_id") %>%
    dplyr::rename(gene_id = group)
}
