#' Read Counts File
#'
#' Reads count file.
#'
#' @importFrom magrittr "%>%"
#' @export

tidy_counts <- function(path, guess_max = 3e5) {
  readr::read_tsv(path, guess_max = guess_max,
                  col_types = readr::cols(id = readr::col_character(), group = readr::col_character())) %>%
    dplyr::mutate_if(is.numeric, as.integer) %>%
    dplyr::rename(guide_id = id, gene_id = group) %>%
    dplyr::mutate(gene_id = as.character(gene_id)) %>%
    tidyr::gather(sample_id, count, -guide_id, -gene_id)
}
