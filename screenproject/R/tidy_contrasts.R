#' Read Contrasts File
#'
#' Reads contrast file.
#'
#' @importFrom magrittr "%>%"
#' @export

tidy_contrasts <- function(path) {
  readr::read_tsv(path) %>%
    dplyr::rename(contrast_id = name)
}
