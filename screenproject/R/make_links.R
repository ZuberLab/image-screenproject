#' Generate Links
#'
#' Standard Project. 
#'
#' @importFrom magrittr "%>%"
#' @export

make_links <- function(pheno, outdir = ".", outfile = "links.txt") {
  links <- pheno %>%
    dplyr::distinct(raw_file) %>%
    tidyr::drop_na()
  if(nrow(links) > 0) {
    links %>%
      readr::write_tsv(file.path(outdir, outfile), col_names = FALSE)
  }
}