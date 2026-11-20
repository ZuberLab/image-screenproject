#' Read Pheno File
#'
#' Reads Excel pheno file.
#'
#' @importFrom magrittr "%>%"
#' @export

tidy_pheno <- function(path) {
  readxl::read_excel(path)
}
