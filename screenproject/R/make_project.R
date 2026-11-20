#' Generate Project Structure
#'
#' Standard Project. 
#'
#' @importFrom magrittr "%>%"
#' @export

make_project <- function(pheno = "pheno.xlsx", paired_end=F) {
  
  ### read pheno
  pheno <- readxl::read_excel(pheno)

  ### link file
  make_links(pheno)
  
  ### barcode file
  make_barcodes(pheno, paired_end)
  
  ### contrast file
  make_contrasts(pheno)
}