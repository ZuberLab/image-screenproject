#' Generate Project Structure
#'
#' Standard Project. 
#'
#' @param control_sgRNAs Control file basename to include in the contrast template.
#'   Leave blank to select files per contrast or use a single control file.
#' @importFrom magrittr "%>%"
#' @export

make_project <- function(pheno = "pheno.xlsx", paired_end=F, control_sgRNAs = "") {
  
  ### read pheno
  pheno <- readxl::read_excel(pheno)

  ### link file
  make_links(pheno)
  
  ### barcode file
  make_barcodes(pheno, paired_end)
  
  ### contrast file
  make_contrasts(pheno, control_sgRNAs = control_sgRNAs)
}
