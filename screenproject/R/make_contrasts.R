#' Generate Contrasts
#'
#' Standard Project. 
#'
#' @param control_sgRNAs Control file basename for the contrast template. Leave
#'   blank to fill per contrast or use the pipeline's single-file fallback.
#' @importFrom magrittr "%>%"
#' @export

make_contrasts <- function(pheno, 
                           outdir = ".", 
                           outfile = "contrasts_template.txt", 
                           norm_method = "median", 
                           fdr_method = "fdr", 
                           lfc_method = "mean", 
                           cnv_correction = "",
                           filter = "",
                           variance_estimation = "",
                           output_table_name = "",
                           gene_level_statistics = "",
                           control_sgRNAs = "")
{
  parameter <- tibble::tibble(norm_method = norm_method,
                              fdr_method = fdr_method,
                              lfc_method = lfc_method,
                              # cnv_correction = cnv_correction,
                              filter = filter, 
                              variance_estimation = variance_estimation,
                              output_table_name = output_table_name,
                              gene_level_statistics = gene_level_statistics,
                              control_sgRNAs = control_sgRNAs)
  
  reference <- pheno %>%
    dplyr::filter(type == "reference") %>%
    dplyr::select(reference = sample_id, group)
  
  cnv_correction <- pheno %>%
    dplyr::filter(!is.na(group), type != "reference") %>%
    dplyr::inner_join(reference, by = "group") %>%
    dplyr::mutate(condition = paste(source, tissue_context, condition, sep = "_")) %>%
    dplyr::group_by(condition) %>%
    dplyr::summarize(control = paste(unique(reference), collapse = ","),
                     treatment = paste(unique(sample_id), collapse = ","),
                     cnv_correction = unique(cellline_name))
  
  pheno %>%
    dplyr::filter(!is.na(group), type != "reference") %>%
    dplyr::inner_join(reference, by = "group") %>%
    dplyr::mutate(condition = paste(source, tissue_context, condition, sep = "_")) %>%
    dplyr::group_by(condition) %>%
    dplyr::summarize(control = paste(unique(reference), collapse = ","),
                     treatment = paste(unique(sample_id), collapse = ",")) %>%
    dplyr::left_join(cnv_correction) %>%
    tidyr::crossing(parameter) %>%
    dplyr::rename(name = condition) %>%
    readr::write_tsv(file.path(outdir, outfile))
}
