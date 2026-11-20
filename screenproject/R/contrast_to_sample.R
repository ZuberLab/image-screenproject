#' Map contrasts to samples
#'
#' This function connects pheno and contrast tables by mapping contrast_ids to 
#' sample_ids
#'
#' @importFrom magrittr "%>%"

contrast_to_sample <- function(pheno, contrasts) {
  contrasts %>%
    dplyr::select(contrast_id, treatment) %>%
    tidyr::gather(key, value, -contrast_id) %>%
    tidyr::unnest(sample_id = strsplit(value, split = ",")) %>%
    dplyr::distinct(contrast_id, sample_id) %>%
    dplyr::inner_join(pheno) %>%
    dplyr::select(contrast_id, sample_id, type, library_id, cellline_name, tissue_name, tissue_context, species) %>%
    dplyr::distinct() %>%
    dplyr::inner_join(contrasts %>%
                        dplyr::select(contrast_id, control) %>%
                        tidyr::gather(key, value, -contrast_id) %>%
                        tidyr::unnest(sample_id = strsplit(value, split = ",")) %>%
                        dplyr::distinct(contrast_id, sample_id) %>%
                        dplyr::inner_join(pheno) %>%
                        dplyr::select(contrast_id, reference_type=type) %>%
                        dplyr::distinct()) %>%
    dplyr::group_by(contrast_id) %>%
    dplyr::summarize(type =  paste0(unique(type), collapse=";"),
                     reference_type =  paste0(unique(reference_type), collapse=";"),
                     library_id =  paste0(unique(library_id), collapse=";"), 
                     cellline_name =  paste0(unique(cellline_name), collapse=";"), 
                     tissue_name =  paste0(unique(tissue_name), collapse=";"), 
                     tissue_context =  paste0(unique(tissue_context), collapse=";"), 
                     species =  paste0(unique(species), collapse=";"))
}
