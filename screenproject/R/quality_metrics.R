#' Quality metrics for genome-wide screens
#'
#' This function calculates recall (AUC) and effect size (SSMD) for genome-wide screens
#' based on the `calc_auc` and `ssmd_robust` functions defined in the same package
#'
#' @importFrom magrittr "%>%"
#' @export

quality_metrics <- function(df, essentialome, group_var, value_var) {
  group_var <- rlang::enquo(group_var)
  value_var <- rlang::enquo(value_var)
  
  contrasts_considered <- df %>%
    dplyr::inner_join(essentialome) %>%
    dplyr::group_by(contrast_id, class) %>%
    dplyr::summarize(n = dplyr::n()) %>%
    dplyr::filter(n>0) %>%
    dplyr::group_by(contrast_id) %>%
    dplyr::filter(dplyr::n()==2) %>%
    .$contrast_id %>%
    unique

  auc <- df %>%
    dplyr::filter(contrast_id %in% contrasts_considered) %>%
    dplyr::inner_join(essentialome) %>%
    dplyr::group_by(!!group_var) %>%
    dplyr::summarize(auc = calc_auc(!!(value_var), class)) %>%
    dplyr::ungroup()

  ssmd <- df %>%
    dplyr::filter(contrast_id %in% contrasts_considered) %>%
    dplyr::inner_join(essentialome) %>%
    dplyr::select(!!group_var, !!value_var, class) %>%
    tidyr::nest(!!value_var) %>%
    tidyr::spread(class, data) %>%
    dplyr::group_by(!!group_var) %>%
    dplyr::summarize(ssmd = ssmd_robust(unlist(essential), unlist(nonessential)), 
                     dynamic_range = dr(unlist(essential), unlist(nonessential)),
                     average_lfc_essentials = avg_lfc_essentials(unlist(essential)),
                     average_lfc_nonessentials = avg_lfc_nonessentials(unlist(nonessential))) %>%
    dplyr::ungroup()
    

  dplyr::full_join(auc, ssmd)
}
