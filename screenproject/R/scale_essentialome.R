#' Scale values equally between essential and nonessential genes
#'
#' This function scales values, typically log2 fold changes from genome-wide screens,
#' between -1 (essential) and 0 (nonessential) based on a provided essentialome annotation.
#' The annotation should have two columns, `group` typically the gene targeted and `class`
#' indicating whether the gene is `essential` or `nonessential`. `group` must be
#' present in `df` for dplyr's `inner_join` operation.
#'
#' @importFrom magrittr "%>%"
#' @export

scale_essentialome <- function(df, essentialome, group_var) {
  
  group_var <- rlang::enquo(group_var)
  
  #lfc
  values_per_class <- df %>%
    dplyr::inner_join(essentialome) %>%
    dplyr::group_by(!!(group_var), class) %>%
    dplyr::summarize(score = median(lfc)) %>%
    dplyr::ungroup() %>%
    tidyr::spread(class, score)
  
  df_effect <- df %>%
    dplyr::inner_join(values_per_class) %>%
    dplyr::mutate(effect_essentialome = -1 * (lfc - nonessential) / (essential - nonessential)) %>%
    dplyr::select(-essential, -nonessential)
  
  df_effect
}
