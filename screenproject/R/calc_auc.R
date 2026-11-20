#' Calculate AUC from a vector of actual and predicted values
#'
#' This function calculates the AUC using ModelMetrics `auc` function from a vector
#' actual scores (usually a log2 fold change from screens) and a predicted scores
#' (usually a binary classification into essential and nonessential genes).
#'
#' @export

calc_auc <- function(score, class) {
  ModelMetrics::auc(actual = class, predicted = score)
}
