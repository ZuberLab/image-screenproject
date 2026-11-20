#' Average LFC from core essential genes
#'
#' This function calculates the -average LFC from core essential genes of a screen
#'
#' @export

avg_lfc_essentials <- function(essential) {
  mean(essential, na.rm=TRUE)
}

avg_lfc_nonessentials <- function(nonessential) {
  mean(nonessential, na.rm=TRUE)
}

#' Dynamic Range
#'
#' This function calculates the dynamic range of a screen by determining the 
#' difference between the median of essential and nonessential genes. 
#'
#' @export

dr <- function(essential, control) {
  median.na(essential) - median.na(control)
}

#' Robust SSMD
#'
#' This function calculates the robust strictly standardized mean difference (SSMD)
#' after removing NA values
#'
#' @export

ssmd_robust <- function(essential, control) {
  (median.na(essential) - median.na(control)) / sqrt((mad.na(essential))^2 + (mad.na(control))^2)
}

#' SSMD
#'
#' This function calculates the strictly standardized mean difference (SSMD)
#' after removing NA values
#'
#' @export

ssmd <- function(essential, control) {
  (mean.na(essential) - mean.na(control)) / sqrt(var.na(essential) + var.na(control))
}

#' Robust median
#'
#' This function calculates the median after removing NA values

median.na <- function(x) {
  median(x, na.rm = TRUE)
}

#' Robust median absolute deviation
#'
#' This function calculates the median absolute deviation (MAD) after removing NA values

mad.na <- function(x) {
  mad(x, na.rm = TRUE)
}

#' Robust mean
#'
#' This function calculates the mean after removing NA values

mean.na <- function(x) {
  mean(x, na.rm = TRUE)
}

#' Robust variance
#'
#' This function calculates the variance after removing NA values

var.na <- function(x) {
  var(x, na.rm = TRUE)
}
