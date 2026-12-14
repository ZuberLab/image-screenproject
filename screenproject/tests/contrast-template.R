# Run from the package directory: Rscript tests/contrast-template.R
suppressPackageStartupMessages(library(magrittr))
if (file.exists(file.path("R", "make_contrasts.R"))) {
  source(file.path("R", "make_contrasts.R"))
} else {
  make_contrasts <- getFromNamespace("make_contrasts", "screenproject")
}

run_tests <- function() {
  root <- tempfile("contrast-template-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  pheno <- tibble::tibble(sample_id = c("reference_a", "sample_a", "reference_b", "sample_b"),
    type = rep(c("reference", "dropout"), 2), group = rep(c("A", "B"), each = 2),
    source = "source", tissue_context = "context", condition = c("ref", "a", "ref", "b"),
    cellline_name = "cell")
  make_contrasts(pheno, outdir = root)
  template <- readr::read_tsv(file.path(root, "contrasts_template.txt"), show_col_types = FALSE)
  stopifnot(nrow(template) == 2L, "control_sgRNAs" %in% names(template),
    all(is.na(template$control_sgRNAs) | template$control_sgRNAs == ""))
  make_contrasts(pheno, outdir = root, control_sgRNAs = "custom_controls.tsv")
  template <- readr::read_tsv(file.path(root, "contrasts_template.txt"), show_col_types = FALSE)
  stopifnot(nrow(template) == 2L, all(template$control_sgRNAs == "custom_controls.tsv"),
    setequal(template$control, c("reference_a", "reference_b")),
    setequal(template$treatment, c("sample_a", "sample_b")))
}
suppressMessages(run_tests())
cat("Contrast template control-column tests passed.\n")
