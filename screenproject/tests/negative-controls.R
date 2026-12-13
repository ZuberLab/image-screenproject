# Run from the package directory: Rscript tests/negative-controls.R
suppressPackageStartupMessages(library(magrittr))
if (file.exists(file.path("R", "tidy_project.R"))) {
  source(file.path("R", "tidy_project.R"))
  source(file.path("R", "tidy_features.R"))
} else {
  for (name in c("tidy_project", "tidy_features")) {
    fn <- getFromNamespace(name, "screenproject")
    environment(fn) <- globalenv()
    assign(name, fn)
  }
}

# Inspect controls after the real reader and joins, without running statistics.
control_test_result <- new.env()
make_output_tables <- function(pheno, features, ...) {
  control_test_result$features <- features
}
invisible(trace("tidy_project", print = FALSE, exit = quote({
  control_test_result$genes <- ctrl_genes
  control_test_result$guides <- negative_control_guides
  control_test_result$essentialome <- essentialome
})))

run_tests <- function() {
  root <- tempfile("negative-controls-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  on.exit(untrace("tidy_project"), add = TRUE)
  genes <- file.path(root, c("control_genes_alpha.txt", "control_genes_beta.txt"))
  guides <- file.path(root, c("control_sgRNAs_alpha.txt", "control_sgRNAs_beta.txt"))
  writeLines("1", genes[1])
  writeLines(c("2", "1"), genes[2])
  writeLines("0001", guides[1])
  writeLines(c("external_only", "0001"), guides[2])
  feature_file <- file.path(root, "features.txt")
  readr::write_tsv(data.frame(id = c("0001", "0002", "other"), group = c("1", "2", "3"),
    sequence = c("AAAA", "CCCC", "GGGG"), symbol = c("A", "B", "C"),
    entrez_id = c("1", "2", "3")), feature_file)
  essentialome_file <- file.path(root, "essentialome.txt")
  readr::write_tsv(data.frame(entrez_id = "3", class = "essential"), essentialome_file)
  options <- list(pheno = NULL, features = feature_file, counts = NULL,
    contrasts = NULL, stats = NULL, outdir = file.path(root, "output"),
    essentialome = essentialome_file, keep_original_guide_id = TRUE,
    calc_qc_metrics_essentialome = 0, calc_scaled_LFCs_essentialome = 0,
    run_replicates_qc = 0, make_merged_output_tables = 1)
  check <- function(gene_paths, guide_paths) {
    do.call(tidy_project, c(options, list(negative_control_genes = gene_paths,
      negative_control_guides = guide_paths)))
  }
  check(file.path(root, "control_genes_*.txt"), file.path(root, "control_sgRNAs_*.txt"))
  stopifnot(identical(control_test_result$genes$gene_id, c("1", "2", "1")),
    identical(control_test_result$guides$control_guides, c("0001", "external_only", "0001")),
    all(control_test_result$features$essentialome_class[1:2] == "control"),
    control_test_result$features$essentialome_class[3] == "essential",
    nrow(control_test_result$features) == 3L,
    nrow(control_test_result$essentialome) == 3L)
  check(c(genes, genes[1]), c(guides, guides[1]))
  stopifnot(nrow(control_test_result$genes) == 3L,
    nrow(control_test_result$guides) == 3L)
  check(genes[1], guides[1])
  stopifnot(identical(control_test_result$genes$gene_id, "1"),
    identical(control_test_result$guides$control_guides, "0001"))
  check(genes, NULL)
  stopifnot(setequal(control_test_result$guides$control_guides, c("0001", "0002")))
  check(file.path(root, "missing_genes_*.txt"), file.path(root, "missing_guides_*.txt"))
  stopifnot(is.null(control_test_result$genes), is.null(control_test_result$guides))
  options$features <- NULL
  check(NULL, guides)
  stopifnot(is.null(control_test_result$genes), nrow(control_test_result$guides) == 3L)
}
suppressMessages(run_tests())
cat("Negative-control file, wildcard, vector and fallback tests passed.\n")
