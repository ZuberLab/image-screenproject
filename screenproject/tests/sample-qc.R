# Run from the package directory: Rscript tests/sample-qc.R
# Render real PDFs and inspect the plots supplied to the graphics device.
run_sample_qc_tests <- function() {
  root <- tempfile("sample-qc-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  plot_env <- new.env(parent = globalenv())
  if (file.exists(file.path("R", "replicates_qc.R"))) {
    sys.source(file.path("R", "replicates_qc.R"), envir = plot_env)
  } else {
    plot_env$replicates_qc <- getFromNamespace("replicates_qc", "screenproject")
    environment(plot_env$replicates_qc) <- plot_env
    plot_env$plot_library_replicate_qc <- getFromNamespace("plot_library_replicate_qc", "screenproject")
    environment(plot_env$plot_library_replicate_qc) <- plot_env
  }
  plots <- list()
  plot_env$print <- function(x, ...) {
    if (inherits(x, "ggplot")) plots[[length(plots) + 1L]] <<- x
    base::print(x, ...)
  }
  set.seed(412)
  n_guides <- 2000L
  guide_means <- exp(runif(n_guides, log(100), log(5000)))
  sample_counts <- sapply(seq_len(4L), function(i) rnbinom(n_guides, mu = guide_means * i, size = 5))
  counts <- data.frame(guide_id = rep(paste0("g", seq_len(n_guides)), 4L),
    gene_id = "gene", sample_id = rep(paste0("s", 1:4), each = n_guides),
    count = as.vector(sample_counts))
  pheno <- data.frame(sample_id = paste0("s", 1:4), condition = c("A", "A", "B", "B"),
    type = c("reference", "reference", "dropout", "dropout"), replicate = c(1L, 2L, 1L, 2L))

  check_case <- function(label, samples, zero = FALSE, expected_pca = 0L, missing_type = FALSE,
                         package_dispatch = FALSE) {
    plots <<- list()
    input <- counts[counts$sample_id %in% samples, ]
    if (zero) input$count <- 0L
    metadata <- pheno[pheno$sample_id %in% samples, ]
    if (missing_type) metadata$type <- NULL
    references <- if ("type" %in% names(metadata)) metadata$sample_id[metadata$type %in% "reference"] else character()
    outdir <- file.path(root, label)
    before <- grDevices::dev.list()
    qc_function <- plot_env$replicates_qc
    if (package_dispatch) {
      # screenproject does not import data.table: reproduce its namespace
      # dispatch, which used to drop a single sample column to an unnamed vector.
      body(qc_function) <- as.call(c(list(as.name("{"), quote(.datatable.aware <- FALSE)),
                                     as.list(body(qc_function))[-1L]))
    }
    qc_function(input, metadata, outdir)
    stopifnot(identical(grDevices::dev.list(), before))
    pdf <- file.path(outdir, "replicates_qc.pdf")
    stopifnot(file.exists(pdf), file.size(pdf) > 1000)
    # A PDF header/file size alone does not detect an unreadable zero-page PDF.
    if (requireNamespace("qpdf", quietly = TRUE)) {
      pages <- qpdf::pdf_length(pdf)
      stopifnot(pages > 0L)
      if (length(samples) == 1L) stopifnot(pages == if (length(references)) 4L else 1L)
    }
    summary <- readr::read_tsv(file.path(outdir, "representation_summary.tsv"), show_col_types = FALSE)
    stopifnot(nrow(summary) == length(references), setequal(summary$sample_id, references),
      all(summary$n_guides == n_guides),
      all(summary$total_reads == vapply(summary$sample_id, function(s) sum(input$count[input$sample_id == s]), numeric(1))),
      all(summary$fold_coverage == round(as.numeric(summary$total_reads) / as.numeric(summary$n_guides), 2)))
    if (zero) stopifnot(all(is.na(summary$gini_index)), all(summary$total_reads == 0))
    titles <- vapply(plots, function(x) if (is.null(x$labels$title)) "" else x$labels$title, character(1))
    stopifnot(sum(titles == "PCA of VST-transformed guide counts") == expected_pca)
    waterfalls <- plots[grepl("Guide representation waterfall", titles)]
    distributions <- plots[grepl("Guide count distribution", titles)]
    representation_plots <- plots[grepl("Guide representation waterfall|Guide count distribution|Gini index|Sequencing depth", titles)]
    stopifnot(all(vapply(representation_plots,
      function(x) all(x$data$sample_id %in% references), logical(1))))
    represented <- unlist(lapply(waterfalls, function(x) unique(x$data$sample_id)))
    stopifnot(setequal(represented, references), length(distributions) == as.integer(length(references) > 0L))
    for (plot in waterfalls) {
      stopifnot(all(is.finite(plot$data$log2_count)), all(is.finite(plot$data$log10_count)),
                all(is.finite(plot$data$threshold_5pct)))
      for (sample in unique(plot$data$sample_id)) {
        observed <- plot$data[plot$data$sample_id == sample, ]
        raw <- input$count[input$sample_id == sample]
        expected <- sort(raw / max(sum(raw), 1) * 1e6, decreasing = TRUE)
        stopifnot(nrow(observed) == n_guides,
          isTRUE(all.equal(observed$count, sort(raw, decreasing = TRUE))),
          isTRUE(all.equal(observed$normalized_count, expected)),
          isTRUE(all.equal(observed$log10_count, log10(sort(raw, decreasing = TRUE) + 1))),
          isTRUE(all.equal(observed$log2_count, log2(expected + 1))))
      }
    }
  }
  check_case("one-reference", "s1")
  check_case("one-non-reference", "s3")
  check_case("package-one-reference", "s1", package_dispatch = TRUE)
  check_case("package-one-non-reference", "s3", package_dispatch = TRUE)
  check_case("package-two-replicates", c("s1", "s2"), package_dispatch = TRUE)
  check_case("one-zero-count-sample", "s1", zero = TRUE)
  check_case("one-sample-without-type", "s1", missing_type = TRUE)
  check_case("two-replicates", c("s1", "s2"))
  check_case("three-samples", c("s1", "s2", "s3"), expected_pca = 1L)
  check_case("four-samples", paste0("s", 1:4), expected_pca = 2L)

  # Gini arithmetic must not overflow on integer guide counts/large read totals.
  high_counts <- data.frame(sample_id = "high-depth", guide_id = paste0("g", 1:4),
    count = as.integer(c(0, 0, 1e9, 1e9)))
  plot_env$replicates_qc(high_counts, data.frame(sample_id = "high-depth", type = "reference"),
    file.path(root, "high-depth"))
  high_summary <- readr::read_tsv(file.path(root, "high-depth", "representation_summary.tsv"), show_col_types = FALSE)
  stopifnot(high_summary$gini_index == 0.5, high_summary$total_reads == 2e9)

  # Library files define complete guide sets; Pool columns and sample tags are ignored.
  shared <- data.frame(guide_id = c("g1", "g2", "g3", "g4", "g1", "g5", "g6"),
    library_id = c(rep("A", 4), rep("B", 3)), Pool = c("P_1", "P_1", "P_2", "P_2", "all", "all", "all"))
  metadata <- data.frame(sample_id = c("A_P1_r1", "A_P1_r2", "A_P2_r1", "A_P2_r2", "B_r1", "B_r2"),
    library_id = c(rep("A", 4), rep("B", 2)), condition = "same-condition",
    type = "reference", replicate = rep(1:2, 3))
  library_counts <- dplyr::bind_rows(lapply(metadata$sample_id, function(s) {
    if (startsWith(s, "A")) {
      data.frame(sample_id = s, guide_id = paste0("g", 1:4), count = c(0, 4, 2, 2))
    } else data.frame(sample_id = s, guide_id = c("g1", "g5", "g6"), count = 2)
  }))
  comparisons <- list()
  compare <- plot_env$plot_library_replicate_qc
  plot_env$plot_library_replicate_qc <- function(counts, pheno, library_label, ...) {
    comparisons[[length(comparisons) + 1L]] <<- list(counts = counts, pheno = pheno, label = library_label)
    compare(counts, pheno, library_label, ...)
  }
  plots <- list()
  outdir <- file.path(root, "multiple-libraries")
  plot_env$replicates_qc(library_counts, metadata, outdir, features = shared)
  stopifnot(length(list.files(outdir, pattern = "[.]pdf$", recursive = TRUE)) == 1L,
    length(comparisons) == 2L,
    all(vapply(comparisons, function(x) length(unique(x$pheno$library_id)) == 1L, logical(1))),
    setequal(vapply(comparisons, function(x) nrow(x$pheno), integer(1)), c(4L, 2L)))
  summary <- readr::read_tsv(file.path(outdir, "representation_summary.tsv"), show_col_types = FALSE)
  stopifnot(nrow(summary) == 6L, all(summary$n_guides == c(4, 4, 4, 4, 3, 3)),
    isTRUE(all.equal(summary$gini_index, c(0.38, 0.38, 0.38, 0.38, 0, 0), tolerance = 1e-12)),
    all(summary$total_reads == c(8, 8, 8, 8, 6, 6)), all(summary$fold_coverage == 2),
    all(summary$pct_library_below_threshold == c(25, 25, 25, 25, 0, 0)))
  titles <- vapply(plots, function(x) x$labels$title, character(1))
  waterfall <- plots[[which(titles == "Guide representation waterfall")]]
  stopifnot(setequal(unique(waterfall$data$library_id), c("A", "B")), nrow(waterfall$data) == 22L,
    any(grepl("Gini", vapply(plots, function(x) x$labels$title, character(1)))))
  if (requireNamespace("qpdf", quietly = TRUE)) stopifnot(qpdf::pdf_length(file.path(outdir, "replicates_qc.pdf")) >= 4L)
  formatted <- readr::read_tsv(file.path(outdir, "representation_summary.tsv"),
    col_types = readr::cols(.default = readr::col_character()))
  for (column in c("median_count", "threshold_5pct", "pct_library_below_threshold", "gini_index", "fold_coverage")) {
    stopifnot(all(grepl("^[0-9]+[.][0-9]{2}$", stats::na.omit(formatted[[column]]))))
  }
  gini_plot <- plots[[which(grepl("^Gini index", titles))]]
  stopifnot(all(gini_plot$data$gini_index[gini_plot$data$library_id == "A"] == 0.375))
  stopifnot(!"subpool" %in% names(summary))
  # Renaming a sample must not trigger pool inference or change guide selection.
  metadata_single <- metadata[1, ]
  metadata_single$sample_id <- "A_unknown"
  fallback <- library_counts[library_counts$sample_id == "A_P1_r1", ]
  fallback$sample_id <- "A_unknown"
  warnings <- character()
  withCallingHandlers(plot_env$replicates_qc(fallback, metadata_single,
    file.path(root, "renamed-sample"), features = shared), warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  summary <- readr::read_tsv(file.path(root, "renamed-sample", "representation_summary.tsv"), show_col_types = FALSE)
  stopifnot(!any(grepl("pool", warnings, ignore.case = TRUE)), summary$n_guides == 4L,
    summary$gini_index == 0.38)
  plot_env$plot_library_replicate_qc <- compare

  # A plotting failure must preserve the previous valid report, close the
  # graphics device, and remove its incomplete temporary PDF.
  outdir <- file.path(root, "one-reference")
  pdf <- file.path(outdir, "replicates_qc.pdf")
  previous <- readBin(pdf, "raw", n = file.size(pdf))
  before <- grDevices::dev.list()
  plot_env$print <- function(...) stop("Intentional plotting failure")
  error <- tryCatch(plot_env$replicates_qc(counts[counts$sample_id == "s1", ],
    pheno[pheno$sample_id == "s1", ], outdir), error = identity)
  stopifnot(inherits(error, "error"), grepl("Intentional plotting failure", conditionMessage(error)),
    identical(grDevices::dev.list(), before),
    identical(readBin(pdf, "raw", n = file.size(pdf)), previous),
    !any(startsWith(list.files(outdir, all.files = TRUE), ".replicates_qc-")))
}
run_sample_qc_tests()
cat("Sample QC PDF regression tests passed.\n")
