# Run from the package directory: Rscript tests/missing-inputs.R
# Exercise real parsers/joins/exports; substitute the Excel reader and expensive QC.
suppressPackageStartupMessages(library(magrittr))
sources <- c("tidy_project", "tidy_features", "tidy_counts", "tidy_contrasts",
             "tidy_gene_stats", "tidy_guide_stats", "contrast_to_sample",
             "make_output_tables", "scale_essentialome")
if (file.exists(file.path("R", "tidy_project.R"))) {
  for (name in sources) source(file.path("R", paste0(name, ".R")))
} else {
  # R CMD check runs tests against the installed package.
  for (name in c(sources, "format_direction", "read_gene_stats_file")) {
    fn <- getFromNamespace(name, "screenproject")
    environment(fn) <- globalenv()
    assign(name, fn)
  }
}

run_tests <- function() {
  root <- tempfile("missing-inputs-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  write_tsv <- function(x, name) {
    path <- file.path(root, name)
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    readr::write_tsv(x, path)
    path
  }
  paths <- list(
    pheno = write_tsv(data.frame(sample_id = c("s1", "s2"),
      type = c("reference", "dropout"), library_id = "lib", cellline_name = "cell",
      tissue_name = "tissue", tissue_context = "context", species = "human"), "pheno.tsv"),
    features = write_tsv(data.frame(id = c("g1", "g2"), group = c("ENSG1", "ENSG2"),
      sequence = c("AAAA", "CCCC"), symbol = c("A", "B"), entrez_id = c("1", "2")), "features.tsv"),
    counts = write_tsv(data.frame(id = c("g1", "g2"), group = c("ENSG1", "ENSG2"),
      s1 = c(100, 200), s2 = c(50, 300)), "counts.tsv"),
    contrasts = write_tsv(data.frame(name = "a_b_c", control = "s1", treatment = "s2",
      output_table_name = "test"), "contrasts.tsv")
  )
  essentialome <- write_tsv(data.frame(entrez_id = c("ENSG1", "ENSG2"),
    class = c("essential", "nonessential")), "essentialome.tsv")
  gene <- data.frame(group = c("ENSG1", "ENSG2"), guides = 1L, guides_good = 1L,
                     lfc = c(-1, 1), score = 0.2, p = 0.1, fdr = 0.2)
  gene_paths <- c(write_tsv(gene, "results/a_b_c/genes_neg_stats.txt"),
                  write_tsv(gene, "results/a_b_c/genes_pos_stats.txt"))
  guide <- data.frame(id = c("g1", "g2"), group = c("ENSG1", "ENSG2"),
    control_count = c("100", "200"), treatment_count = c("50", "300"),
    skip1 = 0, skip2 = 0, control_var = 1, adjusted_var = 1, lfc = c(-1, 1),
    skip3 = 0, skip4 = 0, skip5 = 0, p_twosided = 0.1, fdr = 0.2)
  guide_path <- write_tsv(guide, "results/a_b_c/guides_stats.txt")
  # All combinations, including statistics with only one level present.
  combinations <- expand.grid(rep(list(c(FALSE, TRUE)), 6))
  for (scaling in c(0, 1)) {
    for (i in seq_len(nrow(combinations))) {
      available <- as.logical(combinations[i, ])
      for (path in gene_paths) if (available[5]) readr::write_tsv(gene, path) else unlink(path)
      if (available[6]) readr::write_tsv(guide, guide_path) else unlink(guide_path)
      args <- lapply(seq_along(paths), function(j) if (available[j]) paths[[j]] else paste0(paths[[j]], ".missing"))
      names(args) <- names(paths)
      out <- file.path(root, paste0("out-", scaling, "-", i))
      qc_calls <<- 0L
      do.call(tidy_project, c(args, list(stats = file.path(root, "results"), outdir = out,
        essentialome = essentialome, keep_original_guide_id = TRUE,
        calc_scaled_LFCs_essentialome = scaling, calc_qc_metrics_essentialome = scaling)))
      expected <- c(paste0(names(paths), ".rda"), "gene.stats.rda", "guide.stats.rda")[available]
      stopifnot(setequal(list.files(file.path(out, "data")), expected),
                qc_calls == as.integer(available[1] && available[3]))
      if (available[3]) {
        saved <- new.env()
        load(file.path(out, "data", "counts.rda"), saved)
        stopifnot(nrow(saved$counts) == 4,
          setequal(saved$counts$gene_id, if (available[2]) c("1", "2") else c("ENSG1", "ENSG2")))
      }
      # Verify merged exports with missing counts, phenotype, or either statistics level.
      if (available[2] && available[4] && (available[5] || available[6])) {
        saved <- new.env()
        for (file in expected) load(file.path(out, "data", file), saved)
        get_data <- function(name) if (exists(name, saved, inherits = FALSE)) saved[[name]] else NULL
        merged <- file.path(out, "merged")
        make_output_tables(get_data("pheno"), get_data("features"), get_data("contrasts"),
          get_data("gene.stats"), get_data("guide.stats"), NULL, FALSE, merged)
        stopifnot(file.exists(file.path(merged, "merged_gene_stats_test.txt")) == available[5],
                  file.exists(file.path(merged, "merged_guide_stats_test.txt")) == available[6])
      }
    }
  }
  # Empty feature_var preserves gene IDs throughout packaging and merged exports.
  for (feature_column in list("", NULL, "  ")) {
    out <- tempfile("original-ids-", tmpdir = root)
    do.call(tidy_project, c(paths, list(stats = file.path(root, "results"), outdir = out,
      feature_var = feature_column, keep_original_guide_id = TRUE,
      essentialome = file.path(root, "unused-essentialome.tsv"),
      make_merged_output_tables = 1, calc_qc_metrics_essentialome = 0,
      calc_scaled_LFCs_essentialome = 0, run_replicates_qc = 0)))
    saved <- new.env()
    for (name in c("features", "counts", "gene.stats", "guide.stats")) {
      load(file.path(out, "data", paste0(name, ".rda")), saved)
      stopifnot(setequal(saved[[name]]$gene_id, c("ENSG1", "ENSG2")))
      if (name != "gene.stats") stopifnot(setequal(saved[[name]]$guide_id, c("g1", "g2")))
    }
    for (file in c("merged_gene_stats_test.txt", "merged_guide_stats_test.txt",
                   "counts_median_normalized.txt", "counts_per_million_normalized.txt")) {
      table <- readr::read_tsv(file.path(out, "merged_tables", file), show_col_types = FALSE)
      stopifnot(nrow(table) == 2L)
    }
  }
  error <- tryCatch(tidy_project(feature_var = ""), error = identity)
  stopifnot(inherits(error, "error"), grepl("non-empty feature_var", conditionMessage(error)))
  # Shared guide IDs remain separate by library, with sample-derived count links.
  test_multiple_inputs <- function() {
    project <- file.path(root, "multiple")
    library_a <- readr::read_tsv(paths$features, show_col_types = FALSE)
    library_a$id <- c("001", "g2")
    library_a$library_id <- "A"
    library_b <- library_a
    library_b$library_id <- "B"
    library_b$id[2] <- "g3"
    library_b$group <- c("ENSG9", "ENSG3")
    library_b$entrez_id <- c(9, 3)
    library_paths <- c(
      write_tsv(library_a, "multiple/02_processed/library/a.txt"),
      write_tsv(library_b, "multiple/02_processed/library/b.txt"))
    counts_a <- readr::read_tsv(paths$counts, show_col_types = FALSE)
    counts_a$id <- library_a$id
    counts_b <- counts_a
    counts_b$id <- library_b$id
    counts_b$group <- library_b$group
    names(counts_b)[3:4] <- c("s3", "s4")
    count_paths <- c(
      write_tsv(counts_a, "multiple/02_processed/results/counts/a/counts_mageck.txt"),
      write_tsv(counts_b, "multiple/02_processed/results/counts/b/counts_mageck.txt"))
    metadata <- data.frame(sample_id = paste0("s", 1:4), library_id = c("A", "A", "B", "B"))
    metadata_path <- write_tsv(metadata, "multiple/pheno.tsv")
    previous <- getwd()
    on.exit(setwd(previous))
    setwd(project)
    options <- list(pheno = metadata_path, contrasts = NULL, stats = NULL,
      counts = "02_processed/results/counts/*/counts_mageck.txt",
      feature_var = "", keep_original_guide_id = TRUE,
      calc_qc_metrics_essentialome = 0, calc_scaled_LFCs_essentialome = 0,
      run_replicates_qc = 1, make_merged_output_tables = 1)
    qc_calls <<- 0L
    do.call(tidy_project, c(options, list(outdir = "default-output")))
    stopifnot(qc_calls == 1L)
    check_output <- function(outdir, feature_rows = 4L, count_rows = 8L) {
      saved <- new.env()
      load(file.path(outdir, "data", "features.rda"), saved)
      load(file.path(outdir, "data", "counts.rda"), saved)
      stopifnot(nrow(saved$features) == feature_rows, nrow(saved$counts) == count_rows,
        sum(saved$features$guide_id == "001") == feature_rows - 2L,
        setequal(saved$features$library_id, c("A", "B")),
        !"library_id" %in% names(saved$counts),
        sum(saved$counts$guide_id == "001" & saved$counts$sample_id %in% c("s3", "s4")) == 2L)
      saved
    }
    saved <- check_output("default-output")
    for (id in c("A", "B")) stopifnot(file.exists(file.path("default-output", "merged_tables",
      paste0("library_", id), "counts_median_normalized.txt")))
    # One-sample libraries still normalize and receive applicable sample QC.
    single_paths <- c(
      write_tsv(counts_a[c("id", "group", "s1")], "multiple/single/a.txt"),
      write_tsv(counts_b[c("id", "group", "s3")], "multiple/single/b.txt"))
    qc_calls <<- 0L
    do.call(tidy_project, utils::modifyList(options, list(counts = single_paths, outdir = "single-output")))
    stopifnot(qc_calls == 1L)
    single_saved <- new.env()
    load(file.path("single-output", "data", "counts.rda"), single_saved)
    stopifnot(nrow(single_saved$counts) == 4L, !"library_id" %in% names(single_saved$counts))
    for (id in c("A", "B")) {
      normalized <- readr::read_tsv(file.path("single-output", "merged_tables",
        paste0("library_", id), "counts_median_normalized.txt"), show_col_types = FALSE)
      sample <- if (id == "A") "s1" else "s3"
      stopifnot(nrow(normalized) == 2L, identical(names(normalized), c("guide_id", "gene_id", sample)),
                all(normalized[[sample]] == c(101, 201)))
    }
    # Gene ID conversion must join a shared guide only to its own library.
    remapped_options <- options
    remapped_options$feature_var <- "entrez_id"
    remapped_options$make_merged_output_tables <- 0
    do.call(tidy_project, c(remapped_options, list(outdir = "remapped-output")))
    remapped <- check_output("remapped-output")
    stopifnot(all(remapped$counts$gene_id[remapped$counts$guide_id == "001" & remapped$counts$sample_id %in% c("s1", "s2")] == "1"),
              all(remapped$counts$gene_id[remapped$counts$guide_id == "001" & remapped$counts$sample_id %in% c("s3", "s4")] == "9"))
    # Shared IDs also stay separate in per-library merged statistics.
    contrast_data <- data.frame(contrast_id = c("cA", "cB"), library_id = c("A", "B"),
      output_table_name = "test", type = "dropout")
    gene_data <- data.frame(contrast_id = c("cA", "cB"), gene_id = c("1", "9"),
      library_id = c("A", "B"), lfc = -1)
    guide_data <- gene_data
    guide_data$guide_id <- "001"
    guide_data$control_count <- 100
    guide_data$treatment_count <- 50
    make_output_tables(NULL, remapped$features, contrast_data, gene_data, guide_data,
      NULL, FALSE, "merged-stats")
    for (id in c("A", "B")) {
      table <- readr::read_tsv(file.path("merged-stats", paste0("library_", id),
        "merged_guide_stats_test.txt"), show_col_types = FALSE,
        col_types = readr::cols(guide_id = readr::col_character()))
      stopifnot(nrow(table) == 1L, table$guide_id == "001")
    }
    # Input path aliases do not reread a file; rows inside separate files survive.
    do.call(tidy_project, utils::modifyList(options, list(features = c(library_paths, library_paths[1], "missing-library.txt"),
      counts = c(count_paths, count_paths[1], "missing-counts.txt"), outdir = "vector-output")))
    check_output("vector-output")
    write_tsv(library_a[1, ], "multiple/02_processed/library/shared-copy.txt")
    write_tsv(counts_a, "multiple/02_processed/results/counts/copy/counts_mageck.txt")
    do.call(tidy_project, c(options, list(outdir = "all-rows-output")))
    check_output("all-rows-output", feature_rows = 5L, count_rows = 12L)
    stopifnot(!file.exists(file.path("all-rows-output", "merged_tables", "library_A", "counts_median_normalized.txt")))
    # Different mappings are allowed across libraries, but ambiguous within one library.
    library_b$library_id <- "A"
    readr::write_tsv(library_b, library_paths[2])
    error <- tryCatch(do.call(tidy_project, c(options, list(outdir = "conflict-output"))), error = identity)
    stopifnot(inherits(error, "error"), grepl("conflicting annotations", conditionMessage(error)))
  }
  test_multiple_inputs()
  # NULL paths and requested optional steps must also finish without their inputs.
  tidy_project(pheno = NULL, features = NULL, counts = NULL, contrasts = NULL,
    stats = NULL, outdir = file.path(root, "empty"), make_merged_output_tables = 1,
    calc_improved_geneLFC = 1, add_own_gene_statistics = 1, add_own_guide_statistics = 1,
    calc_scaled_LFCs_ctrl_genes = 1, add_homolog_GI_scores = 1,
    add_guide_analysis_chromosomal_position = 1)
  stopifnot(length(list.files(file.path(root, "empty", "data"))) == 0L)
  # Counts normalization can run without any metadata or statistics.
  count_data <- tidy_counts(paths$counts)
  normalized <- file.path(root, "normalized")
  make_output_tables(NULL, NULL, NULL, NULL, NULL, count_data, FALSE, normalized)
  stopifnot(all(file.exists(file.path(normalized, c("counts_median_normalized.txt",
                                                   "counts_per_million_normalized.txt")))))
  message("Passed all 64 availability combinations with scaling enabled and disabled, partial merged exports, NULL inputs and independent counts normalization.")
}
tidy_pheno <- function(path) readr::read_tsv(path, show_col_types = FALSE)
replicates_qc <- function(counts, pheno, outdir, features = NULL) {
  stopifnot(!is.null(counts), !is.null(pheno))
  qc_calls <<- qc_calls + 1L
}
# Keep metric computation independent of optional ModelMetrics availability.
quality_metrics <- function(df, essentialome, group_var, value_var) {
  dplyr::distinct(df, contrast_id) %>%
    dplyr::mutate(auc = 1, ssmd = 2, dynamic_range = 2,
                  average_lfc_essentials = -1, average_lfc_nonessentials = 1)
}
suppressMessages(run_tests())
cat("Missing-input regression tests passed.\n")
