#' Sample and Replicate QC Report
#'
#' Writes one replicates_qc.pdf and representation_summary.tsv. Representation
#' waterfalls, distributions, Gini, sequencing depth and coverage combine samples
#' across libraries for samples with type == "reference" only. Summary decimal
#' values are written to two decimal places. PCA, correlations, replicate
#' scatterplots and dropout Venn
#' diagrams compare samples only within a library.
#' Waterfalls use log10(raw count + pseudocount), with a threshold of 5% of the
#' sample median and Gini/below-threshold annotations. Gini is undefined for
#' all-zero samples. Distributions and scatterplots use log2(CPM + pseudocount).
#'
#' @param counts Long raw counts with guide_id, sample_id and count.
#' @param pheno Sample metadata with sample_id and preferably library_id,
#'   condition, type and replicate. Only type == "reference" is included in
#'   guide-representation plots and the summary TSV.
#' @param outdir Output directory for the report and representation summary.
#' @param pseudocount Positive pseudocount for log count plots (default 1).
#' @param features Optional feature table with guide_id and library_id. Each
#'   library file defines its full guide set; Pool annotations are ignored.
#' @importFrom magrittr "%>%"
#' @export
replicates_qc <- function(counts, pheno, outdir, pseudocount = 1, features = NULL) {
  suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(ggrepel)
    library(pheatmap)
    library(RColorBrewer)
    library(DESeq2)
    library(VennDiagram)
    library(gridExtra)
    library(grid)
  })
  futile.logger::flog.threshold(futile.logger::ERROR, name = "VennDiagramLogger")
  if (!is.numeric(pseudocount) || length(pseudocount) != 1L ||
      !is.finite(pseudocount) || pseudocount <= 0) stop("pseudocount must be positive.")
  counts <- as.data.frame(counts)
  pheno <- unique(as.data.frame(pheno))
  stopifnot(all(c("guide_id", "sample_id", "count") %in% names(counts)),
            "sample_id" %in% names(pheno))
  if (!nrow(counts)) {
    message("Skipping sample QC: no guide counts are available.")
    return(invisible(NULL))
  }
  counts$guide_id <- as.character(counts$guide_id)
  counts$sample_id <- as.character(counts$sample_id)
  pheno$sample_id <- as.character(pheno$sample_id)
  if (anyNA(counts$sample_id) || anyNA(counts$guide_id) || anyDuplicated(pheno$sample_id)) {
    stop("QC needs non-missing guide/sample IDs and one metadata row per sample_id.")
  }
  if (!is.numeric(counts$count) || any(!is.finite(counts$count) | counts$count < 0)) {
    stop("QC counts must be finite, non-negative numbers.")
  }
  if (!all(unique(counts$sample_id) %in% pheno$sample_id)) {
    stop("All count sample IDs must be present in pheno.")
  }
  duplicate_samples <- unique(counts$sample_id[
    duplicated(counts[c("sample_id", "guide_id")]) |
      duplicated(counts[c("sample_id", "guide_id")], fromLast = TRUE)])
  if (length(duplicate_samples)) {
    message("Skipping QC for samples with repeated guide/count observations: ",
            paste(duplicate_samples, collapse = ", "), ". Raw rows remain in counts.rda.")
    counts <- counts[!counts$sample_id %in% duplicate_samples, , drop = FALSE]
  }
  if (!nrow(counts)) return(invisible(NULL))
  pheno <- pheno[match(unique(counts$sample_id), pheno$sample_id), , drop = FALSE]
  if (!"library_id" %in% names(pheno)) {
    pheno$library_id <- if ("library_id" %in% names(counts)) {
      vapply(pheno$sample_id, function(s) {
        ids <- unique(stats::na.omit(as.character(counts$library_id[counts$sample_id == s])))
        if (length(ids) > 1L) stop("A sample cannot belong to multiple libraries: ", s)
        if (length(ids)) ids else "(unspecified library)"
      }, character(1))
    } else "(unspecified library)"
  }
  pheno$library_id <- as.character(pheno$library_id)
  pheno$library_id[is.na(pheno$library_id) | !nzchar(pheno$library_id)] <- "(unspecified library)"
  if (!"condition" %in% names(pheno)) pheno$condition <- pheno$sample_id
  pheno$condition <- as.character(pheno$condition)
  pheno$condition[is.na(pheno$condition)] <- "(missing condition)"
  if (!"replicate" %in% names(pheno)) pheno$replicate <- pheno$sample_id
  if (!is.null(features)) {
    features <- as.data.frame(features)
    if (!"guide_id" %in% names(features) && "id" %in% names(features)) features$guide_id <- features$id
    if (!"guide_id" %in% names(features)) stop("features needs a guide_id column.")
  }

  gini_index <- function(x) {
    # Counts are often integers; weighted sums and n * total reads can exceed
    # R's integer range even for modest libraries.
    x <- sort(as.numeric(x[!is.na(x)]))
    n <- length(x)
    if (!n || sum(x) == 0) return(NA_real_)
    2 * sum(seq_len(n) * x) / (n * sum(x)) - (n + 1) / n
  }
  wrap_sample_label <- function(label) {
    starts <- seq.int(1L, max(1L, nchar(label)), by = 55L)
    paste(substring(label, starts, starts + 54L), collapse = "\n")
  }
  sample_tables <- list()
  summaries <- list()
  for (i in seq_len(nrow(pheno))) {
    sample <- pheno$sample_id[i]
    library <- pheno$library_id[i]
    data <- counts[counts$sample_id == sample, c("sample_id", "guide_id", "count"), drop = FALSE]
    lib <- features
    if (!is.null(lib) && "library_id" %in% names(lib)) {
      lib <- lib[!is.na(lib$library_id) & as.character(lib$library_id) == library, , drop = FALSE]
    } else if (!is.null(lib) && length(unique(pheno$library_id)) > 1L) {
      lib <- NULL
    }
    if (!is.null(lib) && nrow(lib)) {
      data <- data[data$guide_id %in% lib$guide_id, , drop = FALSE]
    }
    if (!nrow(data)) {
      message("Skipping QC for ", sample, ": no counts match the relevant library guides.")
      next
    }
    data <- data[order(data$count, decreasing = TRUE), , drop = FALSE]
    data$library_id <- library
    data$rank <- seq_len(nrow(data))
    data$n_guides <- nrow(data)
    data$cumulative_fraction <- data$rank / nrow(data)
    data$median_count <- median(data$count)
    data$threshold_5pct <- 0.05 * data$median_count
    data$below_threshold <- data$count < data$threshold_5pct
    data$threshold_label <- ifelse(data$below_threshold, "< 5% of median count", ">= 5% of median count")
    data$normalized_count <- data$count / max(sum(data$count), 1) * 1e6
    data$log2_count <- log2(data$normalized_count + pseudocount)
    data$log10_count <- log10(data$count + pseudocount)
    data$sample_label <- paste0(wrap_sample_label(sample), "\n",
      wrap_sample_label(paste0("Library: ", library)))
    sample_tables[[sample]] <- data
    summaries[[sample]] <- data.frame(sample_id = sample, library_id = library,
      n_guides = nrow(data), median_count = median(data$count),
      threshold_5pct = 0.05 * median(data$count), n_guides_below_threshold = sum(data$below_threshold),
      pct_library_below_threshold = 100 * mean(data$below_threshold), gini_index = gini_index(data$count),
      total_reads = sum(data$count), fold_coverage = sum(data$count) / nrow(data),
      sample_label = data$sample_label[1])
  }
  if (!length(sample_tables)) return(invisible(NULL))
  qc_counts <- dplyr::bind_rows(sample_tables)
  all_summaries <- dplyr::bind_rows(summaries)
  pheno <- pheno[pheno$sample_id %in% all_summaries$sample_id, , drop = FALSE]
  reference_samples <- if ("type" %in% names(pheno)) {
    pheno$sample_id[pheno$type %in% "reference"]
  } else character()
  representation <- qc_counts[qc_counts$sample_id %in% reference_samples, , drop = FALSE]
  summary_table <- all_summaries[all_summaries$sample_id %in% reference_samples, , drop = FALSE]

  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  out_pdf <- file.path(outdir, "replicates_qc.pdf")
  temp_pdf <- tempfile(".replicates_qc-", tmpdir = outdir, fileext = ".pdf")
  temp_summary <- tempfile(".representation-", tmpdir = outdir, fileext = ".tsv")
  on.exit(unlink(c(temp_pdf, temp_summary)), add = TRUE)
  grDevices::pdf(temp_pdf, width = 16, height = 12)
  pdf_device <- grDevices::dev.cur()
  on.exit({
    if (pdf_device %in% grDevices::dev.list()) grDevices::dev.off(pdf_device)
  }, add = TRUE, after = FALSE)
  plot_count <- 0L
  print_plot <- function(plot) {
    print(plot)
    plot_count <<- plot_count + 1L
  }
  page_title <- function(title, page, pages) {
    if (pages > 1L) paste0(title, " (page ", page, "/", pages, ")") else title
  }
  library_names <- sort(unique(pheno$library_id))
  library_colors <- stats::setNames(scales::hue_pal()(length(library_names)), library_names)
  library_scale <- scale_fill_manual(values = library_colors, limits = library_names, drop = FALSE)
  # Library names are already included in each sample label; avoid a large
  # redundant legend shrinking the combined distribution and summary panels.
  library_theme <- theme(legend.position = "none", axis.text.y = element_text(size = 8))
  if (!length(reference_samples)) {
    message("Skipping guide representation QC: no samples have type == 'reference'.")
    print_plot(
      ggplot() + annotate("text", x = 0, y = 0,
        label = "No reference samples available for guide representation QC.\nSamples must have type == 'reference' in pheno.", size = 5) +
        theme_void() + theme(plot.background = element_rect(fill = "white", color = NA))
    )
  }
  # Combined panels remain readable as sample counts grow.
  sample_pages <- split(summary_table$sample_id, ceiling(seq_len(nrow(summary_table)) / 6L))
  for (page in seq_along(sample_pages)) {
    samples <- sample_pages[[page]]
    data <- representation[representation$sample_id %in% samples, , drop = FALSE]
    labels <- summary_table[summary_table$sample_id %in% samples, , drop = FALSE]
    labels$label <- sprintf("%.1f%% (%d sgRNAs) of library < threshold\nGini = %.3f",
      labels$pct_library_below_threshold, labels$n_guides_below_threshold, labels$gini_index)
    threshold <- unique(data[c("sample_label", "threshold_5pct")])
    print_plot(
      ggplot(data, aes(fill = threshold_label, color = threshold_label)) +
        geom_rect(aes(xmin = (rank - 1) / n_guides, xmax = cumulative_fraction,
                      ymin = 0, ymax = log10_count), linewidth = 0) +
        geom_hline(data = threshold, aes(yintercept = log10(threshold_5pct + pseudocount)),
                   linetype = "dashed", color = "black") +
        geom_text(data = labels, aes(x = 0.5, y = Inf, label = label),
                  inherit.aes = FALSE, vjust = 1.2, size = 3) +
        scale_fill_manual(values = c("< 5% of median count" = "#D55E00", ">= 5% of median count" = "#0072B2")) +
        scale_color_manual(values = c("< 5% of median count" = "#D55E00", ">= 5% of median count" = "#0072B2")) +
        facet_wrap(~sample_label, ncol = 2, scales = "free_y") +
        scale_x_continuous(breaks = c(0.25, 0.5, 0.75, 1)) +
        labs(title = page_title("Guide representation waterfall", page, length(sample_pages)),
          x = "Cumulative fraction of guides", y = paste0("log10(count + ", pseudocount, ")"),
          fill = "Representation threshold", color = "Representation threshold") +
        theme_classic() + theme(legend.position = "bottom")
    )
  }
  paginate_sample_labels <- function(samples, max_samples = 20L) {
    labels <- summary_table$sample_label[match(samples, summary_table$sample_id)]
    heights <- lengths(strsplit(labels, "\n", fixed = TRUE)) + 1L
    pages <- integer(length(samples))
    page <- 1L
    used_lines <- 0L
    used_samples <- 0L
    for (i in seq_along(samples)) {
      if (used_samples > 0L && (used_lines + heights[i] > 60L || used_samples >= max_samples)) {
        page <- page + 1L
        used_lines <- used_samples <- 0L
      }
      pages[i] <- page
      used_lines <- used_lines + heights[i]
      used_samples <- used_samples + 1L
    }
    split(samples, pages)
  }
  distribution_pages <- paginate_sample_labels(summary_table$sample_id)
  for (page in seq_along(distribution_pages)) {
    data <- representation[representation$sample_id %in% distribution_pages[[page]], , drop = FALSE]
    data$sample_label <- factor(data$sample_label, levels = rev(unique(data$sample_label)))
    print_plot(
      ggplot(data, aes(x = log2_count, y = sample_label, fill = library_id)) +
        geom_violin(scale = "width", color = "grey30") +
        geom_boxplot(width = 0.15, outlier.shape = NA, color = "red", fill = NA) +
        library_scale + labs(title = page_title("Guide count distribution", page, length(distribution_pages)),
          x = paste0("log2(CPM + ", pseudocount, ")"), y = NULL, fill = "Library") +
        theme_classic() + library_theme
    )
  }
  gini_order <- summary_table$sample_id[order(summary_table$gini_index, na.last = TRUE)]
  metric_pages <- paginate_sample_labels(gini_order)
  for (page in seq_along(metric_pages)) {
    data <- summary_table[match(metric_pages[[page]], summary_table$sample_id), , drop = FALSE]
    data$sample_label <- factor(data$sample_label, levels = rev(data$sample_label))
    print_plot(
      ggplot(data, aes(x = gini_index, y = sample_label, fill = library_id)) +
        geom_col(data = data[is.finite(data$gini_index), , drop = FALSE]) +
        geom_text(data = data[!is.finite(data$gini_index), , drop = FALSE],
                  aes(x = 0, label = "Undefined (zero reads)"), hjust = 0, inherit.aes = TRUE) +
        library_scale + scale_x_continuous(limits = c(0, 1)) + scale_y_discrete(drop = FALSE) +
        labs(title = page_title("Gini index of library representation per sample", page, length(metric_pages)),
             x = "Gini index", y = NULL, fill = "Library") + theme_classic() + library_theme
    )
    depth <- rbind(
      transform(data, value = total_reads, metric_label = "Sequencing depth (total reads)"),
      transform(data, value = fold_coverage, metric_label = "Library coverage (reads / sgRNA)"))
    print_plot(
      ggplot(depth, aes(x = value, y = sample_label, fill = library_id)) +
        geom_col() + facet_wrap(~metric_label, scales = "free_x", nrow = 1) + library_scale +
        labs(title = page_title("Sequencing depth and library coverage per sample", page, length(metric_pages)),
             x = NULL, y = NULL, fill = "Library") + theme_classic() + library_theme
    )
  }

  condition_names <- sort(unique(pheno$condition))
  condition_colors <- stats::setNames(scales::hue_pal()(length(condition_names)), condition_names)
  groups <- split(seq_len(nrow(pheno)), pheno$library_id)
  for (group in groups) {
    metadata <- pheno[group, , drop = FALSE]
    samples <- metadata$sample_id
    label <- paste0("Library: ", metadata$library_id[1])
    plot_library_replicate_qc(qc_counts[qc_counts$sample_id %in% samples, , drop = FALSE],
      metadata, label, pseudocount, print_plot, condition_colors)
  }
  grDevices::dev.off(pdf_device)
  if (!plot_count) stop("No sample QC plots were generated; the final PDF was not replaced.")
  # Retain full precision for calculations and plots; format only the TSV.
  output_summary <- summary_table[setdiff(names(summary_table), "sample_label")]
  decimal_columns <- c("median_count", "threshold_5pct", "pct_library_below_threshold",
                       "gini_index", "fold_coverage")
  for (column in decimal_columns) {
    values <- output_summary[[column]]
    output_summary[[column]] <- ifelse(is.na(values), NA_character_,
      formatC(round(values, 2), format = "f", digits = 2))
  }
  readr::write_tsv(output_summary, temp_summary)
  if (!file.rename(temp_pdf, out_pdf)) stop("Could not publish completed QC PDF: ", out_pdf)
  if (!file.rename(temp_summary, file.path(outdir, "representation_summary.tsv"))) {
    stop("Could not publish representation_summary.tsv.")
  }
  cat("Sample and replicate QC complete. Report written to:", out_pdf, "\n")
  invisible(NULL)
}

# Comparisons are drawn on the caller's PDF device, within one guide universe.
plot_library_replicate_qc <- function(counts, pheno, library_label, pseudocount,
                                      print_plot, condition_colors) {
  ## ---- Prepare raw counts matrix -----------------------------------------
  counts <- data.table::setDT(data.table::copy(counts))
  wide <- as.data.frame(data.table::dcast(
    counts, guide_id ~ sample_id, value.var = "count", fun.aggregate = sum
  ))
  sample_cols <- setdiff(colnames(wide), "guide_id")
  stopifnot(all(sample_cols %in% pheno$sample_id))

  # Base data-frame subsetting preserves single-sample column names regardless
  # of data.table package-awareness dispatch inside the installed package.
  mat <- as.matrix(wide[, sample_cols, drop = FALSE])
  if (nrow(mat) == 0L || ncol(mat) == 0L) {
    message("Skipping sample QC: no guide counts are available.")
    return(invisible(NULL))
  }
  stopifnot(identical(colnames(mat), sample_cols))
  rownames(mat) <- wide$guide_id
  mode(mat) <- "integer"

  ## Counts-per-million (CPM) normalized counts, used for the log2-scale
  ## waterfall/violin plots. Computed directly from the raw counts matrix,
  ## so it shares the exact same guide universe as raw_mat below.
  # Keep an all-zero sample finite so its representation can still be inspected.
  library_sizes <- colSums(mat)
  norm_mat <- sweep(mat, 2, pmax(library_sizes, 1), "/") * 1e6
  log2_norm_mat <- log2(norm_mat + pseudocount)

  ## Raw counts, used to identify true raw-zero-count guides (CPM adds a
  ## pseudocount before log2-scaling, so normalized values are never exactly 0).
  raw_mat <- mat

  ## Align pheno to sample order in the matrix
  pheno <- as.data.frame(pheno)
  rownames(pheno) <- pheno$sample_id
  pheno <- pheno[colnames(mat), , drop = FALSE]

  ## ---- Comparisons that require multiple samples -------------------------
  pca_df <- NULL
  cor_mat <- NULL
  if (ncol(mat) > 1L) {
    # A failed dispersion fit should not prevent raw-count/CPM QC plots.
    vst_mat <- tryCatch({
      dds <- DESeq2::DESeqDataSetFromMatrix(countData = mat, colData = pheno, design = ~1)
      nsub <- min(1000, nrow(dds))
      vsd <- if (nsub < 100) {
        DESeq2::varianceStabilizingTransformation(dds, blind = TRUE)
      } else {
        DESeq2::vst(dds, blind = TRUE, nsub = nsub)
      }
      SummarizedExperiment::assay(vsd)
    }, error = function(error) {
      message("Skipping VST-based comparisons: ", conditionMessage(error))
      NULL
    })

    if (!is.null(vst_mat)) {
      row_var <- apply(vst_mat, 1, var)
      varying <- is.finite(row_var) & row_var > 0
      if (any(varying)) {
        pca <- prcomp(t(vst_mat[varying, , drop = FALSE]), center = TRUE, scale. = TRUE)
        var_explained <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
        n_components <- sum(pca$sdev > max(pca$sdev) * sqrt(.Machine$double.eps))
        if (n_components >= 2L) {
          pca_df <- data.frame(
            sample_id = rownames(pca$x),
            PC1 = pca$x[, 1], PC2 = pca$x[, 2],
            condition = pheno[rownames(pca$x), "condition"]
          )
          if (n_components >= 3L) pca_df$PC3 <- pca$x[, 3]
        }
      }
      cor_mat <- cor(vst_mat, method = "pearson")
      if (!all(is.finite(cor_mat))) {
        message("Skipping correlation heatmap: some samples have no guide-count variation.")
        cor_mat <- NULL
      }
    }
  } else {
    message("Skipping sample comparisons for single-sample group: ", library_label)
  }

  condition_names <- sort(unique(as.character(pheno$condition)))
  condition_colors <- condition_colors[condition_names]
  separate_pca_legend <- length(condition_names) > 8L || any(nchar(condition_names) > 45L)
  pca_color_scale <- scale_color_manual(values = condition_colors, limits = condition_names)
  pca_legend_theme <- if (separate_pca_legend) {
    theme(legend.position = "none")
  } else {
    theme(legend.position = "bottom", legend.text = element_text(size = 8))
  }
  if (!is.null(pca_df)) pca_df$condition <- as.character(pca_df$condition)

  if (!is.null(pca_df)) {
    ## PCA: PC1 vs PC2
    print_plot(
      ggplot(pca_df, aes(x = PC1, y = PC2, color = condition)) +
        geom_point(size = 3) +
        ggrepel::geom_text_repel(aes(label = sample_id), size = 2.5, show.legend = FALSE) +
        labs(
          title = "PCA of VST-transformed guide counts",
          subtitle = library_label,
          x = paste0("PC1 (", var_explained[1], "% variance)"),
          y = paste0("PC2 (", var_explained[2], "% variance)")
        ) +
        theme_bw() +
        pca_color_scale + pca_legend_theme +
        guides(color = guide_legend(nrow = 2, byrow = TRUE))
    )

  }

  if (!is.null(pca_df) && "PC3" %in% names(pca_df)) {
    ## PCA: PC2 vs PC3
    print_plot(
      ggplot(pca_df, aes(x = PC2, y = PC3, color = condition)) +
        geom_point(size = 3) +
        ggrepel::geom_text_repel(aes(label = sample_id), size = 2.5, show.legend = FALSE) +
        labs(
          title = "PCA of VST-transformed guide counts",
          subtitle = library_label,
          x = paste0("PC2 (", var_explained[2], "% variance)"),
          y = paste0("PC3 (", var_explained[3], "% variance)")
        ) +
        theme_bw() +
        pca_color_scale + pca_legend_theme +
        guides(color = guide_legend(nrow = 2, byrow = TRUE))
    )

  }

  if ((!is.null(pca_df) || !is.null(cor_mat)) && separate_pca_legend) {
    # Fixed-width labels and bounded page contents prevent long/many condition
    # names from taking space away from either PCA panel.
    wrap_label <- function(label) {
      starts <- seq.int(1L, max(1L, nchar(label)), by = 90L)
      paste(substring(label, starts, starts + 89L), collapse = "\n")
    }
    labels <- vapply(condition_names, wrap_label, character(1))
    row_heights <- lengths(strsplit(labels, "\n", fixed = TRUE)) + 0.6
    page <- 1L
    used_height <- 0
    pages <- integer(length(condition_names))
    for (i in seq_along(condition_names)) {
      if (used_height > 0 && used_height + row_heights[i] > 40) {
        page <- page + 1L
        used_height <- 0
      }
      pages[i] <- page
      used_height <- used_height + row_heights[i]
    }
    for (page_id in unique(pages)) {
      rows <- which(pages == page_id)
      heights <- row_heights[rows]
      legend_data <- data.frame(condition = condition_names[rows], label = labels[rows],
        position = max(40, sum(heights)) - cumsum(heights) + heights / 2)
      print_plot(
        ggplot(legend_data, aes(y = position)) +
          geom_point(aes(x = 0, color = condition), size = 3, show.legend = FALSE) +
          geom_text(aes(x = 0.04, label = label), hjust = 0, size = 3.5) +
          pca_color_scale +
          scale_y_continuous(limits = c(0, max(40, sum(heights))), expand = c(0, 0)) +
          coord_cartesian(xlim = c(0, 1), clip = "off") +
          labs(title = paste0("Sample condition colors (page ", page_id, "/", max(pages), ")"),
               subtitle = paste("Color key for sample comparisons |", library_label)) +
          theme_void() +
          theme(legend.position = "none", plot.margin = margin(20, 20, 20, 20),
                plot.background = element_rect(fill = "white", color = NA))
      )
    }
  }

  if (!is.null(cor_mat)) {
    annotation_col <- data.frame(
      condition = pheno[colnames(cor_mat), "condition"],
      row.names = colnames(cor_mat)
    )
    ## Sample-to-sample correlation heatmap
    pheatmap::pheatmap(
      cor_mat,
      annotation_col = annotation_col,
      color = colorRampPalette(rev(RColorBrewer::brewer.pal(9, "RdYlBu")))(100),
      main = paste("Sample-to-sample correlation (Pearson, VST) |", library_label),
      annotation_colors = list(condition = condition_colors),
      annotation_legend = length(condition_colors) <= 8L && all(nchar(names(condition_colors)) <= 45L),
      fontsize_row = 7,
      fontsize_col = 7
    )

  }

  threshold_frac <- 0.05
  ## ---- Conditions with replicates ------------------------------------------
  ## Identify conditions that have 2 or more samples (replicates); pairwise
  ## comparisons below are made across every pair of samples within a
  ## condition, which generalizes to 3+ replicates as well.
  condition_counts <- table(pheno$condition)
  multi_rep_conditions <- names(condition_counts)[condition_counts >= 2]

  ## ---- Helper: paginate a list of grobs into 3x3 (max 9) grids -------------
  paginate_grid <- function(grobs, title, max_per_page = 9, ncol = 3) {
    n <- length(grobs)
    n_pages <- ceiling(n / max_per_page)
    for (page in seq_len(n_pages)) {
      idx <- ((page - 1) * max_per_page + 1):min(page * max_per_page, n)
      page_title <- if (n_pages > 1) paste0(title, " (page ", page, "/", n_pages, ")") else title
      gridExtra::grid.arrange(
        grobs = grobs[idx],
        ncol = min(ncol, length(idx)),
        top = page_title
      )
    }
  }

  ## ---- Pairwise replicate scatterplots (log2 normalized counts) -----------
  ## Collect all pairwise comparisons across all multi-replicate conditions
  ## into a single list, then paginate that combined list into 3x3 grids.
  build_pairwise_scatter_plot <- function(p, condition_name) {
    df <- data.frame(x = log2_norm_mat[, p[1]], y = log2_norm_mat[, p[2]])
    r <- cor(df$x, df$y, method = "pearson")
    ggplot(df, aes(x = x, y = y)) +
      geom_point(alpha = 0.3, size = 0.5) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") +
      annotate("text", x = -Inf, y = Inf, hjust = -0.1, vjust = 1.5,
               label = paste0("R = ", round(r, 3)), size = 3.5) +
      labs(title = condition_name, x = p[1], y = p[2]) +
      theme_bw(base_size = 7) +
      theme(plot.title = element_text(size = 6))
  }

  all_scatter_plots <- list()
  for (cond in multi_rep_conditions) {
    sample_ids <- rownames(pheno)[pheno$condition == cond]
    pairs <- combn(sample_ids, 2, simplify = FALSE)
    for (p in pairs) {
      all_scatter_plots[[length(all_scatter_plots) + 1]] <- build_pairwise_scatter_plot(p, cond)
    }
  }

  if (length(all_scatter_plots) > 0) {
    paginate_grid(all_scatter_plots, paste("Pairwise replicate scatterplots (log2 CPM) |", library_label))
  }

  ## ---- Guide dropout Venn diagrams per condition ---------------------------
  ## Three definitions of "dropped out" / low-abundance guides:
  ##   lowest5pct  - the 5% of guides with the lowest normalized count
  ##   zero_count  - guides with a raw (unnormalized) count of exactly 0
  ##                 (evaluated on raw counts, since CPM normalization is a
  ##                 per-sample scaling factor that never turns a non-zero
  ##                 raw count into exactly 0, and vice versa)
  ##   highest5pct - the 5% of guides with the highest normalized count
  ##                 (included for comparison/QC, e.g. PCR jackpotting)
  ## NOTE: "lowest5pct" and "highest5pct" are defined by RANK (the bottom/top
  ## ceiling(5% x n_guides) guides), not by a quantile value threshold. A large
  ## fraction of guides in a sparse screen can share the exact same minimum
  ## normalized count (the floor value corresponding to raw count = 0); with a
  ## quantile-value threshold that tied mass can make "lowest 5% by value"
  ## collapse onto exactly the same guides as "raw count = 0", which is
  ## misleading. Rank-based selection always returns the requested fraction of
  ## guides regardless of ties.
  n_guides_norm <- nrow(norm_mat)
  n_select <- ceiling(threshold_frac * n_guides_norm)

  venn_modes <- list(
    lowest5pct = list(
      label = "lowest 5% abundant guides",
      fun = function(sample_id) {
        cnt <- norm_mat[, sample_id]
        rownames(norm_mat)[order(cnt)][seq_len(n_select)]
      }
    ),
    zero_count = list(
      label = "completely dropped out guides (raw count = 0)",
      fun = function(sample_id) rownames(raw_mat)[raw_mat[, sample_id] == 0]
    ),
    highest5pct = list(
      label = "highest 5% abundant guides",
      fun = function(sample_id) {
        cnt <- norm_mat[, sample_id]
        rownames(norm_mat)[order(cnt, decreasing = TRUE)][seq_len(n_select)]
      }
    )
  )

  guide_set_for_mode <- function(sample_id, mode) {
    venn_modes[[mode]]$fun(sample_id)
  }

  ## Sample labels are drawn separately below the venn circles, in their own
  ## reserved row, rotated 90 degrees and vertically centered - rather than
  ## relying on draw.pairwise.venn's built-in category placement, which
  ## positions labels diagonally next to the circles and overlaps/clips once
  ## several venn diagrams are packed into a 3x3 grid. draw.pairwise.venn also
  ## forces a square aspect ratio, so the full sample_id (which can need >2in
  ## of vertical space when rotated) leaves a large, confusing gap between the
  ## visibly-drawn circles and a same-height label row; the condition name is
  ## already shown as the panel title, so only the replicate identifier is
  ## shown under each circle, which fits compactly directly below the venn.
  build_dropout_venn_grob <- function(p, mode, condition_name) {
    set1 <- guide_set_for_mode(p[1], mode)
    set2 <- guide_set_for_mode(p[2], mode)
    if (length(set1) == 0 && length(set2) == 0) {
      return(grid::textGrob(paste0(condition_name, "\n", paste(p, collapse = " vs "),
                              "\nno guides in this category for either replicate")))
    }
    venn <- VennDiagram::draw.pairwise.venn(
      area1 = length(set1),
      area2 = length(set2),
      cross.area = length(intersect(set1, set2)),
      category = c("", ""),
      fill = c("skyblue", "salmon"),
      alpha = 0.5,
      cex = 0.7,
      ind = FALSE
    )
    replicate_labels <- paste0("Rep ", pheno[p, "replicate"])
    label_row <- gridExtra::arrangeGrob(
      grid::textGrob(replicate_labels[1], rot = 90, gp = grid::gpar(fontsize = 7), vjust = 0.5, hjust = 0.5),
      grid::textGrob(replicate_labels[2], rot = 90, gp = grid::gpar(fontsize = 7), vjust = 0.5, hjust = 0.5),
      ncol = 2
    )
    gridExtra::arrangeGrob(
      grid::grobTree(venn), label_row,
      nrow = 2, heights = c(5, 1),
      top = grid::textGrob(condition_name, gp = grid::gpar(fontsize = 7))
    )
  }

  ## Collect all pairwise Venn diagrams for a given mode across all
  ## multi-replicate conditions, then paginate the combined list into 3x3 grids.
  for (mode in names(venn_modes)) {
    mode_grobs <- list()
    for (cond in multi_rep_conditions) {
      sample_ids <- rownames(pheno)[pheno$condition == cond]
      pairs <- combn(sample_ids, 2, simplify = FALSE)
      for (p in pairs) {
        mode_grobs[[length(mode_grobs) + 1]] <- build_dropout_venn_grob(p, mode, cond)
      }
    }
    if (length(mode_grobs) > 0) {
      paginate_grid(mode_grobs, paste0("Guide overlap - ", venn_modes[[mode]]$label, " | ", library_label))
    }
  }

  invisible(NULL)
}
