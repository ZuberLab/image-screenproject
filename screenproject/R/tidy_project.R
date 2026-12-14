#' Run Tidy Screen Suite
#'
#' Standard tidy processing of screening data. Missing input paths (or NULL)
#' are skipped, together with steps that depend on them. Only available datasets
#' are saved. Without features, original gene and guide IDs are retained.
#' Missing phenotype or contrasts skips metadata-dependent filtering of effects
#' and quality metrics. Gene and guide statistics are detected separately.
#'
#' @param features Library file paths or glob patterns. All matching files are
#'   combined without removing rows. Shared guides remain separate by library_id.
#' @param counts Count file paths or glob patterns. Files are tidied separately
#'   before combining, so different sample columns are supported. All rows are
#'   retained. Library IDs are resolved internally from pheno and omitted from
#'   the saved counts table. Derived
#'   tables are separated by library; sample QC is combined in one PDF with
#'   guide-based comparisons separated by library. Repeated guide/sample rows
#'   remain in counts.rda and are skipped for normalization and sample QC.
#'   Absent guide/sample combinations are treated as zero before count normalization.
#' @param negative_control_genes Gene control file paths or glob patterns. Matching
#'   headerless, single-column files are concatenated.
#' @param negative_control_guides Guide control file paths or glob patterns. Matching
#'   headerless, single-column files are concatenated. If unavailable, guides are
#'   derived from the negative control genes and features.
#' @param feature_var Feature column used to replace gene IDs. Use an empty string
#'   or NULL to retain original gene IDs; essentialome QC and scaling must then
#'   be disabled. Guide IDs are controlled separately by keep_original_guide_id.
#' @importFrom magrittr "%>%"
#' @export

tidy_project <- function(pheno = "./00_requirements/pheno.xlsx",
                         features = "./02_processed/library/*.txt",
                         counts = "./02_processed/results/counts.txt",
                         contrasts = "./03_stats/contrasts.txt",
                         stats = "./03_stats/results",
                         outdir = "./04_package/",
                         essentialome = NULL,
                         calc_qc_metrics_essentialome = 1,
                         calc_scaled_LFCs_essentialome = 1,
                         calc_scaled_LFCs_ctrl_genes=0,
                         calc_improved_geneLFC=0,
                         negative_control_genes = NULL,
                         negative_control_guides = NULL,
                         top_percent_scaling_fraction = 0.1,
                         keep_original_guide_id=F,
                         make_merged_output_tables=0,
                         add_own_gene_statistics=0,
                         add_own_guide_statistics=0,
                         add_homolog_GI_scores=0,
                         drop_mageck_stats=0,
                         add_guide_analysis_chromosomal_position=0,
                         sgRNA_cutting_positions_path=NULL,
                         CNA_database_file=NULL,
                         feature_var = "entrez_id",
                         run_replicates_qc=1) {

  if (!is.null(feature_var) &&
      (!is.character(feature_var) || length(feature_var) != 1L || is.na(feature_var))) {
    stop("feature_var must be a single column name, an empty string, or NULL.")
  }
  remap_gene_ids <- !is.null(feature_var) && nzchar(trimws(feature_var))
  if (!remap_gene_ids &&
      (calc_qc_metrics_essentialome == 1 || calc_scaled_LFCs_essentialome == 1)) {
    stop("A non-empty feature_var is required for essentialome QC or scaling; ",
         "set calc_qc_metrics_essentialome = 0 and calc_scaled_LFCs_essentialome = 0 ",
         "to retain original gene IDs.")
  }
  if (remap_gene_ids) {
    feature_var <- rlang::parse_quo(feature_var, env = rlang::global_env())
  }

  # Treat absent primary inputs as unavailable; malformed existing files still error.
  input_exists <- function(path) {
    !is.null(path) && length(path) == 1L && !is.na(path) &&
      file.exists(path) && !dir.exists(path)
  }
  read_input <- function(path, reader, label, ...) {
    if (!input_exists(path)) {
      message("Skipping ", label, ": input file is missing.")
      return(NULL)
    }
    reader(path, ...)
  }
  read_inputs <- function(paths, reader, label, ...) {
    paths <- paths[!is.na(paths) & nzchar(paths)]
    files <- as.character(unlist(lapply(paths, function(path) {
      if (input_exists(path)) path else Sys.glob(path)
    }), use.names = FALSE))
    files <- files[file.exists(files) & !dir.exists(files)]
    files <- unique(normalizePath(files, mustWork = TRUE))
    if (!length(files)) {
      message("Skipping ", label, ": no input files found.")
      return(NULL)
    }
    message("Reading ", label, " from ", length(files), " file(s).")
    tables <- lapply(files, reader, ...)
    tables <- lapply(tables, function(data) {
      if ("library_id" %in% names(data)) data$library_id <- as.character(data$library_id)
      data
    })
    dplyr::bind_rows(tables)
  }
  can_run <- function(step, ...) {
    available <- vapply(list(...), function(x) !is.null(x), logical(1))
    if (!all(available)) message("Skipping ", step, ": required input data is missing.")
    all(available)
  }
  stats_files <- if (!is.null(stats) && length(stats) == 1L &&
                     !is.na(stats) && dir.exists(stats)) {
    list.files(stats, recursive = TRUE)
  } else character()
  has_gene_stats <- any(grepl("^genes_", basename(stats_files)))
  has_guide_stats <- any(grepl("guides_stats.txt", basename(stats_files), fixed = TRUE))

  pheno <- read_input(pheno, tidy_pheno, "pheno")
  features <- read_inputs(features, tidy_features, "features", keep_original_guide_id)
  counts <- read_inputs(counts, tidy_counts, "counts")
  contrasts <- read_input(contrasts, tidy_contrasts, "contrasts")
  ctrl_genes <- read_inputs(negative_control_genes, readr::read_tsv,
                           "negative control genes", col_names = "gene_id", col_types = "c")
  negative_control_guides <- read_inputs(negative_control_guides, readr::read_tsv,
                                       "negative control guides", col_names = "control_guides", col_types = "c")

  # A guide ID is unique within a library, rather than across the project.
  if (!is.null(features)) {
    mapping_columns <- c("guide_id", "gene_id", "guide_id_new", "id_entrez_23mer",
                         intersect("library_id", names(features)))
    if (remap_gene_ids) mapping_columns <- unique(c(mapping_columns, rlang::as_name(feature_var)))
    guide_mapping <- dplyr::distinct(dplyr::select(features, dplyr::all_of(mapping_columns)))
    mapping_keys <- intersect(c("library_id", "guide_id"), names(guide_mapping))
    if (anyDuplicated(guide_mapping[mapping_keys])) {
      stop("Library files contain conflicting annotations for the same guide_id within a library. ",
           "Provide library_id to distinguish guides from different libraries.")
    }
  }
  if (!is.null(pheno) && all(c("sample_id", "library_id") %in% names(pheno))) {
    sample_libraries <- dplyr::distinct(pheno, sample_id, library_id) %>%
      dplyr::mutate(library_id = as.character(library_id))
    if (anyDuplicated(sample_libraries$sample_id)) {
      stop("Each sample_id in pheno must identify a single library_id.")
    }
    if (!is.null(features) && "library_id" %in% names(features)) {
      features <- dplyr::mutate(features, library_id = as.character(library_id))
    }
    if (!is.null(counts)) counts <- dplyr::left_join(counts, sample_libraries, by = "sample_id")
  }

  # Load annotations only when there is data that uses them.
  if (((has_gene_stats || has_guide_stats) &&
       (calc_qc_metrics_essentialome == 1 || calc_scaled_LFCs_essentialome == 1)) ||
      (make_merged_output_tables && !is.null(features) && remap_gene_ids)) {
    if(is.null(essentialome)) {
      essentialome <- screenproject::essentialome_all %>%
        dplyr::select(gene_id_essentialome_join = !!feature_var, class) %>%
        dplyr::mutate(gene_id_essentialome_join = as.character(gene_id_essentialome_join)) %>%
        dplyr::distinct()
    }else{
      essentialome <- readr::read_tsv(file=essentialome) %>%
        dplyr::select(gene_id_essentialome_join = !!feature_var, class) %>%
        dplyr::mutate(gene_id_essentialome_join = as.character(gene_id_essentialome_join)) %>%
        dplyr::distinct()
    }


    if(!is.null(ctrl_genes)){
      ctrl_genes_essentialome <- ctrl_genes %>%
        dplyr::rename(gene_id_essentialome_join = gene_id) %>%
        dplyr::mutate(gene_id_essentialome_join = stringr::str_extract(gene_id_essentialome_join, pattern = "[^_]+")) %>%
        dplyr::mutate(class = "nonessential")

      essentialome <- essentialome %>%
        rbind(ctrl_genes_essentialome) %>%
        dplyr::distinct()
    }
  } else {
    essentialome <- NULL
  }

  gene.stats <- guide.stats <- guide.stats.improved <- NULL
  if (has_gene_stats) {
    gene.stats <- tidy_gene_stats(stats, essentialome, calc_scaled_LFCs_essentialome)
  } else message("Skipping gene statistics: no gene statistics files found.")
  if (has_guide_stats) {
    guide.stats <- tidy_guide_stats(stats, essentialome, calc_scaled_LFCs_essentialome)
  } else message("Skipping guide statistics: no guide statistics files found.")

  if(calc_improved_geneLFC && can_run("improved gene LFC", guide.stats)){
    guide.stats.improved <- calc_improved_geneLFC(guide.stats)
    if (!is.null(gene.stats)) gene.stats <- gene.stats %>%
      dplyr::left_join(guide.stats.improved %>%
                         dplyr::select(contrast_id, gene_id,
                                       gene_lfc_improved_strict, gene_lfc_improved_relaxed, gene_effect_essentialome_improved_strict, gene_effect_essentialome_improved_relaxed) %>%
                         dplyr::distinct())
  }

  if(!is.null(gene.stats) && !is.null(guide.stats) &&
     length(unique(gene.stats$gene_id)) != length(unique(guide.stats$gene_id))){
    missing_genes <- unique(guide.stats$gene_id)[!unique(guide.stats$gene_id) %in% unique(gene.stats$gene_id)]
    genes_missing <- guide.stats %>%
      dplyr::filter(gene_id %in% missing_genes) %>%
      dplyr::group_by(contrast_id, gene_id) %>%
      dplyr::summarize(lfc = mean(lfc))
    gene.stats <- gene.stats %>%
      plyr::rbind.fill(genes_missing)
  }

  has_contrast_metadata <- !is.null(pheno) && !is.null(contrasts)
  if (can_run("contrast sample metadata", pheno, contrasts)) {
    sample_info <- contrast_to_sample(pheno, contrasts)
    contrasts <- dplyr::left_join(contrasts, sample_info, by = "contrast_id")
  }

  if (!is.null(gene.stats)) {

    if(calc_qc_metrics_essentialome==1){
      quality <- gene.stats %>%
        dplyr::mutate(gene_id_essentialome_join = stringr::str_extract(gene_id, pattern = "[^_]+")) %>%
        quality_metrics(essentialome, contrast_id, lfc) %>%
        dplyr::select(contrast_id, auc, ssmd, dynamic_range, average_lfc_essentials, average_lfc_nonessentials)
    }else{
      quality <- gene.stats %>%
        dplyr::mutate(auc=NA, ssmd=NA, dynamic_range=NA, average_lfc_essentials=NA, average_lfc_nonessentials=NA) %>%
        dplyr::select(contrast_id, auc, ssmd, dynamic_range, average_lfc_essentials, average_lfc_nonessentials) %>%
        dplyr::distinct()
    }

    if (!is.null(contrasts)) {
      contrasts <- dplyr::left_join(contrasts, quality, by = "contrast_id")
    }
  }

  if (has_contrast_metadata && !is.null(gene.stats) && calc_scaled_LFCs_essentialome == 1) {
    # remove scaled lfc when type not dropout
    gene.stats <- gene.stats %>%
      dplyr::left_join(contrasts %>% dplyr::select(contrast_id, type, reference_type), by="contrast_id") %>%
      dplyr::mutate(effect_essentialome = ifelse(!type %in% c("facs_based") & reference_type == "reference" & calc_scaled_LFCs_essentialome == 1, effect_essentialome, NA),
                    adjusted_effect_essentialome = ifelse(!type %in% c("facs_based") & reference_type == "reference" & calc_scaled_LFCs_essentialome == 1, adjusted_effect_essentialome, NA)) %>%
      dplyr::select(-type, -reference_type)
  }

  if (has_contrast_metadata && !is.null(guide.stats) && calc_scaled_LFCs_essentialome == 1) {
    # remove scaled lfc when type not dropout
    guide.stats <- guide.stats %>%
      dplyr::left_join(contrasts %>% dplyr::select(contrast_id, type, reference_type), by="contrast_id") %>%
      dplyr::mutate(effect_essentialome = ifelse(!type %in% c("facs_based") & reference_type == "reference" & calc_scaled_LFCs_essentialome == 1, effect_essentialome, NA)) %>%
      dplyr::select(-type, -reference_type)
  }

  if (has_contrast_metadata && !is.null(gene.stats)) {
    # remove quality score when type not dropout
    contrasts <- contrasts %>%
      dplyr::rowwise() %>%
      dplyr::mutate(contrast_id_QC = ifelse(!type %in% c("facs_based") & reference_type == "reference" & calc_qc_metrics_essentialome, paste0(paste0(strsplit(contrast_id, split="_")[[1]][1:3], collapse = "_"), sep='_', round(abs(dynamic_range), digits = 1)), contrast_id)) %>%
      dplyr::mutate(auc = ifelse(!type %in% c("facs_based") & reference_type == "reference" & calc_qc_metrics_essentialome, auc, NA)) %>%
      dplyr::mutate(ssmd = ifelse(!type %in% c("facs_based") & reference_type == "reference" & calc_qc_metrics_essentialome, ssmd, NA)) %>%
      dplyr::mutate(dynamic_range = ifelse(!type %in% c("facs_based") & reference_type == "reference" & calc_qc_metrics_essentialome, dynamic_range, NA)) %>%
      dplyr::mutate(average_lfc_essentials = ifelse(!type %in% c("facs_based") & reference_type == "reference" & calc_qc_metrics_essentialome, average_lfc_essentials, NA)) %>%
      dplyr::mutate(average_lfc_nonessentials = ifelse(!type %in% c("facs_based") & reference_type == "reference" & calc_qc_metrics_essentialome, average_lfc_nonessentials, NA)) %>%
      dplyr::ungroup()
  }

  if (!is.null(contrasts) && "library_id" %in% names(contrasts)) {
    contrast_libraries <- dplyr::distinct(contrasts, contrast_id, library_id)
    if (!is.null(gene.stats)) gene.stats <- dplyr::left_join(gene.stats, contrast_libraries, by = "contrast_id")
    if (!is.null(guide.stats)) guide.stats <- dplyr::left_join(guide.stats, contrast_libraries, by = "contrast_id")
  }

  if (remap_gene_ids && !is.null(features) && !is.null(gene.stats)) {
    # Include the library when contrast metadata makes it available.
    gene_keys <- c("gene_id", intersect("library_id", intersect(names(features), names(gene.stats))))
    annotations <- features %>%
      dplyr::filter(!gene_id %in% c("NOFEATURE", "UNMAPPED", "AMBIGUOUS", "SAFETARGETING", "NONTARGETING")) %>%
      dplyr::select(dplyr::all_of(gene_keys), !!feature_var) %>%
      dplyr::distinct()
    if (anyDuplicated(annotations[gene_keys])) {
      message("Skipping gene ID remapping: library metadata is needed to distinguish annotations.")
    } else {
      gene.stats <- gene.stats %>%
        dplyr::left_join(annotations, by = gene_keys) %>%
        dplyr::mutate(gene_id = ifelse(!gene_id %in% c("NOFEATURE", "UNMAPPED", "AMBIGUOUS", "SAFETARGETING", "NONTARGETING") & !is.na(!!feature_var), !!feature_var, gene_id)) %>%
        dplyr::select(-!!feature_var) %>%
        dplyr::distinct()
    }
  }

  # Guide annotations can still be added when gene ID remapping is disabled.
  annotate_guides <- function(data) {
    keys <- c("guide_id", intersect("library_id", intersect(names(features), names(data))))
    columns <- c(keys, "guide_id_new", "id_entrez_23mer")
    if (remap_gene_ids) columns <- unique(c(columns, rlang::as_name(feature_var)))
    annotations <- dplyr::distinct(dplyr::select(features, dplyr::all_of(columns)))
    if (anyDuplicated(annotations[keys])) {
      message("Skipping guide annotation: library metadata is needed to distinguish shared guides.")
      return(data)
    }
    data <- dplyr::left_join(data, annotations, by = keys)
    if (remap_gene_ids) {
      data <- data %>%
        dplyr::mutate(gene_id = ifelse(!gene_id %in% c("NOFEATURE", "UNMAPPED", "AMBIGUOUS", "SAFETARGETING", "NONTARGETING") & !is.na(!!feature_var), !!feature_var, gene_id)) %>%
        dplyr::select(-!!feature_var)
    }
    data %>%
      dplyr::mutate(guide_id = dplyr::coalesce(guide_id_new, guide_id)) %>%
      dplyr::select(-guide_id_new)
  }
  if (!is.null(features) && !is.null(guide.stats)) guide.stats <- annotate_guides(guide.stats)
  if (!is.null(features) && !is.null(counts)) counts <- annotate_guides(counts)

  if (!is.null(features)) {
    if (remap_gene_ids) {
      features <- features %>%
        dplyr::mutate(gene_id = ifelse(!gene_id %in% c("NOFEATURE", "UNMAPPED", "AMBIGUOUS", "SAFETARGETING", "NONTARGETING"), !!feature_var, gene_id))
    }
    features <- features %>%
      dplyr::mutate(guide_id = guide_id_new) %>%
      dplyr::select(-guide_id_new)
  }

  #add own guide statistics
  if(is.null(negative_control_guides) && !is.null(ctrl_genes) && !is.null(features)){
    negative_control_guides <- features %>%
      dplyr::filter(gene_id %in% ctrl_genes$gene_id)  %>%
      dplyr::select(guide_id)

    colnames(negative_control_guides) <- c("control_guides")
  }

  # Start workers only for requested statistics with available inputs.
  run_gene_statistics <- add_own_gene_statistics == 1 &&
    can_run("own gene statistics", gene.stats, guide.stats, negative_control_guides)
  run_guide_statistics <- add_own_guide_statistics == 1 &&
    can_run("own guide statistics", guide.stats, negative_control_guides)
  if (run_gene_statistics || run_guide_statistics) {
    # Slurm allocates CPUs per task. Outside Slurm, parallel work is opt-in.
    cores <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK",
      unset = as.character(getOption("mc.cores", 1L)))))
    if (length(cores) != 1L || is.na(cores) || cores < 2L) {
      foreach::registerDoSEQ()
    } else {
      cl <- parallel::makeCluster(cores - 1L)
      on.exit({
        parallel::stopCluster(cl)
        foreach::registerDoSEQ()
      }, add = TRUE)
      doParallel::registerDoParallel(cl)
    }
  }

  if(run_gene_statistics){
    gene.stats <- add_own_gene_statistics(gene.stats, guide.stats, negative_control_guides)
  }
  if(run_guide_statistics){
    guide.stats <- add_own_guide_statistics(guide.stats, negative_control_guides)
  }

  #scale LFCs between control_genes (0) and top X percent dropped out genes
  if(calc_scaled_LFCs_ctrl_genes == 1 && !is.null(ctrl_genes) &&
     has_contrast_metadata && can_run("control gene scaling", gene.stats, guide.stats) &&
     nrow(contrasts) > 0){

    for(i in seq_len(nrow(contrasts))){
      if(contrasts$type[i]=="facs_based"){
        print(paste0("Calculation of scaled LFC with ", top_percent_scaling_fraction, " fraction of enriched/depleted genes!"))
      }else{
        print(paste0("Calculation of scaled LFC with ", negative_control_genes, " as centered control genes and top ", top_percent_scaling_fraction, " fraction of enriched/depleted genes!"))
      }

      gene.stats_buff <- gene.stats %>%
        dplyr::filter(contrast_id == contrasts$contrast_id[i])

      guide.stats_buff <- guide.stats %>%
        dplyr::filter(contrast_id == contrasts$contrast_id[i])

      #get median LFC of top X percent depleting/enriching genes/guides
      lfc_enriching_genes <- gene.stats_buff %>%
        dplyr::select(gene_id, lfc) %>%
        dplyr::distinct() %>%
        dplyr::filter(lfc > 1) %>%
        .$lfc %>%
        sort(decreasing = T)

      lfc_depleting_genes <- gene.stats_buff %>%
        dplyr::select(gene_id, lfc) %>%
        dplyr::distinct() %>%
        dplyr::filter(lfc < -1) %>%
        .$lfc %>%
        sort()

      lfc_enriching_guide <- guide.stats_buff %>%
        dplyr::select(guide_id, lfc) %>%
        dplyr::distinct() %>%
        dplyr::filter(lfc > 1) %>%
        .$lfc %>%
        sort(decreasing = T)

      lfc_depleting_guide <- guide.stats_buff %>%
        dplyr::select(guide_id, lfc) %>%
        dplyr::distinct() %>%
        dplyr::filter(lfc < -1) %>%
        .$lfc %>%
        sort()

      median_depleting_top_percent_gene <- median(lfc_depleting_genes[1:ceiling(length(lfc_depleting_genes)*top_percent_scaling_fraction)])
      median_enriching_top_percent_gene <- median(lfc_enriching_genes[1:ceiling(length(lfc_enriching_genes)*top_percent_scaling_fraction)])
      median_depleting_top_percent_guide <- median(lfc_depleting_guide[1:ceiling(length(lfc_depleting_guide)*top_percent_scaling_fraction)])
      median_enriching_top_percent_guide <- median(lfc_enriching_guide[1:ceiling(length(lfc_enriching_guide)*top_percent_scaling_fraction)])


      #get median ned ctrl gLFC
      gLFC_sep_neg_control <- guide.stats_buff %>%
        dplyr::group_by(gene_id) %>%
        dplyr::summarize(lfc = mean(lfc)) %>%
        dplyr::filter(gene_id %in% ctrl_genes$gene_id) %>%
        dplyr::select(gene_id, lfc) %>%
        dplyr::distinct() %>%
        .$lfc

      median_neg_ctrl<-  median(gLFC_sep_neg_control)
      if(contrasts$type[i]=="facs_based"){
        median_neg_ctrl<-0
      }

      median_lfc_gene <- median(gene.stats_buff$lfc, na.rm = T)
      mad_lfc_gene <- mad(gene.stats_buff$lfc, na.rm = T)
      sd_lfc_gene <- sd(gene.stats_buff$lfc, na.rm = T)
      median_lfc_guide <- median(guide.stats_buff$lfc, na.rm = T)
      mad_lfc_guide <- mad(guide.stats_buff$lfc, na.rm = T)
      sd_lfc_guide <- sd(guide.stats_buff$lfc, na.rm = T)


      #add scaled LFC gene
      gene.stats_buff <- gene.stats_buff %>%
        dplyr::mutate(lfc_scaled = ifelse(lfc <= 0,
                                          round(-1 * (lfc - median_neg_ctrl) / (median_depleting_top_percent_gene - median_neg_ctrl), 3),
                                          round(1 * (lfc - median_neg_ctrl) / (median_enriching_top_percent_gene - median_neg_ctrl), 3)),
                      lfc_zscore = round((lfc - median_lfc_gene) / sd_lfc_gene, 3),
                      lfc_zscore_mad = round((lfc - median_lfc_gene) / mad_lfc_gene, 3))

      #add scaled LFC guide
      guide.stats_buff <- guide.stats_buff %>%
        dplyr::mutate(lfc_scaled = ifelse(lfc <= 0,
                                          round(-1 * (lfc - median_neg_ctrl) / (median_depleting_top_percent_guide - median_neg_ctrl), 3),
                                          round(1 * (lfc - median_neg_ctrl) / (median_enriching_top_percent_guide - median_neg_ctrl), 3)),
                      lfc_zscore = round((lfc - median_lfc_guide) / sd_lfc_guide, 3),
                      lfc_zscore_mad = round((lfc - median_lfc_guide) / mad_lfc_guide, 3))

      if(i==1){
        gene.stats_buff_all<-gene.stats_buff
        guide.stats_buff_all<-guide.stats_buff
      }else{
        gene.stats_buff_all<- gene.stats_buff_all %>%
          rbind(gene.stats_buff)
        guide.stats_buff_all<- guide.stats_buff_all %>%
          rbind(guide.stats_buff)
      }
    }
    gene.stats <- gene.stats_buff_all
    guide.stats <- guide.stats_buff_all
  }else{
    if (!is.null(gene.stats)) gene.stats <- dplyr::mutate(gene.stats, lfc_scaled = NA)
    if (!is.null(guide.stats)) guide.stats <- dplyr::mutate(guide.stats, lfc_scaled = NA)
  }

  if(drop_mageck_stats){
    if (!is.null(gene.stats)) gene.stats <- gene.stats %>%
      dplyr::mutate(score_negative = NA, score_positive = NA, p_negative = NA, p_positive = NA, fdr_negative = NA, fdr_positive = NA,
                    guides_good_negative = NA, guides_good_positive = NA, adjusted_effect_essentialome = NA)
    if (!is.null(guide.stats)) guide.stats <- guide.stats %>%
      dplyr::mutate(p = NA, fdr = NA)
  }

  if (!is.null(gene.stats)) gene.stats<-gene.stats[colSums(!is.na(gene.stats)) > 0]
  if (!is.null(guide.stats)) guide.stats<-guide.stats[colSums(!is.na(guide.stats)) > 0]

  # Library metadata is needed internally for analysis, but remains in pheno
  # rather than being duplicated in the packaged long counts table.
  counts_for_analysis <- counts
  if (!is.null(counts)) counts <- dplyr::select(counts, -dplyr::any_of("library_id"))

  dir.create(paste0(outdir, "/data"), showWarnings = FALSE, recursive = TRUE)
  if (!is.null(pheno)) save(pheno, file = file.path(paste0(outdir, "/data"), "pheno.rda"))
  if (!is.null(features)) save(features, file = file.path(paste0(outdir, "/data"), "features.rda"))
  if (!is.null(counts)) save(counts, file = file.path(paste0(outdir, "/data"), "counts.rda"))
  if (!is.null(contrasts)) save(contrasts, file = file.path(paste0(outdir, "/data"), "contrasts.rda"))
  if (!is.null(gene.stats)) save(gene.stats, file = file.path(paste0(outdir, "/data"), "gene.stats.rda"))
  if (!is.null(guide.stats)) save(guide.stats, file = file.path(paste0(outdir, "/data"), "guide.stats.rda"))
  if(!is.null(guide.stats.improved)) save(guide.stats.improved, file = file.path(paste0(outdir, "/data"), "guide.stats.improved.rda"))

  #add homolog GI scores
  if(add_homolog_GI_scores && can_run("homolog GI scores", features, contrasts, guide.stats, pheno)){
    calc_homolog_GI_scores(features, contrasts, guide.stats, outdir=paste0(outdir, "/homolog_analysis"))
  }

  #add guide analysis chromosmal position effect
  if(add_guide_analysis_chromosomal_position &&
     can_run("chromosomal position analysis", guide.stats, features, contrasts, pheno)){

    if(!is.null(sgRNA_cutting_positions_path) & !is.null(CNA_database_file)){
      guide_analysis_chromosomal_position(guide.stats, features, contrasts, sgRNA_cutting_positions_path, CNA_database_file, outdir=paste0(outdir, "/chromosomal_position_effect/"))
    }else{
      cat("ERROR: No sgRNA cutting positions file and CNA database file provided!")
    }
  }

  #save table
  if(make_merged_output_tables){
    if (!is.null(features)) {
      if (!is.null(essentialome)) {
        features <- features %>%
          dplyr::mutate(gene_id_essentialome_join = stringr::str_extract(gene_id, pattern = "[^_]+")) %>%
          dplyr::left_join(essentialome %>%
                             dplyr::rename(essentialome_class=class)) %>%
          dplyr::select(-gene_id_essentialome_join)
      }

      if(!is.null(ctrl_genes)){
        if (!"essentialome_class" %in% names(features)) features$essentialome_class <- NA_character_
        features$essentialome_class <- as.character(features$essentialome_class)
        features <- features %>%
          dplyr::mutate(essentialome_class = ifelse(gene_id %in% ctrl_genes$gene_id, "control", essentialome_class))
      }
    }
    make_output_tables(pheno, features, contrasts, gene.stats, guide.stats, counts_for_analysis, !is.null(guide.stats.improved), outdir=paste0(outdir, "/merged_tables"))
  }

  if(run_replicates_qc && can_run("replicate QC", counts, pheno)){
    replicates_qc(counts = counts, pheno = pheno, outdir = outdir, features = features)
  }

}
