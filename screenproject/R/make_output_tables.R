#' Makes screen analysis output tables
#'
#' Makes screen analysis output tables.
#'
#' @importFrom magrittr "%>%"
#' @export

make_output_tables <- function(pheno, features, contrasts, gene.stats, guide.stats, counts, calc_improved_geneLFC, outdir) {

  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

  # Keep library-specific guide identities separate in derived wide tables too.
  library_ids <- unique(unlist(lapply(list(features, counts), function(data) {
    if (!is.null(data) && "library_id" %in% names(data)) as.character(data$library_id) else character()
  }), use.names = FALSE))
  library_ids <- library_ids[!is.na(library_ids) & nzchar(library_ids)]
  if (length(library_ids) > 1L) {
    subset_library <- function(data, id) {
      if (is.null(data) || !"library_id" %in% names(data)) return(data)
      dplyr::filter(data, as.character(library_id) == id)
    }
    if (!is.null(counts) && !"library_id" %in% names(counts)) {
      message("Skipping normalized counts tables: sample library metadata is missing.")
      counts <- NULL
    }
    # Statistics without contrast-library metadata cannot be assigned to a library.
    if (!is.null(gene.stats) && !"library_id" %in% names(gene.stats)) gene.stats <- NULL
    if (!is.null(guide.stats) && !"library_id" %in% names(guide.stats)) guide.stats <- NULL
    for (id in library_ids) {
      make_output_tables(subset_library(pheno, id), subset_library(features, id),
        subset_library(contrasts, id), subset_library(gene.stats, id),
        subset_library(guide.stats, id), subset_library(counts, id),
        calc_improved_geneLFC,
        file.path(outdir, paste0("library_", utils::URLencode(id, reserved = TRUE))))
    }
    return(invisible(NULL))
  }

  has_gene_stats <- !is.null(gene.stats)
  has_guide_stats <- !is.null(guide.stats)
  if (!is.null(features) && !is.null(contrasts) &&
      (has_gene_stats || has_guide_stats)) {
    if (!has_gene_stats) gene.stats <- tibble::tibble(contrast_id = character(), gene_id = character())
    if (!has_guide_stats) guide.stats <- tibble::tibble(contrast_id = character(), guide_id = character(), gene_id = character())
    gene.stats <- gene.stats %>%
      dplyr::filter(!gene_id %in% c("UNMAPPED", "NONTARGETING", "NOFEATURE", "AMBIGUOUS", "SAFETARGETING")) %>%
      unique

    guide.stats <- guide.stats %>%
      dplyr::filter(!gene_id %in% c("UNMAPPED", "NONTARGETING", "NOFEATURE", "AMBIGUOUS", "SAFETARGETING")) %>%
      unique

    if (!"type" %in% names(contrasts)) contrasts$type <- NA_character_

    output_table_names<- contrasts$output_table_name %>% unique()

    vars <- c("control_count", "treatment_count", "lfc", "lfc_zscore", "lfc_zscore_mad", "effect_essentialome", "lfc_scaled", "p", "fdr",
              "LFC_seperate_mean", "LFC_seperate_replicates", "p_value_monte_carlo_rank_mean", "p_value_monte_carlo_rank_mean_adjusted")
    guide.stats[setdiff(vars,names(guide.stats))] <- rep(NA_real_, nrow(guide.stats))

    vars <- c("lfc", "p_negative", "p_positive", "fdr_negative", "fdr_positive", "effect_essentialome", "lfc_scaled", "lfc_zscore", "lfc_zscore_mad",
              "gene_lfc_improved_strict", "gene_lfc_improved_relaxed", "gene_effect_essentialome_improved_strict", "gene_effect_essentialome_improved_relaxed",
              "guides_positive", "guides_good_positive", "guides_negative", "guides_good_negative",
              "LFC_seperate_mean", "LFC_seperate_replicates", "p_value_monte_carlo_rank_mean", "p_value_monte_carlo_rank_mean_adjusted")
    gene.stats[setdiff(vars,names(gene.stats))] <- rep(NA_real_, nrow(gene.stats))

    for(table_name in output_table_names){
      contrast_ids <- contrasts %>%
        dplyr::filter(output_table_name==table_name) %>%
        .$contrast_id

      guide_stats_merged <- guide.stats %>%
        dplyr::filter(contrast_id %in% contrast_ids) %>%
        dplyr::select(contrast_id, guide_id, gene_id, control_count, treatment_count, lfc, effect_essentialome, lfc_scaled, lfc_zscore, lfc_zscore_mad, p, fdr,
                      LFC_seperate_mean, LFC_seperate_replicates, p_value_monte_carlo_rank_mean, p_value_monte_carlo_rank_mean_adjusted)

      guide_stats_merged_spread <- guide_stats_merged %>%
        dplyr::select(guide_id, gene_id) %>%
        dplyr::distinct() %>%
        dplyr::left_join(
          guide_stats_merged %>%
            dplyr::select(contrast_id, guide_id, gene_id, control_count) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="control_count") %>%
            dplyr::rename_at(dplyr::vars(-gene_id, -guide_id), ~ paste0(., '_CONTROL_COUNT'))
        ) %>%
        dplyr::left_join(
          guide_stats_merged %>%
            dplyr::select(contrast_id, guide_id, gene_id, treatment_count) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="treatment_count") %>%
            dplyr::rename_at(dplyr::vars(-gene_id, -guide_id), ~ paste0(., '_TREATMENT_COUNT'))
        ) %>%
        dplyr::left_join(
          guide_stats_merged %>%
            dplyr::select(contrast_id, gene_id, guide_id, lfc) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="lfc") %>%
            dplyr::mutate_if(is.numeric, round, 4) %>%
            dplyr::rename_at(dplyr::vars(-gene_id, -guide_id), ~ paste0(., '_LFC'))
        ) %>%
        dplyr::left_join(
          guide_stats_merged %>%
            dplyr::select(contrast_id, gene_id, guide_id, effect_essentialome) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="effect_essentialome") %>%
            dplyr::mutate_if(is.numeric, round, 4) %>%
            dplyr::rename_at(dplyr::vars(-gene_id, -guide_id), ~ paste0(., '_EFFECT_ESSENTIALOME'))
        ) %>%
        dplyr::left_join(
          guide_stats_merged %>%
            dplyr::select(contrast_id, gene_id, guide_id, lfc_scaled) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="lfc_scaled") %>%
            dplyr::mutate_if(is.numeric, round, 4) %>%
            dplyr::rename_at(dplyr::vars(-gene_id, -guide_id), ~ paste0(., '_LFC_SCALED'))
        ) %>%
        dplyr::left_join(
          guide_stats_merged %>%
            dplyr::select(contrast_id, gene_id, guide_id, lfc_zscore) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="lfc_zscore") %>%
            dplyr::mutate_if(is.numeric, round, 3) %>%
            dplyr::rename_at(dplyr::vars(-gene_id, -guide_id), ~ paste0(., '_LFC_ZSCORE'))
        ) %>%
        dplyr::left_join(
          guide_stats_merged %>%
            dplyr::select(contrast_id, gene_id, guide_id, lfc_zscore_mad) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="lfc_zscore_mad") %>%
            dplyr::mutate_if(is.numeric, round, 3) %>%
            dplyr::rename_at(dplyr::vars(-gene_id, -guide_id), ~ paste0(., '_LFC_ZSCORE_MAD'))
        ) %>%
        dplyr::left_join(
          guide_stats_merged %>%
            dplyr::select(contrast_id, gene_id, guide_id, p) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="p") %>%
            dplyr::rename_at(dplyr::vars(-gene_id, -guide_id), ~ paste0(., '_P'))
        ) %>%
        dplyr::left_join(
          guide_stats_merged %>%
            dplyr::select(contrast_id, gene_id, guide_id, fdr) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="fdr") %>%
            dplyr::rename_at(dplyr::vars(-gene_id, -guide_id), ~ paste0(., '_FDR'))
        ) %>%
        dplyr::left_join(
          guide_stats_merged %>%
            dplyr::select(contrast_id, gene_id, guide_id, LFC_seperate_mean) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="LFC_seperate_mean") %>%
            dplyr::rename_at(dplyr::vars(-gene_id, -guide_id), ~ paste0(., '_LFC_seperate_mean'))
        ) %>%
        dplyr::left_join(
          guide_stats_merged %>%
            dplyr::select(contrast_id, gene_id, guide_id, LFC_seperate_replicates) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="LFC_seperate_replicates") %>%
            dplyr::rename_at(dplyr::vars(-gene_id, -guide_id), ~ paste0(., '_LFC_seperate_replicates'))
        ) %>%
        dplyr::left_join(
          guide_stats_merged %>%
            dplyr::select(contrast_id, gene_id, guide_id, p_value_monte_carlo_rank_mean) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="p_value_monte_carlo_rank_mean") %>%
            dplyr::rename_at(dplyr::vars(-gene_id, -guide_id), ~ paste0(., '_p_value_monte_carlo_rank_mean'))
        ) %>%
        dplyr::left_join(
          guide_stats_merged %>%
            dplyr::select(contrast_id, gene_id, guide_id, p_value_monte_carlo_rank_mean_adjusted) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="p_value_monte_carlo_rank_mean_adjusted") %>%
            dplyr::rename_at(dplyr::vars(-gene_id, -guide_id), ~ paste0(., '_p_value_monte_carlo_rank_mean_adjusted'))
        ) %>%
        dplyr::left_join(features %>% dplyr::select(gene_id, guide_id, symbol, entrez_id, matches("essentialome_class")) %>% dplyr::distinct()) %>%
        dplyr::select(-gene_id) %>%
        dplyr::arrange(symbol)

      guide_stats_merged_spread_final <- guide_stats_merged_spread %>%
        dplyr::select(symbol, entrez_id, guide_id, matches("essentialome_class"))

      for(x in 1:length(contrast_ids)){
        guide_stats_merged_spread_final <- guide_stats_merged_spread_final %>%
          cbind(guide_stats_merged_spread %>% dplyr::select(ends_with(paste0(contrast_ids[x], c("_CONTROL_COUNT", "_TREATMENT_COUNT", "_LFC", "_EFFECT_ESSENTIALOME", "_LFC_SCALED", "_LFC_ZSCORE", "_LFC_ZSCORE_MAD", "_P", "_FDR",
                                                                                                "_LFC_seperate_mean", "_LFC_seperate_replicates", "_p_value_monte_carlo_rank_mean", "_p_value_monte_carlo_rank_mean_adjusted")))))
      }

      ###################
      #gene level stats #
      ###################

      genes_gene_stats <- gene.stats %>%
        dplyr::filter(contrast_id %in% contrast_ids) %>%
        .$gene_id %>%
        unique()

      #genes in  guide_stats not in gene_stats
      genes_fillup<- guide.stats %>%
        dplyr::filter(contrast_id %in% contrast_ids, !gene_id %in% genes_gene_stats) %>%
        .$gene_id

      #add ctrl genes to gene level
      guide_stats_merged <- guide.stats %>%
        dplyr::filter(contrast_id %in% contrast_ids) %>%
        dplyr::select(contrast_id, guide_id, gene_id, control_count, treatment_count, lfc, effect_essentialome, lfc_scaled, lfc_zscore, lfc_zscore_mad, p, fdr,
                      LFC_seperate_mean, LFC_seperate_replicates, p_value_monte_carlo_rank_mean, p_value_monte_carlo_rank_mean_adjusted)

      gLFC_sep_fillup <- guide_stats_merged %>%
        dplyr::filter(gene_id %in% genes_fillup)  %>%
        dplyr::group_by(contrast_id, gene_id) %>%
        dplyr::summarize(lfc = mean(lfc), effect_essentialome=mean(effect_essentialome))

      #norm counts gene-level
      genes_norm_counts <- guide.stats %>%
        dplyr::filter(contrast_id %in% contrast_ids) %>%
        dplyr::group_by(contrast_id, gene_id) %>%
        dplyr::summarize(control_count = paste0(control_count, collapse = ";"), treatment_count = paste0(treatment_count, collapse = ";"))

      gene_stats_merged <- gene.stats %>%
        plyr::rbind.fill(gLFC_sep_fillup) %>%
        dplyr::filter(contrast_id %in% contrast_ids) %>%
        dplyr::mutate(p_value = ifelse(p_negative <= p_positive, p_negative, p_positive),
               fdr=ifelse(fdr_negative <= fdr_positive, fdr_negative, fdr_positive),
               guides=ifelse(guides_negative >= guides_positive, guides_negative, guides_positive),
               guides_good=ifelse(guides_good_negative >= guides_good_positive, guides_good_negative, guides_good_positive)) %>%
        dplyr::select(contrast_id, gene_id, lfc, p_value, p_positive, p_negative, fdr, fdr_positive, fdr_negative, effect_essentialome, lfc_scaled, lfc_zscore, lfc_zscore_mad,
                      gene_lfc_improved_strict, gene_lfc_improved_relaxed, gene_effect_essentialome_improved_strict, gene_effect_essentialome_improved_relaxed, guides, guides_good,
                      LFC_seperate_mean, LFC_seperate_replicates, p_value_monte_carlo_rank_mean, p_value_monte_carlo_rank_mean_adjusted) %>%
        dplyr::left_join(genes_norm_counts)

      gene_stats_merged_spread <- gene_stats_merged %>%
        dplyr::select(gene_id) %>%
        dplyr::distinct() %>%
        dplyr::left_join(
          gene_stats_merged %>%
            dplyr::select(contrast_id, gene_id, control_count) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="control_count") %>%
            dplyr::mutate_if(is.numeric, round, 3) %>%
            dplyr::rename_at(dplyr::vars(-gene_id), ~ paste0(., '_CONTROL_COUNT'))
        ) %>%
        dplyr::left_join(
          gene_stats_merged %>%
            dplyr::select(contrast_id, gene_id, treatment_count) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="treatment_count") %>%
            dplyr::mutate_if(is.numeric, round, 3) %>%
            dplyr::rename_at(dplyr::vars(-gene_id), ~ paste0(., '_TREATMENT_COUNT'))
        ) %>%
        dplyr::left_join(
          gene_stats_merged %>%
            dplyr::select(contrast_id, gene_id, lfc) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="lfc") %>%
            dplyr::mutate_if(is.numeric, round, 3) %>%
            dplyr::rename_at(dplyr::vars(-gene_id), ~ paste0(., '_LFC'))
        ) %>%
        dplyr::left_join(
          gene_stats_merged %>%
            dplyr::select(contrast_id, gene_id, effect_essentialome) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="effect_essentialome") %>%
            dplyr::mutate_if(is.numeric, round, 3) %>%
            dplyr::rename_at(dplyr::vars(-gene_id), ~ paste0(., '_EFFECT_ESSENTIALOME'))
        ) %>%
        dplyr::left_join(
          gene_stats_merged %>%
            dplyr::select(contrast_id, gene_id, lfc_scaled) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="lfc_scaled") %>%
            dplyr::mutate_if(is.numeric, round, 3) %>%
            dplyr::rename_at(dplyr::vars(-gene_id), ~ paste0(., '_LFC_SCALED'))
        ) %>%
        dplyr::left_join(
          gene_stats_merged %>%
            dplyr::select(contrast_id, gene_id, lfc_zscore) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="lfc_zscore") %>%
            dplyr::mutate_if(is.numeric, round, 3) %>%
            dplyr::rename_at(dplyr::vars(-gene_id), ~ paste0(., '_LFC_ZSCORE'))
        ) %>%
        dplyr::left_join(
          gene_stats_merged %>%
            dplyr::select(contrast_id, gene_id, lfc_zscore_mad) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="lfc_zscore_mad") %>%
            dplyr::mutate_if(is.numeric, round, 3) %>%
            dplyr::rename_at(dplyr::vars(-gene_id), ~ paste0(., '_LFC_ZSCORE_MAD'))
        ) %>%
        dplyr::left_join(
          gene_stats_merged %>%
            dplyr::select(contrast_id, gene_id, p_value) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="p_value") %>%
            dplyr::rename_at(dplyr::vars(-gene_id), ~ paste0(., '_P'))
        ) %>%
        dplyr::left_join(
          gene_stats_merged %>%
            dplyr::select(contrast_id, gene_id, p_positive) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="p_positive") %>%
            dplyr::rename_at(dplyr::vars(-gene_id), ~ paste0(., '_P_POS'))
        ) %>%
        dplyr::left_join(
          gene_stats_merged %>%
            dplyr::select(contrast_id, gene_id, p_negative) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="p_negative") %>%
            dplyr::rename_at(dplyr::vars(-gene_id), ~ paste0(., '_P_NEG'))
        ) %>%
        dplyr::left_join(
          gene_stats_merged %>%
            dplyr::select(contrast_id, gene_id, fdr) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="fdr") %>%
            dplyr::rename_at(dplyr::vars(-gene_id), ~ paste0(., '_FDR'))
        ) %>%
        dplyr::left_join(
          gene_stats_merged %>%
            dplyr::select(contrast_id, gene_id, fdr_positive) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="fdr_positive") %>%
            dplyr::rename_at(dplyr::vars(-gene_id), ~ paste0(., '_FDR_POS'))
        ) %>%
        dplyr::left_join(
          gene_stats_merged %>%
            dplyr::select(contrast_id, gene_id, fdr_negative) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="fdr_negative") %>%
            dplyr::rename_at(dplyr::vars(-gene_id), ~ paste0(., '_FDR_NEG'))
        ) %>%
        dplyr::left_join(
          gene_stats_merged %>%
            dplyr::select(contrast_id, gene_id, guides) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="guides") %>%
            dplyr::rename_at(dplyr::vars(-gene_id), ~ paste0(., '_GUIDES'))
        ) %>%
        dplyr::left_join(
          gene_stats_merged %>%
            dplyr::select(contrast_id, gene_id, guides_good) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="guides_good") %>%
            dplyr::rename_at(dplyr::vars(-gene_id), ~ paste0(., '_GUIDES_GOOD'))
        ) %>%
        dplyr::left_join(
          gene_stats_merged %>%
            dplyr::select(contrast_id, gene_id, LFC_seperate_mean) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="LFC_seperate_mean") %>%
            dplyr::rename_at(dplyr::vars(-gene_id), ~ paste0(., '_LFC_seperate_mean'))
        ) %>%
        dplyr::left_join(
          gene_stats_merged %>%
            dplyr::select(contrast_id, gene_id, LFC_seperate_replicates) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="LFC_seperate_replicates") %>%
            dplyr::rename_at(dplyr::vars(-gene_id), ~ paste0(., '_LFC_seperate_replicates'))
        ) %>%
        dplyr::left_join(
          gene_stats_merged %>%
            dplyr::select(contrast_id, gene_id, p_value_monte_carlo_rank_mean) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="p_value_monte_carlo_rank_mean") %>%
            dplyr::rename_at(dplyr::vars(-gene_id), ~ paste0(., '_p_value_monte_carlo_rank_mean'))
        ) %>%
        dplyr::left_join(
          gene_stats_merged %>%
            dplyr::select(contrast_id, gene_id, p_value_monte_carlo_rank_mean_adjusted) %>%
            tidyr::pivot_wider(names_from="contrast_id", values_from="p_value_monte_carlo_rank_mean_adjusted") %>%
            dplyr::rename_at(dplyr::vars(-gene_id), ~ paste0(., '_p_value_monte_carlo_rank_mean_adjusted'))
        )

      if(calc_improved_geneLFC){
        gene_stats_merged_spread <- gene_stats_merged_spread %>%
          dplyr::left_join(
            gene_stats_merged %>%
              dplyr::select(contrast_id, gene_id, gene_lfc_improved_strict, gene_lfc_improved_relaxed, gene_effect_essentialome_improved_strict, gene_effect_essentialome_improved_relaxed) %>%
              tidyr::pivot_wider(names_from="contrast_id", values_from=c(gene_lfc_improved_strict, gene_lfc_improved_relaxed,
                                                                         gene_effect_essentialome_improved_strict, gene_effect_essentialome_improved_relaxed),
                                 names_glue="{contrast_id}_{.value}"))
      }

      gene_stats_merged_spread <- gene_stats_merged_spread %>%
        dplyr::left_join(features %>% dplyr::select(gene_id, symbol, entrez_id,  matches("essentialome_class")) %>% dplyr::distinct()) %>%
        dplyr::select(-gene_id) %>%
        dplyr::arrange(symbol)

      gene_stats_merged_spread_final <- gene_stats_merged_spread %>%
        dplyr::select(symbol, entrez_id, matches("essentialome_class"))

      for(x in 1:length(contrast_ids)){
        type <- contrasts %>%
          dplyr::filter(contrast_id == contrast_ids[x]) %>%
          .$type %>%
          unlist %>%
          unique

        if(length(type) == 1L && !is.na(type) && type == "facs_based"){
          gene_stats_merged_spread_final <- gene_stats_merged_spread_final %>%
            cbind(gene_stats_merged_spread %>%
                    dplyr::select(ends_with(paste0(contrast_ids[x], c("_CONTROL_COUNT", "_TREATMENT_COUNT", "_LFC", "_EFFECT_ESSENTIALOME", "_LFC_SCALED", "_LFC_ZSCORE", "_LFC_ZSCORE_MAD",
                                                                      "_gene_lfc_improved_strict", "_gene_lfc_improved_relaxed", "_gene_effect_essentialome_improved_strict", "_gene_effect_essentialome_improved_relaxed",
                                                                      "_P_POS", "_FDR_POS","_P_NEG", "_FDR_NEG", "_GUIDES", "_GUIDES_GOOD",
                                                                      "_LFC_seperate_mean","_LFC_seperate_replicates",
                                                                      "_p_value_monte_carlo_rank_mean", "_p_value_monte_carlo_rank_mean_adjusted")))))
        }else{
          gene_stats_merged_spread_final <- gene_stats_merged_spread_final %>%
            cbind(gene_stats_merged_spread %>%
                    dplyr::select(ends_with(paste0(contrast_ids[x], c("_CONTROL_COUNT", "_TREATMENT_COUNT", "_LFC", "_EFFECT_ESSENTIALOME", "_LFC_SCALED", "_LFC_ZSCORE", "_LFC_ZSCORE_MAD",
                                                                      "_gene_lfc_improved_strict", "_gene_lfc_improved_relaxed", "_gene_effect_essentialome_improved_strict", "_gene_effect_essentialome_improved_relaxed",
                                                                      "_P", "_FDR", "_GUIDES", "_GUIDES_GOOD",
                                                                      "_LFC_seperate_mean","_LFC_seperate_replicates",
                                                                      "_p_value_monte_carlo_rank_mean", "_p_value_monte_carlo_rank_mean_adjusted")))))
        }

      }

      gene_stats_merged_spread_final<-gene_stats_merged_spread_final[colSums(!is.na(gene_stats_merged_spread_final)) > 0]
      guide_stats_merged_spread_final<-guide_stats_merged_spread_final[colSums(!is.na(guide_stats_merged_spread_final)) > 0]


      if (has_gene_stats) readr::write_tsv(gene_stats_merged_spread_final, file = paste0(outdir, "/merged_gene_stats_", table_name, ".txt"), col_names = T)
      if (has_guide_stats) readr::write_tsv(guide_stats_merged_spread_final, file = paste0(outdir, "/merged_guide_stats_", table_name, ".txt"), col_names = T)
    }

  } else {
    message("Skipping merged statistics tables: features, contrasts and statistics are required.")
  }

  if (is.null(counts) || nrow(counts) == 0L) {
    message("Skipping normalized counts tables: counts are missing.")
    return(invisible(NULL))
  }
  #save normalized counts table
  if (!is.null(features)) {
    keys <- c("guide_id", intersect("library_id", intersect(names(features), names(counts))))
    counts <- dplyr::semi_join(counts, features, by = keys)
  }
  if (anyDuplicated(counts[c("guide_id", "gene_id", "sample_id")])) {
    message("Skipping normalized counts tables: repeated guide/sample observations are retained in counts.rda.")
    return(invisible(NULL))
  }
  counts_spread <- counts %>%
    dplyr::select(guide_id, gene_id, sample_id, count) %>%
    tidyr::pivot_wider(names_from = "sample_id", values_from="count", values_fill = 0)

  data <- counts_spread %>%
    dplyr::select(-guide_id, -gene_id)
  meta <- data.frame(row.names = colnames(data))

  index_represented <- rowMeans(data) > 0
  data <- data[index_represented,] + 1
  counts_spread <- counts_spread[index_represented,]

  # Size-factor normalization does not require a sample/group design. An
  # intercept-only design also permits libraries represented by a single sample.
  dds <- DESeq2::DESeqDataSetFromMatrix(countData = data, colData = meta, design = ~ 1)
  dds <- DESeq2::estimateSizeFactors(dds)

  counts_spread_normalized <- counts_spread %>%
    dplyr::select(guide_id, gene_id) %>%
    cbind(round(DESeq2::counts(dds, normalized=TRUE),3))

  readr::write_tsv(counts_spread_normalized, file = paste0(outdir, "/counts_median_normalized.txt"), col_names = T)

  #CPM normalization
  ncols <- counts_spread %>% ncol
  counts_stripped <- counts_spread[,3:ncols]
  ncols <- counts_stripped %>% ncol
  scaling_factors <- (counts_stripped %>% colSums())/1000000 %>% as.numeric()
  counts_stripped_scaled<-counts_stripped
  for(i in 1:ncols){
    counts_stripped_scaled[,i]<-(counts_stripped[,i]/scaling_factors[i]) %>% round(digits = 3)
  }
  CPM <- counts_spread[,1:2] %>% cbind(counts_stripped_scaled)

  readr::write_tsv(CPM, file = paste0(outdir, "/counts_per_million_normalized.txt"), col_names = T)


}
