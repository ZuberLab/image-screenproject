#' Calculate improved gene-level LFC by removing inefficient and off-target guides
#'
#'
#' @importFrom magrittr "%>%"
#' @export

has_fractional <- function(x) {
  is.numeric(x) && any(!is.na(x) & (x %% 1 != 0))
}

guide_analysis_chromosomal_position <- function(guide.stats, features, contrasts, sgRNA_cutting_positions_path, CNA_database_file, outdir) {
  
  library(tidyverse)
  library(scales)
  library(ggrepel)
  
  sgRNA_cutting_positions <- read_tsv(sgRNA_cutting_positions_path) %>%
    dplyr::select(entrez_id=EntrezID, sequence=first_sgRNA_mature, sequence_matching=matching_sgRNA_mature, first_pos=first_sgRNA_position, matching_pos=matching_sgRNA_Position) 

  features_cutting_info <- features %>%
    dplyr::mutate(entrez_id = as.numeric(entrez_id)) %>%
    dplyr::left_join(sgRNA_cutting_positions) %>%
    dplyr::rowwise() %>%
    dplyr::mutate(first_chr = ifelse(!is.na(first_pos), first_pos %>% str_split(":") %>% lapply("[[", 1) %>% unlist %>% str_remove("chr") %>% as.numeric, NA),
           first_cutting = ifelse(!is.na(first_pos),first_pos %>% str_split(":") %>% lapply("[[", 2) %>% str_split("-") %>% lapply("[[", 1) %>% unlist %>% as.numeric,NA),
           matching_chr = ifelse(!is.na(first_pos),first_pos %>% str_split(":") %>% lapply("[[", 1) %>% unlist %>% str_remove("chr") %>% as.numeric,NA),
           matching_cutting = ifelse(!is.na(first_pos),first_pos %>% str_split(":") %>% lapply("[[", 2) %>% str_split("-") %>% lapply("[[", 1) %>% unlist %>% as.numeric,NA))
  
  dir.create(outdir)
  for(i in 1:nrow(contrasts)){
    c <- contrasts[i,]
    contrast_id_target <- c$contrast_id %>% unlist
    cell_line <- c$cellline_name %>% unlist
    
    dir.create(paste0(outdir, contrast_id_target, "/"))
    print(paste0("Processing ", contrast_id_target))
    con_cell_lines <- DBI::dbConnect(drv = RSQLite::SQLite(), dbname = CNA_database_file)
    
    cell_line_id_target<- con_cell_lines %>%
      tbl("cell_line_meta") %>%
      dplyr::filter(cell_line_name == cell_line) %>%
      collect() %>%
      .$cell_line_id
    
    CNA_info <- con_cell_lines %>%
      tbl("cell_line_gene_cnv") %>%
      dplyr::filter(cell_line_id == cell_line_id_target) %>%
      collect() %>%
      group_by(entrez_id) %>%
      summarize(total_copy_number = mean(total_copy_number))
    
    guides <- guide.stats %>%
      dplyr::filter(contrast_id %in% contrast_id_target) %>%
      dplyr::left_join(features_cutting_info %>% dplyr::select(guide_id, entrez_id, symbol, first_chr, matching_chr, first_cutting, matching_cutting)) %>%
      dplyr::select(first_chr, matching_chr, first_cutting, matching_cutting, guide_id, entrez_id, symbol, lfc) %>%
      dplyr::left_join(CNA_info) %>%
      dplyr::filter(!is.na(first_chr), !is.na(first_cutting), !is.na(total_copy_number))
    
    # Compute overall maximum and minimum median LFC across all bins
    max_lfc_all <- max(guides$lfc, na.rm = TRUE) %>% round(1)
    min_lfc_all <- min(guides$lfc, na.rm = TRUE) %>% round(1)
    
    # Compute the observed min and max of copy_number
    max_cn <- max(guides$total_copy_number, na.rm = TRUE) %>% round(1)
  
    # Define thresholds: full red is reached at halfway from 2 to the max,
    # and full blue is reached at halfway from 2 to the min.
    upper_threshold <- 2 + (max_cn - 2) / 4 %>% round(1)
  
    ### binning per region ###
    guides_summary_binned_region <- guides %>%
      # Create a bin identifier: bin_start defines the beginning of each 1000kb bin
      dplyr::mutate(bin_start = floor((first_cutting - 1) / 1000000) * 1000000,
             bin_end   = bin_start + 999999) %>%  # optional: to know the bin end
      dplyr::group_by(first_chr, bin_start, bin_end) %>%
      dplyr::summarise(bin = cur_group_id(), 
                bin_range  = paste0(unique(bin_start), "-", unique(bin_end)),
                mean_lfc   = mean(lfc, na.rm = TRUE),
                median_lfc = median(lfc, na.rm = TRUE),
                sd_lfc     = sd(lfc, na.rm = TRUE),
                max_lfc    = max(lfc, na.rm = TRUE),
                min_lfc    = min(lfc, na.rm = TRUE),
                count      = n(),
                mean_cn = mean(total_copy_number, na.rm = T),
                median_cn = median(total_copy_number, na.rm = T),
                sd_cn = sd(total_copy_number, na.rm = T),
                max_cn = max(total_copy_number, na.rm = T),
                min_cn = min(total_copy_number, na.rm = T),
                .groups    = "drop")   %>%
      dplyr::mutate(across(where(has_fractional), ~ round(.x, 2)),
             highlight = (median_cn > 2) & 
               (median_lfc > (max_lfc_all / 3) | median_lfc < (min_lfc_all / 3)))
    
    p_region <- ggplot(guides_summary_binned_region, aes(x = bin_start, y = median_lfc, color = median_cn)) +
      geom_point(size = 1) +
      geom_hline(yintercept = 0, linetype = "dashed") +
      facet_wrap(~ first_chr, scales = "free_x") +
      # Add labels to the highlighted bins using the bin_range column
      coord_cartesian(clip = "off") +
      geom_text_repel(data = filter(guides_summary_binned_region, highlight),
                      aes(label = bin_start),
                      size = 1, 
                      color = "black", 
                      max.overlaps = Inf, 
                      ylim = c(-Inf, Inf),
                      segment.linetype = 5,
                      segment.size = 0.1) +
      scale_color_gradientn(
        colors = c("red", "darkgrey", "blue","blue"),
        # Map the lower threshold, default (2) and upper threshold onto 0-1 scale.
        values = rescale( c(0, 2, upper_threshold, max_cn)),
        # The full scale goes from the observed minimum to maximum.
        limits = c(0, max_cn),
        # Set legend breaks to show min, lower threshold, 2, upper threshold, and max.
        breaks = c(0, 2, upper_threshold, max_cn),
        oob = squish
      ) +    
      labs(
        x = "Bin Start Position",
        y = "Median LFC",
        color = "Median Copy Number",
        title = "Region-Binned Signal by Chromosome"
      ) +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 90, hjust = 1), panel.spacing.y = unit(1, "cm"))
    
    ### binning per CN group ###
    guides_summary_binned_CN <- guides %>%
      dplyr::group_by(first_chr) %>%
      dplyr::arrange(first_cutting, .by_group = TRUE) %>%
      # Create a bin identifier that increments whenever copy_number changes.
      dplyr::mutate(bin = 1 + cumsum(lag(total_copy_number, default = first(total_copy_number)) != total_copy_number)) %>%
      # Group by chromosome and the contiguous bin of identical copy_number
      dplyr::group_by(first_chr, bin, total_copy_number, .add = TRUE) %>%
      dplyr::summarise(
        bin_start = min(first_cutting),
        bin_end   = max(first_cutting),
        bin_range  = paste0(min(first_cutting), "-", max(first_cutting)),
        mean_lfc       = mean(lfc, na.rm = TRUE),
        median_lfc     = median(lfc, na.rm = TRUE),
        sd_lfc         = sd(lfc, na.rm = TRUE),
        max_lfc    = max(lfc, na.rm = TRUE),
        min_lfc    = min(lfc, na.rm = TRUE),
        count          = n(),
        .groups        = "drop"
      ) %>%
      dplyr::mutate(across(where(has_fractional), ~ round(.x, 2)),
             highlight = (total_copy_number > 2) & 
               (median_lfc > (max_lfc_all / 3) | median_lfc < (min_lfc_all / 3)))
    
    p_CN<-ggplot(guides_summary_binned_CN, aes(color = total_copy_number)) +
      geom_segment(aes(x = bin_start, xend = bin_end, 
                       y = median_lfc, yend = median_lfc),
                   linewidth = 1.5) +
      geom_hline(yintercept = 0, linetype = "dashed") +
      facet_wrap(~ first_chr, scales = "free_x") +
      # Add labels to the highlighted bins using the bin_range column
      coord_cartesian(clip = "off") +
      geom_text_repel(data = filter(guides_summary_binned_CN, highlight),
                      aes(x = bin_start, y = median_lfc, label = bin_start),
                      size = 1, 
                      color = "black", 
                      max.overlaps = Inf, 
                      ylim = c(-Inf, Inf),
                      segment.linetype = 5,
                      segment.size = 0.1) +
      scale_color_gradientn(
        colors = c("red", "darkgrey", "blue","blue"),
        # Map the lower threshold, default (2) and upper threshold onto 0-1 scale.
        values = rescale( c(0, 2, upper_threshold, max_cn)),
        # The full scale goes from the observed minimum to maximum.
        limits = c(0, max_cn),
        # Set legend breaks to show min, lower threshold, 2, upper threshold, and max.
        breaks = c(0, 2, upper_threshold, max_cn),
        oob = squish
      ) +
      labs(
        x = "Bin Start Position",
        y = "Median LFC",
        color = "Median Copy Number",
        title = "CN-Binned Signal by Chromosome"
      ) +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 90, hjust = 1), panel.spacing.y = unit(1, "cm"))
    
    #### binning per 10 guides ###
    guides_summary_binned_guides <- guides %>%
      dplyr::group_by(first_chr) %>% 
      dplyr::arrange(first_cutting, .by_group = TRUE) %>% 
      # assign row numbers within each chromosome
      dplyr::mutate(rn = row_number(),
             total = n(),
             # initial bin: 10 datapoints per bin
             bin = (rn - 1) %/% 10 + 1) %>%
      # determine the maximum bin number for the chromosome
      dplyr::mutate(max_bin = max(bin)) %>%
      # if the last bin has fewer than 5 datapoints (and is not the only bin), merge it with the previous bin
      dplyr::mutate(bin = if_else(bin == max_bin & (total %% 10 < 5) & (total %% 10 > 0),
                           bin - 1, bin)) %>%
      dplyr::group_by(first_chr, bin) %>%
      dplyr::summarise(bin_start  = min(first_cutting),
                bin_end = max(first_cutting),
                bin_range  = paste0(min(first_cutting), "-", max(first_cutting)),
                mean_lfc   = mean(lfc, na.rm = TRUE),
                median_lfc = median(lfc, na.rm = TRUE),
                sd_lfc     = sd(lfc, na.rm = TRUE),
                max_lfc    = max(lfc, na.rm = TRUE),
                min_lfc    = min(lfc, na.rm = TRUE),
                mean_cn = mean(total_copy_number, na.rm = T),
                median_cn = median(total_copy_number, na.rm = T),
                sd_cn = sd(total_copy_number, na.rm = T),
                max_cn = max(total_copy_number, na.rm = T),
                min_cn = min(total_copy_number, na.rm = T),
                count      = n(),
                # Create a bin_range column showing the first and last datapoint positions
                .groups    = "drop") %>%
      dplyr::mutate(across(where(has_fractional), ~ round(.x, 2)),
             highlight = (median_cn > 2) & 
               (median_lfc > (max_lfc_all / 3) | median_lfc < (min_lfc_all / 3)))
    
    p_guides<-ggplot(guides_summary_binned_guides, aes(x = bin_start, y = median_lfc, color = median_cn)) +
      geom_point(size = 1) +
      geom_hline(yintercept = 0, linetype = "dashed") +
      facet_wrap(~ first_chr, scales = "free_x") +
      # Add labels to the highlighted bins using the bin_range column
      coord_cartesian(clip = "off") +
      geom_text_repel(data = filter(guides_summary_binned_guides, highlight),
                      aes(label = bin_start),
                      size = 1, 
                      color = "black", 
                      max.overlaps = Inf, 
                      ylim = c(-Inf, Inf),
                      segment.linetype = 5,
                      segment.size = 0.1) +
      scale_color_gradientn(
        colors = c("red", "darkgrey", "blue","blue"),
        # Map the lower threshold, default (2) and upper threshold onto 0-1 scale.
        values = rescale( c(0, 2, upper_threshold, max_cn)),
        # The full scale goes from the observed minimum to maximum.
        limits = c(0, max_cn),
        # Set legend breaks to show min, lower threshold, 2, upper threshold, and max.
        breaks = c(0, 2, upper_threshold, max_cn),
        oob = squish
      ) +    
      labs(
        x = "Bin Start Position",
        y = "Median LFC",
        color = "Median Copy Number",
        title = "Guide-Binned Signal by Chromosome"
      ) +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 90, hjust = 1), panel.spacing.y = unit(1, "cm"))
    
    #save dfs and plots
    write_tsv(guides_summary_binned_region, paste0(outdir, contrast_id_target, "/", contrast_id_target, "_guides_summary_binned_region.txt"))
    write_tsv(guides_summary_binned_CN, paste0(outdir, contrast_id_target, "/", contrast_id_target, "_guides_summary_binned_CN.txt"))
    write_tsv(guides_summary_binned_guides, paste0(outdir, contrast_id_target, "/", contrast_id_target, "_guides_summary_binned_guides.txt"))
    
    ggsave(plot=p_region, filename = paste0(outdir, contrast_id_target, "/", contrast_id_target, "_guides_summary_binned_region.pdf"), height = 12, width = 12)
    ggsave(plot=p_CN, filename = paste0(outdir, contrast_id_target, "/", contrast_id_target, "_guides_summary_binned_CN.pdf"), height = 12, width = 12)
    ggsave(plot=p_guides, filename = paste0(outdir, contrast_id_target, "/", contrast_id_target, "_guides_summary_binned_guides.pdf"), height = 12, width = 12)
    
  }  
}
