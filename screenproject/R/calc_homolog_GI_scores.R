#' Makes screen analysis output tables
#'
#' Makes screen analysis output tables.
#'
#' @importFrom magrittr "%>%"
#' @export

calc_homolog_GI_scores <- function(features, contrasts, guide.stats, outdir) {
  
  dir.create(paste0(outdir, "/homolog_analysis"), showWarnings = FALSE, recursive = TRUE)
  master_table_guides <- NULL
  master_table_genes <- NULL

  for(c in contrasts$contrast_id){
    print(c)
    
    type <- contrasts %>%
      dplyr::filter(contrast_id == c) %>%
      .$type %>%
      unlist %>%
      unique
    
    reference_type <- contrasts %>%
      dplyr::filter(contrast_id == c) %>%
      .$reference_type %>%
      unlist %>%
      unique
    
    guide.stats_buff <- guide.stats %>%
      dplyr::filter(contrast_id == c)
    
    if(!(type == "homolog_dropout" & reference_type == "reference")) {
      
      ctrl_genes <- guide.stats_buff %>%
        dplyr::filter(grepl(pattern = "_DUAL_CONTROL", x=guide_id)) %>%
        dplyr::select(gene_id)
      
      if(type == "homolog_facs_based"){
        guide.stats_buff <- guide.stats_buff %>%
          dplyr::filter(lfc >= 0)
          # dplyr::mutate(lfc = ifelse(lfc <= 0, 0, lfc))
      }
      
      #get median neg ctrl gLFC
      gLFC_sep_neg_control <- guide.stats_buff %>%
        dplyr::group_by(gene_id) %>%
        dplyr::summarize(lfc = mean(lfc)) %>%
        dplyr::filter(gene_id %in% ctrl_genes$gene_id) %>%
        dplyr::select(gene_id, lfc) %>% 
        dplyr::distinct() %>%
        .$lfc
      
      median_neg_ctrl<-  median(gLFC_sep_neg_control)
      
      #get median pos ctrl gLFC
      gLFC_sep_pos_control <- guide.stats_buff %>%
        dplyr::group_by(gene_id) %>%
        dplyr::summarize(lfc = mean(lfc)) %>% 
        dplyr::select(gene_id, lfc) %>% 
        dplyr::distinct() %>%
        .$lfc
      
      if(type == "homolog_facs_based"){
        median_pos_ctrl_top_percent <- median(sort(gLFC_sep_pos_control,decreasing = T)[1:(length(gLFC_sep_pos_control)*0.01)])
        
        #add scaled LFC guide
        guide.stats_buff <- guide.stats_buff %>% 
          dplyr::mutate(effect_essentialome = round(1 * (lfc - median_neg_ctrl) / (median_pos_ctrl_top_percent - median_neg_ctrl), 3))
        
      }else{
        median_pos_ctrl_top_percent <- median(sort(gLFC_sep_pos_control)[1:(length(gLFC_sep_pos_control)*0.01)])
        
        #add scaled LFC guide
        guide.stats_buff <- guide.stats_buff %>% 
          dplyr::mutate(effect_essentialome = round(-1 * (lfc - median_neg_ctrl) / (median_pos_ctrl_top_percent - median_neg_ctrl), 3))
      }
      
    }
    
    guide.stats.filtered.single <- guide.stats_buff %>%
      dplyr::filter(grepl(pattern = "_CONTROL_", x=guide_id) & !grepl(pattern = "_DUAL_CONTROL_", x=guide_id)) %>%
      tidyr::separate(guide_id, into = c("dummy1", "dummy2", "guide_control", "guide_gene"), sep = "_", remove = F) %>%
      tidyr::separate(gene_id, into = c("gene", "control"), sep = "_", remove = T) %>%
      dplyr::select(contrast_id, guide_id, gene, guide_gene, control, guide_control, effect_essentialome, lfc)
    
    guide.stats.filtered.paired.control <- guide.stats_buff %>%
      dplyr::filter(grepl(pattern = "_DUAL_CONTROL_", x=guide_id)) %>%
      tidyr::separate(guide_id, into = c("gene", "dummy1", "dummy2", "guide_control2", "guide_control1"), sep = "_", remove = F) %>%
      dplyr::select(contrast_id, guide_id, gene, guide_control1, guide_control2, effect_essentialome, lfc)
    
    guide.stats.filtered.paired <- guide.stats_buff %>%
      dplyr::filter(!grepl(pattern = "_CONTROL_", x=guide_id) & !grepl(pattern = "_DUAL_CONTROL_", x=guide_id)) %>%
      tidyr::separate(guide_id, into = c("gene", "homolog", "guide_gene", "guide_homolog"), sep = "_", remove = F) %>%
      dplyr::arrange(gene_id) %>%
      dplyr::select(contrast_id, guide_id, gene, homolog, guide_gene, guide_homolog, effect_essentialome, lfc)
    
    #CS preperations for paired and single KO
    guide.stats.filtered.single.CS.gene <- guide.stats.filtered.single %>%
      dplyr::group_by(contrast_id, gene, control) %>%
      dplyr::summarise(scaled_CS_single_gene=mean(effect_essentialome),
                       unscaled_CS_single_gene=mean(lfc))
    
    guide.stats.filtered.single.CS.guide <- guide.stats.filtered.single %>%
      dplyr::select(contrast_id, guide_gene, effect_essentialome, lfc) %>%
      dplyr::rename(scaled_CS_single_guide=effect_essentialome,
                    unscaled_CS_single_guide=lfc)
    
    guide.stats.filtered.paired.control.CS <- guide.stats.filtered.paired.control %>%
      dplyr::group_by(contrast_id, gene) %>%
      dplyr::summarize(scaled_CS_dual_control=mean(effect_essentialome),
                       unscaled_CS_dual_control=mean(lfc))
    
    #Expected CS for paired and single KO
    guide.stats.filtered.paired.ECS <- guide.stats.filtered.paired %>%
      dplyr::left_join(guide.stats.filtered.single.CS.gene, by=c("contrast_id" = "contrast_id", "homolog"="gene")) %>%
      dplyr::left_join(guide.stats.filtered.single.CS.guide, by=c("contrast_id" = "contrast_id", "guide_homolog"="guide_gene")) %>%
      dplyr::left_join(guide.stats.filtered.single.CS.gene, by=c("contrast_id" = "contrast_id", "gene"="gene")) %>%
      dplyr::left_join(guide.stats.filtered.single.CS.guide, by=c("contrast_id" = "contrast_id", "guide_gene"="guide_gene")) %>%
      dplyr::left_join(guide.stats.filtered.paired.control.CS, by=c("contrast_id" = "contrast_id","control.x"="gene")) %>%
      dplyr::left_join(guide.stats.filtered.paired.control.CS, by=c("contrast_id" = "contrast_id","control.y"="gene")) %>%
      dplyr::mutate(
        scaled_CS_single_gene.x = ifelse(!is.na(scaled_CS_single_guide.x), scaled_CS_single_guide.x, scaled_CS_single_gene.x),
        scaled_CS_single_gene.y = ifelse(!is.na(scaled_CS_single_guide.y), scaled_CS_single_guide.y, scaled_CS_single_gene.y),
        unscaled_CS_single_gene.x = ifelse(!is.na(unscaled_CS_single_guide.x), unscaled_CS_single_guide.x, unscaled_CS_single_gene.x),
        unscaled_CS_single_gene.y = ifelse(!is.na(unscaled_CS_single_guide.y), unscaled_CS_single_guide.y, unscaled_CS_single_gene.y),
        # ECS = (CS_single_gene.x - CS_dual_control.x) + (CS_single_gene.y - CS_dual_control.y),
        scaled_ECS = (scaled_CS_single_gene.x) + (scaled_CS_single_gene.y),
        delta_scaled_ECS = effect_essentialome - scaled_ECS,
        unscaled_ECS = (unscaled_CS_single_gene.x) + (unscaled_CS_single_gene.y),
        delta_unscaled_ECS = lfc - unscaled_ECS,
        # Bliss_expected = ((CS_single_gene.x - CS_dual_control.x) + (CS_single_gene.y - CS_dual_control.y)) - ((CS_single_gene.x - CS_dual_control.x) * (CS_single_gene.y - CS_dual_control.y)),
        Bliss_expected = ((scaled_CS_single_gene.x) + (scaled_CS_single_gene.y)) - ((scaled_CS_single_gene.x) * (scaled_CS_single_gene.y)),
        delta_Bliss_expected = effect_essentialome - Bliss_expected) %>%
      dplyr::select(-scaled_CS_single_guide.x, -scaled_CS_single_guide.y, -unscaled_CS_single_guide.x, -unscaled_CS_single_guide.y) %>%
      dplyr::mutate_if(is.numeric, round, 3)
    
    pdf(paste0(outdir, "/homolog_analysis/", c , "_plots.pdf"), width = 12, height = 9)
    
    PerformanceAnalytics::chart.Correlation(guide.stats.filtered.paired.ECS[,c("effect_essentialome", 
                                                                               "scaled_CS_single_gene.x", 
                                                                               "scaled_CS_single_gene.y", 
                                                                               "scaled_CS_dual_control.x", 
                                                                               "scaled_CS_dual_control.y", 
                                                                               "scaled_ECS", 
                                                                               "Bliss_expected")], histogram=TRUE, pch=19)
    
    guide.stats.filtered.single.ECS <- guide.stats.filtered.single %>%
      dplyr::left_join(guide.stats.filtered.single.CS.gene %>% dplyr::rename(), by=c("contrast_id" = "contrast_id", "gene"="gene", "control"="control")) %>%
      dplyr::left_join(guide.stats.filtered.paired.control.CS, by=c("contrast_id" = "contrast_id","control"="gene")) %>%
      dplyr::mutate(
        # ECS = CS_single_gene - CS_dual_control,
        scaled_ECS = scaled_CS_single_gene,
        delta_scaled_ECS = effect_essentialome - scaled_ECS,
        unscaled_ECS = unscaled_CS_single_gene,
        delta_unscaled_ECS = lfc - unscaled_ECS,
        # Bliss_expected = (CS_single_gene + CS_dual_control) - (CS_single_gene * CS_dual_control),
        # delta_Bliss_expected = effect_essentialome - Bliss_expected
        )
    
    guide.stats.filtered.paired.ECS.long <- guide.stats.filtered.paired.ECS %>% 
      tidyr::pivot_longer(cols = c("effect_essentialome", 
                            "scaled_CS_single_gene.x", 
                            "scaled_CS_single_gene.y", 
                            "scaled_CS_dual_control.x", 
                            "scaled_CS_dual_control.y", 
                            "scaled_ECS", 
                            "Bliss_expected"))
    
    p<-ggplot2::ggplot(guide.stats.filtered.paired.ECS.long,ggplot2::aes(x=value, y=name, fill=name)) +
      ggridges::geom_density_ridges() +
      ggplot2::xlim(-2, 1) +
      ggplot2::theme_minimal()
    print(p)
    
    guide.stats.filtered.single.ECS.long <- guide.stats.filtered.single.ECS %>% 
      tidyr::pivot_longer(cols = c("effect_essentialome", 
                            "scaled_CS_single_gene", 
                            "scaled_CS_dual_control", 
                            "scaled_ECS", 
                            "delta_scaled_ECS"))
    
    p<-ggplot2::ggplot(guide.stats.filtered.single.ECS.long,ggplot2::aes(x=value, y=name, fill=name)) +
      ggridges::geom_density_ridges() +
      ggplot2::xlim(-2, 1) +
      ggplot2::theme_minimal()
    print(p)
    
    #linear regression of single targeting controls
    p<-ggplot2::ggplot(guide.stats.filtered.single.ECS,ggplot2::aes(scaled_ECS, effect_essentialome)) +
      ggplot2::geom_point() +
      ggplot2::geom_smooth(method='lm', formula= y~x) +
      ggplot2::theme_minimal() +
      ggplot2::stat_density_2d(ggplot2::aes(fill = ..level..), geom="polygon") +
      ggplot2::geom_density_2d(linewidth = 0.25, colour = "black")+
      ggplot2::scale_fill_viridis_c()
    print(p)
    
    control_regression <- stats::lm(effect_essentialome ~ scaled_ECS, data = guide.stats.filtered.single.ECS)
    residuals_model<-data.frame(prediction=stats::fitted(control_regression), residual= stats::resid(control_regression))
    
    p<-ggplot2::ggplot(residuals_model,ggplot2::aes(prediction, residual)) +
      ggplot2::geom_point() +
      ggplot2::theme_minimal() +
      ggplot2::stat_density_2d(ggplot2::aes(fill = ..level..), geom="polygon") +
      ggplot2::geom_density_2d(linewidth = 0.25, colour = "black")+
      ggplot2::scale_fill_viridis_c()
    print(p)
    
    p<-ggplot2::ggplot(residuals_model,ggplot2::aes(residual)) +
      ggplot2::geom_histogram(ggplot2::aes(y=..density..), alpha=0.5, bins = 100,
                     position="identity")+
      ggplot2::geom_density(alpha=.2) +
      ggplot2::theme_minimal()
    print(p)
    
    p<-ggpubr::ggqqplot(residuals_model, x = "residual") +
      ggplot2::theme_minimal()
    print(p)
    

    #GI scores for single
    guide.stats.filtered.single.ECS.GI <- guide.stats.filtered.single.ECS %>%
      dplyr::mutate(
        GI_score = unname(round(effect_essentialome - stats::predict(control_regression, newdata = guide.stats.filtered.single.ECS),2))
      )
  
    p<-ggplot2::ggplot(guide.stats.filtered.single.ECS.GI,ggplot2::aes(GI_score)) +
      ggplot2::geom_histogram(ggplot2::aes(y=..density..), alpha=0.5, bins = 100,
                     position="identity")+
      ggplot2::geom_density(alpha=.2) +
      ggplot2::theme_minimal()
    print(p)
    
    #GI scores for paired
    guide.stats.filtered.paired.ECS.GI <- guide.stats.filtered.paired.ECS %>%
      dplyr::mutate(
        GI_score = unname(round(effect_essentialome - predict(control_regression, newdata = guide.stats.filtered.paired.ECS),2))
      )
    
    guide.stats.filtered.paired.ECS.GI <- guide.stats.filtered.paired.ECS.GI %>%
      dplyr::group_by(contrast_id, guide_id) %>%
      dplyr::filter(!is.na(GI_score)) %>%
      dplyr::ungroup()
    
    genes.filtered.paired.ECS.GI <- guide.stats.filtered.paired.ECS.GI %>%
      dplyr::group_by(contrast_id, gene, homolog, control.x, control.y) %>%
      dplyr::summarize(
        mean_effect_essentialome = round(mean(effect_essentialome),2),
        effect_essentialome = list(effect_essentialome),
        mean_scaled_CS_dual_control.x=round(mean(scaled_CS_dual_control.x),2),
        mean_scaled_CS_single_gene.x=round(mean(scaled_CS_single_gene.x),2),
        mean_scaled_CS_dual_control.y=round(mean(scaled_CS_dual_control.y),2),
        mean_scaled_CS_single_gene.y=round(mean(scaled_CS_single_gene.y),2),
        mean_scaled_ECS = round(mean(scaled_ECS),2),
        mean_delta_scaled_ECS = round(mean(delta_scaled_ECS),2),
        mean_lfc = round(mean(lfc),2),
        lfc = list(lfc),
        mean_unscaled_CS_dual_control.x=round(mean(unscaled_CS_dual_control.x),2),
        mean_unscaled_CS_single_gene.x=round(mean(unscaled_CS_single_gene.x),2),
        mean_unscaled_CS_dual_control.y=round(mean(unscaled_CS_dual_control.y),2),
        mean_unscaled_CS_single_gene.y=round(mean(unscaled_CS_single_gene.y),2),
        mean_unscaled_ECS = round(mean(unscaled_ECS),2),
        mean_delta_unscaled_ECS = round(mean(delta_unscaled_ECS),2),
        mean_Bliss_expected = round(mean(Bliss_expected),2),
        mean_delta_Bliss_expected = round(mean(delta_Bliss_expected),2),
        mean_GI_score = round(mean(GI_score),2),
        GI_scores = list(unlist(GI_score))
      ) %>%
      dplyr::ungroup()
    
    set.seed(42)
    n_sim <- 100000
    
    # known reference distribution
    reference_distribution <- guide.stats.filtered.single.ECS.GI$GI_score
    
    # observed sample
    GI_scores_genes <- genes.filtered.paired.ECS.GI$GI_scores
    GI_scores_guides <- guide.stats.filtered.paired.ECS.GI$GI_score
    
    # Function to calculate the rank-mean statistic (W) for a given sample
    calculate_rank_mean_statistic <- function(sample, reference_distribution) {
      # Combine the sample with the reference distribution
      combined_data <- c(sample, reference_distribution)
      # Get the ranks of the combined data
      ranks <- rank(combined_data)
      # Extract the ranks corresponding to the sample
      sample_ranks <- ranks[1:length(sample)]
      # Calculate the rank-mean statistic (W) for the sample
      W <- mean(sample_ranks)
      return(W)
    }
    
    sample_size_gene <- median(GI_scores_genes %>% lapply(length) %>% unlist)
    # Simulate the null distribution of the rank-mean statistic for the given sample size
    simulated_statistics_gene <- replicate(n_sim, {
      # Draw a random sample from the reference distribution with replacement
      simulated_sample <- sample(reference_distribution, sample_size_gene, replace = TRUE)
      # Calculate the rank-mean statistic (W) for the simulated sample
      calculate_rank_mean_statistic(simulated_sample,reference_distribution)
    })
    
    # Calculate the mean of the simulated statistics (center of the null distribution)
    simulated_mean_gene <- mean(simulated_statistics_gene)
    
    sample_size_guide <- 1
    # Simulate the null distribution of the rank-mean statistic for the given sample size
    simulated_statistics_guide <- replicate(n_sim, {
      # Draw a random sample from the reference distribution with replacement
      simulated_sample <- sample(reference_distribution, sample_size_guide, replace = TRUE)
      # Calculate the rank-mean statistic (W) for the simulated sample
      calculate_rank_mean_statistic(simulated_sample,reference_distribution)
    })
    
    # Calculate the mean of the simulated statistics (center of the null distribution)
    simulated_mean_guide <- mean(simulated_statistics_guide)
    
    # Function to perform Monte Carlo testing for each observed sample using the pre-simulated null distribution
    perform_monte_carlo_test <- function(observed_sample, simulated_statistics, simulated_mean) {
      # Calculate the observed rank-mean statistic (W)
      observed_statistic <- calculate_rank_mean_statistic(observed_sample, reference_distribution)
      # Calculate the two-sided Monte Carlo p-value
      p_value_less <- (sum((simulated_statistics - simulated_mean) <= (observed_statistic - simulated_mean)) + 1)/(n_sim +1)
      p_value_greater <-(sum((simulated_statistics - simulated_mean) >= (observed_statistic - simulated_mean)) + 1)/(n_sim +1)
      p_value <- ifelse(p_value_less <= p_value_greater, p_value_less, p_value_greater)
      return(p_value)
    }
    
    # Loop over each observed sample and perform the Monte Carlo test using the pre-simulated null distribution
    guide.stats.filtered.paired.ECS.GI$p_value_monte_carlo_rank_mean <- GI_scores_guides %>%
      lapply(perform_monte_carlo_test, simulated_statistics_guide, simulated_mean_guide) %>% 
      unlist
    
    genes.filtered.paired.ECS.GI$p_value_monte_carlo_rank_mean <- GI_scores_genes %>%
      lapply(perform_monte_carlo_test, simulated_statistics_gene, simulated_mean_gene) %>% 
      unlist
    
    # Apply Benjamini-Hochberg FDR correction and plot
    guide.stats.filtered.paired.ECS.GI <- guide.stats.filtered.paired.ECS.GI %>%
      dplyr::mutate(FDR = stats::p.adjust(p_value_monte_carlo_rank_mean, method = "BH"))
    
    p<-ggplot2::ggplot(guide.stats.filtered.paired.ECS.GI,ggplot2::aes(x=GI_score, y=-log10(p_value_monte_carlo_rank_mean))) +
      ggplot2::geom_point() +
      ggplot2::theme_minimal()
    print(p)
    
    p<-ggplot2::ggplot(guide.stats.filtered.paired.ECS.GI,ggplot2::aes(x=GI_score, y=-log10(FDR))) +
      ggplot2::geom_point() +
      ggplot2::theme_minimal()
    print(p)
    
    genes.filtered.paired.ECS.GI <- genes.filtered.paired.ECS.GI %>%
      dplyr::mutate(FDR = stats::p.adjust(p_value_monte_carlo_rank_mean, method = "BH"))
    
    p<-ggplot2::ggplot(genes.filtered.paired.ECS.GI,ggplot2::aes(x=mean_GI_score, y=-log10(p_value_monte_carlo_rank_mean))) +
      ggplot2::geom_point() +
      ggplot2::theme_minimal()
    print(p)
    
    p<-ggplot2::ggplot(genes.filtered.paired.ECS.GI,ggplot2::aes(x=mean_GI_score, y=-log10(FDR))) +
      ggplot2::geom_point() +
      ggplot2::theme_minimal()
    print(p)
    
    dev.off() 
    
    genes.filtered.paired.ECS.GI <- genes.filtered.paired.ECS.GI %>% 
      dplyr::rowwise() %>%
      dplyr::mutate(effect_essentialome = paste0(round(effect_essentialome,2), collapse = ";"),
                    lfc = paste0(round(lfc,2), collapse = ";"),
                    GI_scores = paste0(round(GI_scores,2), collapse = ";"))
    
    readr::write_tsv(file = paste0(outdir, "/homolog_analysis/", c , "_guide_GIscores.txt"), guide.stats.filtered.paired.ECS.GI %>% 
                       dplyr::select(-contrast_id))
    readr::write_tsv(file = paste0(outdir, "/homolog_analysis/", c , "_gene_GIscores.txt"), genes.filtered.paired.ECS.GI %>% 
                       dplyr::select(-contrast_id))
    
    if(is.null(master_table_genes) & is.null(master_table_guides)){
      master_table_guides <- guide.stats.filtered.paired.ECS.GI
      master_table_genes <- genes.filtered.paired.ECS.GI
    }else{
      master_table_guides <- master_table_guides %>%
        dplyr::bind_rows(guide.stats.filtered.paired.ECS.GI)
      
      master_table_genes <- master_table_genes %>%
        dplyr::bind_rows(genes.filtered.paired.ECS.GI)
    }
  }
  
  save(master_table_guides, file = file.path(paste0(outdir, "/homolog_analysis/"), "guide.stats.GIscores.rda"))
  save(master_table_genes, file = file.path(paste0(outdir, "/homolog_analysis/"), "gene.stats.GIscores.rda"))
  
  
  
  master_table_guides <- master_table_guides %>%
    tidyr::pivot_wider(names_from = "contrast_id", names_glue = "{contrast_id}_{.value}", 
                       values_from = c("effect_essentialome", "scaled_CS_single_gene.x", "scaled_CS_single_gene.y", "scaled_CS_dual_control.x", "scaled_CS_dual_control.y", 
                                       "lfc", "unscaled_CS_single_gene.x", "unscaled_CS_single_gene.y", "unscaled_CS_dual_control.x", "unscaled_CS_dual_control.y", 
                                       "scaled_ECS", "delta_scaled_ECS", "unscaled_ECS", "delta_unscaled_ECS",
                                       "Bliss_expected", "delta_Bliss_expected", "GI_score", "p_value_monte_carlo_rank_mean", "FDR"))
  
  master_table_genes <- master_table_genes %>%
    tidyr::pivot_wider(names_from = "contrast_id", names_glue = "{contrast_id}_{.value}", 
                       values_from = c("effect_essentialome", "mean_effect_essentialome", "mean_scaled_CS_single_gene.x", "mean_scaled_CS_single_gene.y", "mean_scaled_CS_dual_control.x", "mean_scaled_CS_dual_control.y",
                                       "lfc", "mean_lfc", "mean_unscaled_CS_single_gene.x", "mean_unscaled_CS_single_gene.y", "mean_unscaled_CS_dual_control.x", "mean_unscaled_CS_dual_control.y", 
                                       "mean_scaled_ECS", "mean_delta_scaled_ECS", "mean_unscaled_ECS", "mean_delta_unscaled_ECS", 
                                       "mean_Bliss_expected", "mean_delta_Bliss_expected", "GI_scores", "mean_GI_score", "p_value_monte_carlo_rank_mean", "FDR"))
  
  master_table_guides_ordered <- master_table_guides[,1:7]
  master_table_genes_ordered <- master_table_genes[,1:4]
  
  
  for(c in contrasts$contrast_id){
    master_table_guides_ordered <- master_table_guides_ordered %>%
      dplyr::select(-tidyselect::starts_with(c)) %>%
      cbind(master_table_guides[,8:ncol(master_table_guides)] %>% 
              dplyr::select(tidyselect::starts_with(c)))
    
    master_table_genes_ordered <- master_table_genes_ordered %>%
      dplyr::select(-tidyselect::starts_with(c)) %>%
      cbind(master_table_genes[,5:ncol(master_table_genes)] %>% 
              dplyr::select(tidyselect::starts_with(c)))
  }
  
  readr::write_tsv(file = paste0(outdir, "/homolog_analysis/master_table_guides_GIscores.txt"), master_table_guides_ordered)
  readr::write_tsv(file = paste0(outdir, "/homolog_analysis/master_table_genes_GIscores.txt"), master_table_genes_ordered)
  
}
