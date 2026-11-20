#' Calc own guide statistics
#'
#' Calc own guide statistics
#'
#' @importFrom magrittr "%>%"
#' @export

add_own_gene_statistics <- function(gene.stats, guide.stats, negative_control_guides) {
  set.seed(42)
  n_sim <- 100000
  
  contrasts <- unique(gene.stats$contrast_id)
  
  for(i in 1:length(contrasts)){
    guide.stats_buff <- guide.stats %>%
      dplyr::filter(contrast_id == contrasts[i])
    
    gene.stats_buff <- gene.stats %>%
      dplyr::filter(contrast_id == contrasts[i])
    
    min_control_mean <- guide.stats_buff %>%
      dplyr::rowwise() %>%
      dplyr::mutate(control_mean = mean(as.numeric(unlist(stringr::str_split(control_count, pattern = ";"))))) %>%
      dplyr::filter(control_mean > 0) %>%
      .$control_mean %>%
      min()
    
    control_sgRNA_LFCs  <- guide.stats_buff %>%
      dplyr::filter(guide_id %in% negative_control_guides$control_guides) %>%
      dplyr::rowwise() %>%
      dplyr::mutate(control_mean = mean(as.numeric(unlist(stringr::str_split(control_count, pattern = ";"))))) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(control_mean = ifelse(control_mean == 0, min_control_mean, control_mean)) %>%
      dplyr::rowwise() %>%
      dplyr::mutate(LFC = list(log2((as.numeric(unlist(stringr::str_split(treatment_count, pattern = ";")))+1)/(control_mean+1)))) %>%
      .$LFC %>%
      unlist
    
    median_control_sgRNA_LFCs <- median(control_sgRNA_LFCs)
    
    if(!is.null(control_sgRNA_LFCs)){
      
      genes <- unique(guide.stats_buff$gene_id)
      
      guide.stats_buff <- guide.stats_buff %>%
        dplyr::rowwise() %>%
        dplyr::mutate(control_mean = mean(as.numeric(unlist(stringr::str_split(control_count, pattern = ";"))))) %>%
        dplyr::ungroup() %>%
        dplyr::mutate(control_mean = ifelse(control_mean == 0, min_control_mean, control_mean)) %>%
        dplyr::rowwise() %>%
        dplyr::mutate(LFC_seperate_replicates=list(round(log2((as.numeric(unlist(stringr::str_split(treatment_count, pattern = ";")))+1)/(control_mean+1)),2)),
                      LFC_seperate_replicates_centered=list(unlist(LFC_seperate_replicates)-median_control_sgRNA_LFCs)) %>%
        dplyr::group_by(contrast_id, gene_id) %>%
        dplyr::summarize(lfc_manually=mean(lfc), 
                         effect_essentialome_manually=mean(effect_essentialome), 
                         LFC_seperate_replicates=list(as.numeric(unlist(LFC_seperate_replicates))), 
                         LFC_seperate_replicates_centered=list(as.numeric(unlist(LFC_seperate_replicates_centered))))
      
      # known reference distribution
      reference_distribution <- control_sgRNA_LFCs
      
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
      
      sample_size_gene <- median(guide.stats_buff$LFC_seperate_replicates %>% lapply(length) %>% unlist)
      
      # Simulate the null distribution of the rank-mean statistic for the given sample size
      simulated_statistics_gene <- replicate(n_sim, {
        # Draw a random sample from the reference distribution with replacement
        simulated_sample <- sample(reference_distribution, sample_size_gene, replace = TRUE)
        # Calculate the rank-mean statistic (W) for the simulated sample
        calculate_rank_mean_statistic(simulated_sample,reference_distribution)
      })
      
      # Calculate the mean of the simulated statistics (center of the null distribution)
      simulated_mean_gene <- mean(simulated_statistics_gene)
      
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
      
      
      guide.stats_buff_gene_all <- foreach::foreach(z=1:length(genes), .combine=rbind, .packages=c("dplyr")) %dopar% {
        #do other things if you want
        tempMatrix = guide.stats_buff %>%
          dplyr::filter(gene_id == genes[z]) %>%
          dplyr::mutate(p_value_monte_carlo_rank_mean = ifelse(length(as.numeric(unlist(LFC_seperate_replicates)))>=1, 
                                                              perform_monte_carlo_test(as.numeric(unlist(LFC_seperate_replicates)), simulated_statistics_gene, simulated_mean_gene),
                                                              NA))
        
        tempMatrix #Equivalent to finalMatrix = rbind(finalMatrix, tempMatrix)
      }
      
      
      guide.stats_buff_gene_all$p_value_monte_carlo_rank_mean_adjusted <- stats::p.adjust(guide.stats_buff_gene_all$p_value_monte_carlo_rank_mean, method = "fdr")

      gene.stats_buff <- gene.stats_buff %>%
        dplyr::full_join(guide.stats_buff_gene_all, by=c("contrast_id", "gene_id")) %>%
        dplyr::mutate(lfc = ifelse(is.na(lfc), lfc_manually, lfc), effect_essentialome = ifelse(is.na(effect_essentialome), effect_essentialome_manually, effect_essentialome)) %>%
        dplyr::select(-lfc_manually, -effect_essentialome_manually)
      
      if(i==1){
        gene.stats_buff_all <- gene.stats_buff
      }else{
        gene.stats_buff_all <- gene.stats_buff_all %>%
          rbind(gene.stats_buff)
      }
      print(paste0(contrasts[i], " genes processed. (", i, "/", length(contrasts), ")"))
    }else{
      print("No control sgRNAs found! No p-values were computed!")
    }
  }
    
  gene.stats_buff_all %>% 
    dplyr::rowwise() %>%
    dplyr::mutate(LFC_seperate_mean = ifelse(!is.null(LFC_seperate_replicates), mean(LFC_seperate_replicates), NA),
                  LFC_seperate_replicates = ifelse(!is.null(LFC_seperate_replicates), paste0(LFC_seperate_replicates, collapse=";"), NA),
                  LFC_seperate_mean_centered = ifelse(!is.null(LFC_seperate_replicates_centered), mean(LFC_seperate_replicates_centered), NA),
                  LFC_seperate_replicates_centered = ifelse(!is.null(LFC_seperate_replicates_centered), paste0(LFC_seperate_replicates_centered, collapse=";"), NA)) %>%
    dplyr::ungroup()
}
