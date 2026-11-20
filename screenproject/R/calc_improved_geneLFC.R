#' Calculate improved gene-level LFC by removing inefficient and off-target guides
#'
#'
#' @importFrom magrittr "%>%"
#' @export

calc_improved_geneLFC <- function(guide.stats) {
  
  contrasts <- guide.stats$contrast_id %>% unique
  guide.stats_buff_all<-data.frame()
  for(c in contrasts){
    guide.stats_buff <- guide.stats %>%
      dplyr::filter(contrast_id == c)
    
    #get median pos ctrl gLFC
    gene_lfcs <- guide.stats_buff %>% 
      dplyr::group_by(gene_id) %>% 
      dplyr::summarize(lfc=mean(lfc)) %>%
      .$lfc
    
    median_depleting_top_percent <- median(sort(gene_lfcs)[1:ceiling(length(gene_lfcs)*0.01)])
    median_enriching_top_percent <- median(sort(gene_lfcs, decreasing = T)[1:ceiling(length(gene_lfcs)*0.01)])
    
    #add scaled LFC guide
    guide.stats_buff <- guide.stats_buff %>%
      dplyr::group_by(contrast_id, gene_id) %>%
      dplyr::mutate(gene_LFC_mean = mean(lfc), gene_effect_essentialome_mean = mean(effect_essentialome)) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(lfc_scaled = ifelse(lfc <= 0, 
                                        round(-1 * (lfc) / (median_depleting_top_percent), 3),
                                        round(1 * (lfc) / (median_enriching_top_percent), 3)),
                    gene_lfc_scaled_mean = ifelse(gene_LFC_mean <= 0, 
                                        round(-1 * (gene_LFC_mean) / (median_depleting_top_percent), 3),
                                        round(1 * (gene_LFC_mean) / (median_enriching_top_percent), 3)))
      
    guide.stats_buff_all<- guide.stats_buff_all %>%
      dplyr::bind_rows(guide.stats_buff)
  }
  
  guide.stats_buff_all %>%
    dplyr::group_by(contrast_id, gene_id) %>%
    dplyr::mutate(guide_effect_weak = ifelse(lfc_scaled < -0.33, T, F), n_weak_guides = sum(guide_effect_weak), 
                  guide_effect_neutral = ifelse(lfc_scaled > -0.2, T, F), n_weak_guides = sum(guide_effect_neutral), 
                  gene_hit_guide_majority = ifelse(n_weak_guides/dplyr::n() >= 0.5, T, F),
                  gene_neutral_guide_majority = ifelse(guide_effect_neutral/dplyr::n() <= 0.5, T, F),
                  gene_hit_average_guide_effect = ifelse(gene_lfc_scaled_mean < -0.33, T, F),
                  gene_neutral_average_guide_effect = ifelse(gene_lfc_scaled_mean > -0.2, T, F),
                  gene_hit = gene_hit_guide_majority & gene_hit_average_guide_effect,
                  gene_neutral = gene_neutral_guide_majority & gene_neutral_average_guide_effect,
                  keep_guide_gene_hit = ifelse(gene_hit & lfc <= gene_LFC_mean, T, F),
                  keep_guide_neutral = ifelse(gene_neutral & lfc >= gene_LFC_mean, T, F),
                  strongest_guide = ifelse(min(lfc) == lfc, T, F),
                  weakest_guide = ifelse(max(lfc) == lfc, T, F),
                  gene_lfc_improved_strict = ifelse(gene_hit, mean(lfc[keep_guide_gene_hit], na.rm =T), 
                                                    ifelse(gene_neutral, mean(lfc[keep_guide_neutral], na.rm =T), mean(lfc))),
                  gene_lfc_improved_relaxed = ifelse(gene_hit, mean(lfc[!weakest_guide], na.rm =T), 
                                                     ifelse(gene_neutral, mean(lfc[!strongest_guide], na.rm =T), mean(lfc))),
                  gene_effect_essentialome_improved_strict = ifelse(gene_hit, mean(effect_essentialome[keep_guide_gene_hit], na.rm =T), 
                                                                    ifelse(gene_neutral, mean(effect_essentialome[keep_guide_neutral], na.rm =T), mean(lfc))),
                  gene_effect_essentialome_improved_relaxed = ifelse(gene_hit, mean(effect_essentialome[!weakest_guide], na.rm =T), 
                                                                     ifelse(gene_neutral, mean(effect_essentialome[!strongest_guide], na.rm =T), mean(lfc)))) %>%
    dplyr::select(contrast_id, guide_id, gene_id, lfc, lfc_scaled, effect_essentialome, gene_hit, gene_neutral, keep_guide_gene_hit, keep_guide_neutral, strongest_guide, weakest_guide,
                  gene_LFC_mean, gene_lfc_scaled_mean, gene_effect_essentialome_mean, 
                  gene_lfc_improved_strict, gene_effect_essentialome_improved_strict,
                  gene_lfc_improved_relaxed, gene_effect_essentialome_improved_relaxed) %>%
    dplyr::ungroup() %>%
    dplyr::mutate_if(is.numeric, round, 3)
}
