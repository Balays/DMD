# Host (dog) effect on taxa – plotting recipes
# -------------------------------------------
# This canvas assumes you already ran the GLMM pipeline and have:
#   - res_ok : data.table with dog_fraction, bio_fraction, prevalence, mean_count, var_clr
#   - sampdat: sample metadata
#   - otu_clr: CLR-normalized matrix (taxa x samples)
#   - otu    : original count matrix (taxa x samples)
# No models are re-fitted here. This file ONLY produces figures.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
})

# -----------------------------
# 1) Top dog-driven taxa (bar plot)
# -----------------------------

plot_top_n_bar <- function(res_ok, n = 20) {
  top_dt <- res_ok[order(-dog_fraction)][1:n]

  ggplot(top_dt,
         aes(x = reorder(taxon, dog_fraction), y = dog_fraction)) +
    geom_col(aes(fill = phylum ), color = 'grey20') + # fill = "#345f92"
    coord_flip() +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    guides(fill = guide_legend(ncol = 1)) +
    labs(
      x = NULL,
      y = "Variance fraction explained by dog",
      title = sprintf("Top %d taxa with strongest host (dog) effect", n)
    ) +
    theme_ipsum(base_size = 12) + #theme_bw(base_size = 12) +
    theme(axis.text.y = element_text(face = 'italic'),
          legend.text  = element_text(size=14, face = 'italic'))
}

# Example:
# p1 <- plot_top_n_bar(res_ok, n = 25)

# -----------------------------
# 1) Top dog-driven taxa (jitter plot) with phylum as filling colors
# -----------------------------

plot_top_n_jitter <- function(res_dt) {
  ggplot(res_dt, # aes(x = reorder(taxon, dog_fraction), y = dog_fraction)) +
         aes(x = reorder(phylum, dog_fraction), y = dog_fraction )) +
    geom_violin(aes(fill = phylum), color = 'transparent', alpha=0.4, outliers = F) +
    geom_jitter( aes(fill = phylum),
                 size=3, shape=21, colour="transparent", alpha=0.85) +
    #geom_text_repel( data = results_df[feature %in% topN_taxa], aes(label = feature), min.segment.length = 0, fontface = 'italic') +
    scale_fill_manual(values = pal.man) +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    coord_flip() +
    theme_ipsum(base_size = 12) +
    labs(#title = "Variance fraction explained by dog",
      #subtitle = paste("With top ", topN, ' taxa labels',  collapse = ''),
      x = 'Phylum',
      y = "Variance fraction explained by dog"
      #, fill='q-value'
    ) +
    theme(legend.position = 'none',
          legend.text  = element_text(size=14, face = 'italic'),
          strip.text.y = element_blank(),
          text         = element_text(size=12),
          axis.text.y  = element_text(size=14, face = 'italic'))
  #facet_grid(#rows=vars(feature),
  #           cols = vars(level),
  #           scales='free_x')

}

# Example:
# p1 <- plot_top_n_jitter(res_dt)


# -----------------------------
# 2) Dog effect vs prevalence
# -----------------------------

plot_dog_vs_prevalence <- function(res_ok) {
  ggplot(res_ok,
         aes(x = prevalence, y = dog_fraction)) +
    geom_point(alpha = 0.6) +
    geom_smooth(method = "loess", se = FALSE, color = "black") +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    scale_x_continuous(labels = percent_format(accuracy = 1)) +
    labs(
      x = "Prevalence across samples",
      y = "Variance fraction explained by dog",
      title = "Host specificity versus taxon prevalence"
    ) +
    theme_bw(base_size = 12)
}

# Example:
# p2 <- plot_dog_vs_prevalence(res_ok)


# -----------------------------
# 3) Dog effect vs abundance
# -----------------------------

plot_dog_vs_abundance <- function(res_ok) {
  ggplot(res_ok,
         aes(x = mean_count, y = dog_fraction)) +
    geom_point(alpha = 0.6) +
    scale_x_log10() +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    labs(
      x = "Mean abundance (log10)",
      y = "Variance fraction explained by dog",
      title = "Host specificity versus mean abundance"
    ) +
    theme_bw(base_size = 12)
}

# Example:
# p3 <- plot_dog_vs_abundance(res_ok)



# -----------------------------
# 4) Dog effect vs abundance
# -----------------------------

plot_dog_vs_abundance2 <- function(res_dt) {

  ggplot(res_dt, aes()) + # geom_density() +
    geom_point(aes(dog_fraction, mean_abundance, size = prevalence, fill = phylum), color = 'transparent', shape = 21, alpha = 0.4) +
    scale_fill_manual(values = col_map) +
    scale_y_continuous(labels = function(x) paste0(round(x, 3) *100, ' %')) +
    scale_x_continuous(labels = function(x) paste0(round(x, 3) *100, ' %')) +
    labs(
      y = "Mean Abundance",
      x = "Variance fraction explained by dog",
      title = "Abundance versus Host effect"
    ) +
    theme_ipsum() +
    theme(base_size = 12, text = element_text(size = 12),
          strip.text = element_text(size = 14, face = 'italic')) +
    facet_nested_wrap(~phylum)
  #geom_smooth(method = "loess", se = FALSE, color = "black") +

}

# Example:
# p3 <- plot_dog_vs_abundance(res_ok)


# -----------------------------
# 5) Combined diagnostic: mean abundance vs dog_fraction vs prevalence
# -----------------------------

plot_dog_vs_clrvar <- function(res_ok) {
  ggplot(res_ok,
         aes(x = var_clr, y = dog_fraction)) +
    geom_point(alpha = 0.6) +
    geom_smooth(method = "loess", se = FALSE, color = "black") +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    labs(
      x = "CLR variance",
      y = "Variance fraction explained by dog",
      title = "Host effect versus total CLR variance"
    ) +
    theme_bw(base_size = 12)
}

# Example:
# p5 <- plot_dog_vs_clrvar(res_ok)


# -----------------------------
# 5) Combined diagnostic: mean abundance vs dog_fraction vs prevalence
# -----------------------------

plot_dog_effect_freq <- function(res_dt) {

  ggplot(res_dt,
         aes(dog_fraction)) +
    geom_histogram(alpha = 0.7) +
    geom_vline(xintercept = 0.1, color = 'skyblue', linetype = 'dashed') +
    geom_vline(xintercept = 0.2, color = 'blue', linetype = 'dashed') +
    geom_vline(xintercept = 0.35, color = 'purple', linetype = 'dashed') +
    geom_vline(xintercept = 0.5, color = 'red', linetype = 'dashed') +
    #geom_smooth(method = "loess", se = FALSE, color = "black") +
    scale_x_continuous(labels = percent_format(accuracy = 1)) +
    labs(
      y = "Frequency",
      x = "Variance fraction explained by dog",
      title = "Host effect frequency"
    ) +
    theme_bw(base_size = 12)
}



# -----------------------------
# 4) Spaghetti plot for a single taxon
# -----------------------------

plot_taxon_clr_trajectories <- function(taxon_id, otu_clr, sampdat) {

  dt <- data.table(
    sample = colnames(otu_clr),
    #taxon  = otu_clr[taxon_id, ],
    value  = as.numeric(otu_clr[taxon_id, ])
  )

  dt <- merge(dt, sampdat, by = "sample")

  ggplot(dt,
         aes(x = age_groups_all_foodtype,
             y = value,
             group = dog_alias,
             color = dog_alias)) +
    geom_line(alpha = 0.6) +
    geom_point() +
    scale_color_manual(values = col_dogs) +
    labs(
      title = paste("CLR trajectories for", taxon_id),
      x = "Age group",
      y = "CLR abundance"
    ) +
    theme_bw(base_size = 12) +
    theme(legend.position = "none", axis.text.x = element_text(angle = 90, vjust = 1))
}

# Example:
# p4 <- plot_taxon_clr_trajectories(res_ok$taxon[1], otu_clr, sampdat)

# -----------------------------
# 4) Spaghetti plot for a single taxon
# -----------------------------

plot_taxon_ratio_trajectories <- function(tax, res_comb, legend = F) {

  plot_data <- res_comb[taxon %in% tax]

  ggplot(plot_data,
         aes(x = age_groups_all_foodtype, y = abundance, group = dog_alias)) +
    geom_errorbar(aes(ymin = abundance - sd, ymax = abundance+sd), color = 'grey40', alpha = 0.8, width = 0.2) +
    geom_line(    aes(color = dog_alias), alpha = 0.8, linewidth = 1) +
    geom_point(   aes(fill  = dog_alias), color = 'grey40', size=4, shape=21) +
    #geom_text_repel( data = results_df[feature %in% topN_taxa], aes(label = feature), min.segment.length = 0, fontface = 'italic') +
    scale_y_continuous(labels = function(x) paste0(round(x, 3) *100, ' %')) +
    scale_fill_manual( values = col_dogs) +
    scale_color_manual(values = col_dogs, guide = NULL) +
    scale_x_discrete(labels = function(x) gsub('_.*', '', gsub('All_', '', x))) +
    #coord_flip() +
    labs(title = tax,
         #subtitle = paste("With top ", topN, ' taxa labels',  collapse = ''),
         x = NULL, # 'Taxon',
         y = "Abundance", color = NULL, fill='Dog Name') +
    theme_ipsum() +
    theme(legend.position = if (isTRUE(legend)) "right" else "none",
          text         = element_text(size=12),
          plot.title   = element_text(face = 'italic'),
          #strip.text.y = element_blank(),
          axis.text.x  = element_text(angle=90, hjust = 1),
          legend.text  = element_text(size=14, face = 'italic')) # + facet_nested_wrap(~signs, scales='free_x', nrow=2)

}


# -----------------------------
# 6) Notes
# -----------------------------
# - Use plot_top_n() as the main figure for host-specific taxa.
# - Use spaghetti plots only for a small number of exemplar taxa.
# - Prevalence/abundance plots are best placed in Supplementary Figures.
# - All plots assume dog_fraction is the primary effect size of interest.
