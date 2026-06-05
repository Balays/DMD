
library(ggplot2)
library(data.table)

import_res <- function( files, idcol = 'method' ) {


  res_list <- lapply(files, fread)
  names    <- gsub('/.*', '', files)

  names(res_list) <- names

  comp_dt <- rbindlist(res_list, idcol = idcol, fill=TRUE)

}


### Detection Metrics


det_files <- c('DMD_16S_NanoASV_PICRUST2_NonChim_minAln0.8_maxNSTI0.2_vs_WGS_SQM_R1.2/DMD_16S_NanoASV_PICRUST2_NonChim_minAln0.8_maxNSTI0.2_vs_WGS_SQM_R1.2_detection_metrics.tsv',
               'DMD_16S_PICRUST2_NonChim_minAln0.8_maxNSTI0.2_vs_WGS_SQM_R1.2/DMD_16S_PICRUST2_NonChim_minAln0.8_maxNSTI0.2_vs_WGS_SQM_R1.2_detection_metrics.tsv',
               'DMD_16S_PICRUST2_default_vs_WGS_SQM_R1.2/DMD_16S_PICRUST2_default_vs_WGS_SQM_R1.2_detection_metrics.tsv')


Comp_det        <- import_res(det_files)


Comp_det_melt <- melt.data.table(Comp_det, measure.vars = c('precision', 'recall', 'F1'), value.name = 'value', variable.name = 'metric')
Comp_det_melt[, method := gsub('DMD_16S_', '', method)]

Comp_det_means <- Comp_det_melt[, .(mean = mean(value, na.rm=T), sd = sd(value, na.rm=T)), by = .(method, metric, age_groups_all_foodtype)]


### Retention Ratios


ret_files <- c('picrust2_out_nanoASV/retention_summary_per_group.tsv.gz',
               'picrust2_out_nonchim_ref_min_align_0.8/retention_summary_per_group.tsv',
               'picrust2_out_all/retention_summary_per_group.tsv')

Comp_ret <- import_res(ret_files, 'id')

Comp_ret_melt <- copy(Comp_ret[retention == T, ])
Comp_ret_melt <- merge(Comp_ret_melt,
                       data.frame(id = unique(Comp_ret_melt$id), method = unique(Comp_det_melt$method) ),
                       by = 'id')
Comp_ret_melt[, id := NULL]
Comp_ret_melt[, retention := NULL]
Comp_ret_melt[, metric := 'retention_ratio']

Comp_ret_means <- Comp_ret_melt


### Sun et al Inference

infer_files <- c('DMD_16S_NanoASV_PICRUST2_NonChim_minAln0.8_maxNSTI0.2_vs_WGS_SQM_R1.2/DMD_16S_NanoASV_PICRUST2_NonChim_minAln0.8_maxNSTI0.2_vs_WGS_SQM_R1.2_permuted_corrs.tsv',
                 'DMD_16S_PICRUST2_NonChim_minAln0.8_maxNSTI0.2_vs_WGS_SQM_R1.2/DMD_16S_PICRUST2_NonChim_minAln0.8_maxNSTI0.2_vs_WGS_SQM_R1.2_permuted_corrs.tsv',
                 'DMD_16S_PICRUST2_default_vs_WGS_SQM_R1.2/DMD_16S_PICRUST2_default_vs_WGS_SQM_R1.2_permuted_corrs.tsv')


Comp_infer        <- import_res(infer_files)


Comp_infer_melt <- melt.data.table(Comp_infer, id.vars = c('method', 'contrast'), value.name = 'value', variable.name = 'metric')
# Comp_infer_melt[, method := gsub('DMD_16S_', '', method)]

Comp_infer_means <- Comp_infer_melt[, .(mean = mean(value, na.rm=T), sd = sd(value, na.rm=T)), by = .(metric, contrast, method)]


### Naive correlations

correl_files <- c('DMD_16S_NanoASV_PICRUST2_NonChim_minAln0.8_maxNSTI0.2_vs_WGS_SQM_R1.2/DMD_16S_NanoASV_PICRUST2_NonChim_minAln0.8_maxNSTI0.2_vs_WGS_SQM_R1.2_naive_correls.tsv',
                 'DMD_16S_PICRUST2_NonChim_minAln0.8_maxNSTI0.2_vs_WGS_SQM_R1.2/DMD_16S_PICRUST2_NonChim_minAln0.8_maxNSTI0.2_vs_WGS_SQM_R1.2_naive_correls.tsv',
                 'DMD_16S_PICRUST2_default_vs_WGS_SQM_R1.2/DMD_16S_PICRUST2_default_vs_WGS_SQM_R1.2_naive_correls.tsv')


Comp_correl      <- import_res(correl_files)
setnames(Comp_correl, 'type', 'metric' )

Comp_correl_melt  <- Comp_correl # melt.data.table(Comp_correl, measure.vars = c('precision', 'recall'), value.name = 'value', variable.name = 'metric')
Comp_correl_melt[, method := gsub('DMD_16S_', '', method)]

#Comp_correl_melt  <- merge(Comp_correl_melt, md[,.(sample, age_groups_all_foodtype)], by = 'sample')

Comp_correl_means <- Comp_correl_melt[, .(mean = mean(value, na.rm=T), sd = sd(value, na.rm=T)), by = .(method, metric, age_groups_all_foodtype)]



### CLR correlations

CLR_files <- c( 'DMD_16S_NanoASV_PICRUST2_NonChim_minAln0.8_maxNSTI0.2_vs_WGS_SQM_R1.2/DMD_16S_NanoASV_PICRUST2_NonChim_minAln0.8_maxNSTI0.2_vs_WGS_SQM_R1.2_clr_cor_dt.tsv',
                'DMD_16S_PICRUST2_NonChim_minAln0.8_maxNSTI0.2_vs_WGS_SQM_R1.2/DMD_16S_PICRUST2_NonChim_minAln0.8_maxNSTI0.2_vs_WGS_SQM_R1.2_clr_cor_dt.tsv',
                'DMD_16S_PICRUST2_default_vs_WGS_SQM_R1.2/DMD_16S_PICRUST2_default_vs_WGS_SQM_R1.2_clr_cor_dt.tsv')


Comp_CLR      <- import_res(CLR_files)
setnames(Comp_CLR, 'type', 'metric' )
setnames(Comp_CLR, 'cor', 'value' )


Comp_CLR_melt  <- copy(Comp_CLR) # melt.data.table(Comp_CLR, measure.vars = c('precision', 'recall'), value.name = 'value', variable.name = 'metric')
Comp_CLR_melt[, method := gsub('DMD_16S_', '', method)]

#Comp_CLR_melt  <- merge(Comp_CLR_melt, md[,.(sample, age_groups_all_foodtype)], by = 'sample')

Comp_CLR_means <- Comp_CLR_melt[, .(mean = mean(value, na.rm=T), sd = sd(value, na.rm=T)), by = .(method, metric, age_groups_all_foodtype)]



### Global distance concordance

dist_files <- c( 'DMD_16S_NanoASV_PICRUST2_NonChim_minAln0.8_maxNSTI0.2_vs_WGS_SQM_R1.2/DMD_16S_NanoASV_PICRUST2_NonChim_minAln0.8_maxNSTI0.2_vs_WGS_SQM_R1.2_dist_concordance.tsv',
                'DMD_16S_PICRUST2_NonChim_minAln0.8_maxNSTI0.2_vs_WGS_SQM_R1.2/DMD_16S_PICRUST2_NonChim_minAln0.8_maxNSTI0.2_vs_WGS_SQM_R1.2_dist_concordance.tsv',
                'DMD_16S_PICRUST2_default_vs_WGS_SQM_R1.2/DMD_16S_PICRUST2_default_vs_WGS_SQM_R1.2_dist_concordance.tsv')


Comp_dist      <- import_res(dist_files)
setnames(Comp_dist, 2, 'type' )
setnames(Comp_dist, 'variable', 'metric' )


Comp_dist_melt  <- copy(Comp_dist) # melt.data.table(Comp_dist, measure.vars = c('precision', 'recall'), value.name = 'value', variable.name = 'metric')
Comp_dist_melt[, method := gsub('DMD_16S_', '', method)]

#Comp_dist_melt  <- merge(Comp_dist_melt, md[,.(sample, age_groups_all_foodtype)], by = 'sample')

Comp_dist_means <- Comp_dist_melt[, .(mean = mean(value, na.rm=T), sd = sd(value, na.rm=T)), by = .(type, method, metric)]



### Global KO correlations

KO.corr_files <- c( 'DMD_16S_NanoASV_PICRUST2_NonChim_minAln0.8_maxNSTI0.2_vs_WGS_SQM_R1.2/DMD_16S_NanoASV_PICRUST2_NonChim_minAln0.8_maxNSTI0.2_vs_WGS_SQM_R1.2_ko_cor_dt.tsv',
                 'DMD_16S_PICRUST2_NonChim_minAln0.8_maxNSTI0.2_vs_WGS_SQM_R1.2/DMD_16S_PICRUST2_NonChim_minAln0.8_maxNSTI0.2_vs_WGS_SQM_R1.2_ko_cor_dt.tsv',
                 'DMD_16S_PICRUST2_default_vs_WGS_SQM_R1.2/DMD_16S_PICRUST2_default_vs_WGS_SQM_R1.2_ko_cor_dt.tsv')


Comp_KO.corr      <- import_res(KO.corr_files)
setnames(Comp_KO.corr, 'cor', 'value' )
setnames(Comp_KO.corr, 'type', 'metric' )


Comp_KO.corr_melt  <- copy(Comp_KO.corr) # melt.data.table(Comp_KO.corr, measure.vars = c('precision', 'recall'), value.name = 'value', variable.name = 'metric')
Comp_KO.corr_melt[, method := gsub('DMD_16S_', '', method)]

#Comp_KO.corr_melt  <- merge(Comp_KO.corr_melt, md[,.(sample, age_groups_all_foodtype)], by = 'sample')

Comp_KO.corr_means <- Comp_KO.corr_melt[, .(mean = mean(value, na.rm=T), sd = sd(value, na.rm=T)), by = .(method, metric)]





## Export

write_tsv_named <- function(x, dir = ".", ...) {
  nm <- deparse(substitute(x))
  fn <- file.path(dir, paste0(nm, ".tsv"))
  data.table::fwrite(x, file = fn, sep = "\t", ...)
  invisible(fn)
}

dir.create("DMD_16S_PICRUST2_VS_WGS_Comparison", showWarnings = FALSE)

res_list <- list(
  Comp_ret_means     = Comp_ret_means,
  Comp_det_means     = Comp_det_means,
  Comp_infer_means   = Comp_infer_means,
  Comp_correl_means  = Comp_correl_means,
  Comp_CLR_means     = Comp_CLR_means,
  Comp_dist_means    = Comp_dist_means,
  Comp_KO.corr_means = Comp_KO.corr_means
)

pastefun <- function(x) paste0('NanoClust_', x)

res_list <- lapply(res_list, function(dt) {
  if ("method" %in% names(dt)) {
    dt[, method := pastefun(method)]
  }
  dt
})

subfun <- function(x) gsub('NanoClust_NanoASV_', 'NanoASV_', x)

res_list <- lapply(res_list, function(dt) {
  if ("method" %in% names(dt)) {
    dt[, method := subfun(method)]
  }
  dt
})

write_tsv_from_name <- function(x, name, dir = ".", ...) {
  fn <- file.path(dir, paste0(name, ".tsv"))
  data.table::fwrite(x, fn, sep = "\t", ...)
  invisible(fn)
}

purrr::imap(res_list, ~write_tsv_from_name(.x, .y, dir = "DMD_16S_PICRUST2_VS_WGS_Comparison"))




## Plot
## age group colors
my_cols <- c("#1b9e77", "#7570b3", "#8d2012", "#345f92")

other_cols <- pal_npg()(10) #scale_fill_manual(values = my_cols) +

fig7a <- ggplot(Comp_det_means,
       aes(method, mean, fill=method)) +
  geom_col(position = 'dodge', color='black') +
  geom_errorbar(aes(ymin = mean-sd, ymax = mean + sd), width = 0.2, position = 'dodge') +
  scale_fill_manual(values = other_cols) +
  theme_ipsum() +
  theme(legend.position = 'bottom', axis.text.x = element_blank()) +
  facet_nested(cols=vars(metric, gsub('All_', '', age_groups_all_foodtype)), scales = 'free_x')


ggsave('DMD_16S_PICRUST2_VS_WGS_Comparison/NanoASV-NanoClust comparison Detection Metrics.png', fig7a, width = 18, height = 7, bg = 'white')


fig7b <-ggplot(Comp_ret_means,
       aes(method, mean, fill=method)) +
  geom_col(position = 'dodge', color='black') +
  geom_errorbar(aes(ymin = mean-sd, ymax = mean + sd), width = 0.2, position = 'dodge') +
  scale_fill_manual(values = other_cols) +
  theme_ipsum() +
  theme(legend.position = 'bottom', axis.text.x = element_blank()) +
  facet_nested(cols=vars(metric, gsub('All_', '', age_groups_all_foodtype)), scales = 'free_x')


ggsave('DMD_16S_PICRUST2_VS_WGS_Comparison/NanoASV-NanoClust comparison Retention Ratio.png', fig7b, width = 12, height = 7, bg = 'white')

contrasts <- c('All_Ag1_breastmilk vs All_Ag2_breastmilk/complementary',
               'All_Ag2_breastmilk/complementary vs All_Ag3_transition_to_solid',
               'All_Ag3_transition_to_solid vs All_Ag4_solid_diet')

con_cols  <- viridis_pal()(10)[c(2,10,7)]; names(con_cols) <- contrasts


Comp_infer_spear <- dcast.data.table(Comp_infer_means[contrast %in% contrasts
                                   & metric %in% c('rho_perm_spear', 'rho_obs_spear') ], ... ~ metric, value.var = c('mean', 'sd'))

fig7c <-ggplot(Comp_infer_spear,
       aes(contrast, mean_rho_perm_spear, fill=contrast)) +
  geom_col(position = 'dodge', color='black') +
  geom_errorbar(aes(ymin = mean_rho_perm_spear - sd_rho_perm_spear , ymax = mean_rho_perm_spear + sd_rho_perm_spear ), width = 0.2, position = 'dodge') +
  geom_hline(aes(yintercept = mean_rho_obs_spear ), linetype = 2, color = 'red') +
  scale_fill_manual(values = con_cols) +
  theme_ipsum() +
  theme(legend.position = 'bottom', axis.text.x = element_blank()) +
  facet_wrap(~contrast, scales = 'free', nrow = 1)

ggsave('DMD_16S_PICRUST2_VS_WGS_Comparison/NanoASV-NanoClust comparison Inference Metrics.png', fig7c, width = 15, height = 7, bg = 'white')




### Null vs observed inference correlation (one panel per contrast)
Comp_infer[, method := gsub('DMD_16S_', '', method) ]
Comp_infer[, method := gsub('_vs_WGS_SQM_R1.2', '', method) ]
Comp_infer[!grepl('NanoASV_', method), method :=  paste0('NanoClust_', method)]

# density of null with a vertical line at observed
ggplot(Comp_infer, aes(rho_perm_spear)) +
  geom_density(aes(color=contrast)) +
  scale_color_manual(values = con_cols) +
  geom_vline(data = unique(Comp_infer[,.(method, contrast, rho_obs_spear)]),
             aes(xintercept = rho_obs_spear), linetype = 2, color = 'red') +
  #facet_wrap(~ contrast + method, scales = "free_y") +
  facet_nested(rows=vars(gsub('All_', '', contrast)), cols = vars(method), scales = "fixed") +
  labs(x = "Inference correlation (Spearman ρ) under permutation null",
       y = "Density"
       #,     title = "Inference test (Sun et al.): observed ρ vs permuted null"
       ) +
  theme_ipsum()




# density of null with a vertical line at observed
fig7c <-ggplot(Comp_infer, aes('', rho_perm_spear, fill=contrast) ) +
  geom_violin() +
  geom_jitter(shape = 21) +
  scale_fill_manual(values = con_cols) +
  geom_hline(aes(yintercept = rho_obs_spear), linetype = 2, color = 'red') +
  facet_nested(cols=vars(gsub('All_', '', contrast), method), scales = "free_y") +
  labs(y = "Inference correlation (Spearman ρ) under permutation null"
       #, y = "Density"
       #, title = "Inference test (Sun et al.): observed ρ vs permuted null"
       ) +
  theme_ipsum() +
  theme(axis.text.x = element_blank(),
        legend.position = 'none')





Fig7 <- cowplot::plot_grid(cowplot::plot_grid(fig7b, fig7c, nrow = 1, rel_widths = c(4,9), labels = c('A', 'B')),
                           fig7a,
                           rel_heights = c(1,1),
                           ncol = 1, labels = c('', 'C'))

ggsave('DMD_16S_PICRUST2_VS_WGS_Comparison/Fig7.png', Fig7, width = 34, height = 17, bg = 'white')


ggsave('Final Figures/Fig7.png', Fig7, width = 34, height = 17, bg = 'white')


stop()
## thes are not included in the final version

ggplot(Comp_correl_means,
       aes(method, mean, fill=method)) +
  geom_col(position = 'dodge', color='black') +
  geom_errorbar(aes(ymin = mean-sd, ymax = mean + sd), width = 0.2, position = 'dodge') +
  theme_ipsum() +
  facet_nested(cols=vars(metric, age_groups_all_foodtype), scales = 'free_x')

ggsave('DMD_16S_PICRUST2_VS_WGS_Comparison/NanoASV-NanoClust comparison Detection Metrics.jpg', width = 15, height = 7)



ggplot(Comp_CLR_means,
       aes(method, mean, fill=method)) +
  geom_col(position = 'dodge', color='black') +
  geom_errorbar(aes(ymin = mean-sd, ymax = mean + sd), width = 0.2, position = 'dodge') +
  theme_ipsum() +
  facet_nested(cols=vars(metric, age_groups_all_foodtype), scales = 'free_x')


ggsave('DMD_16S_PICRUST2_VS_WGS_Comparison/NanoASV-NanoClust comparison Detection Metrics.jpg', width = 15, height = 7)


ggplot(Comp_dist_means,
       aes(method, mean, fill=method)) +
  geom_col(position = 'dodge', color='black') +
  geom_errorbar(aes(ymin = mean-sd, ymax = mean + sd), width = 0.2, position = 'dodge') +
  theme_ipsum() +
  facet_nested(cols=vars(metric, age_groups_all_foodtype), scales = 'free_x')


ggsave('DMD_16S_PICRUST2_VS_WGS_Comparison/NanoASV-NanoClust comparison Detection Metrics.jpg', width = 15, height = 7)

ggplot(Comp_KO.corr_means,
       aes(method, mean, fill=method)) +
  geom_col(position = 'dodge', color='black') +
  geom_errorbar(aes(ymin = mean-sd, ymax = mean + sd), width = 0.2, position = 'dodge') +
  theme_ipsum() +
  facet_nested(cols=vars(metric, age_groups_all_foodtype), scales = 'free_x')


ggsave('DMD_16S_PICRUST2_VS_WGS_Comparison/NanoASV-NanoClust comparison Detection Metrics.jpg', width = 15, height = 7)






