


#### Incremental Comparisons of Sun et al like infernece tests


#### Ag1 vs Ag2
ref  <- 1
test <- 2

ref  <- levels(metadata.WGS$age_groups_all_foodtype)[ref]
test <- levels(metadata.WGS$age_groups_all_foodtype)[test]


ref.samples  <- intersect(colnames(wgs), 
                          metadata.WGS[metadata.WGS$age_groups_all_foodtype == ref, 'sample_ID']
)
#ref.samples  <- c('KO', ref.samples)


test.samples <- intersect(colnames(wgs), 
                          metadata.WGS[metadata.WGS$age_groups_all_foodtype == test, 'sample_ID']
)
#test.samples  <- c('KO', test.samples)

cols <- c('lineage', ref.samples, test.samples)


res <- run_all_vs_ref(
  preprocess = F,
  wgs_file   = "wgs_KO.tsv",
  p2_file    = "picrust2_KO.tsv",
  md_file    = "metadata.tsv",
  wgs[, ..cols], 
  p2[, ..cols],
  unique(md[age_groups_all_foodtype %in% c(ref, test), .(sample, age_groups_all_foodtype) ]),
  var = var, 
  ref = ref,
  nperm = 100,   # bump to 1000 for the paper
  seed  = 12,
  by = "KO", suffixes = c("_WGS", "_P2")
)

perm_dt_Ag1.vs.Ag2  <- data.table(contrast = paste0(ref, ' vs ', test),
                                  rho_perm_spear  = res$permutations[[1]]$spear,
                                  rho_perm_pear = res$permutations[[1]]$pear)

obs_dt_Ag1.vs.Ag2   <- copy(res$summary)


res_Ag1.vs.Ag2      <- res



#### Ag2 vs Ag3
ref  <- 2
test <- 3

ref  <- levels(metadata.WGS$age_groups_all_foodtype)[ref]
test <- levels(metadata.WGS$age_groups_all_foodtype)[test]


ref.samples  <- intersect(colnames(wgs), 
                          metadata.WGS[metadata.WGS$age_groups_all_foodtype == ref, 'sample_ID']
)
#ref.samples  <- c('KO', ref.samples)


test.samples <- intersect(colnames(wgs), 
                          metadata.WGS[metadata.WGS$age_groups_all_foodtype == test, 'sample_ID']
)
#test.samples  <- c('KO', test.samples)

cols <- c('KO', ref.samples, test.samples)


res <- run_all_vs_ref(
  preprocess = F,
  wgs_file = "wgs_KO.tsv",
  p2_file  = "picrust2_KO.tsv",
  md_file  = "metadata.tsv",
  wgs[, ..cols], 
  p2[, ..cols],
  unique(md[age_groups_all_foodtype %in% c(ref, test), .(sample, age_groups_all_foodtype) ]),
  var = var, 
  ref = ref,
  nperm = 100,   # bump to 1000 for the paper
  seed  = 12
)

perm_dt_Ag2.vs.Ag3  <- data.table(contrast = paste0(ref, ' vs ', test),
                                  rho_perm_spear  = res$permutations[[1]]$spear,
                                  rho_perm_pear = res$permutations[[1]]$pear)

obs_dt_Ag2.vs.Ag3   <- copy(res$summary)


res_Ag2.vs.Ag3      <- res


#### Ag3 vs Ag4

ref  <- 3
test <- 4

ref  <- levels(metadata.WGS$age_groups_all_foodtype)[ref]
test <- levels(metadata.WGS$age_groups_all_foodtype)[test]


ref.samples  <- intersect(colnames(wgs), 
                          metadata.WGS[metadata.WGS$age_groups_all_foodtype == ref, 'sample_ID']
)
#ref.samples  <- c('KO', ref.samples)


test.samples <- intersect(colnames(wgs), 
                          metadata.WGS[metadata.WGS$age_groups_all_foodtype == test, 'sample_ID']
)
#test.samples  <- c('KO', test.samples)

cols <- c('KO', ref.samples, test.samples)


res <- run_all_vs_ref(
  preprocess = F,
  wgs_file = "wgs_KO.tsv",
  p2_file  = "picrust2_KO.tsv",
  md_file  = "metadata.tsv",
  wgs[, ..cols], 
  p2[, ..cols],
  unique(md[age_groups_all_foodtype %in% c(ref, test), .(sample, age_groups_all_foodtype) ]),
  var = var, 
  ref = ref,
  nperm = 100,   # bump to 1000 for the paper
  seed  = 12
)

perm_dt_Ag3.vs.Ag4  <- data.table(contrast = paste0(ref, ' vs ', test),
                                  rho_perm_spear  = res$permutations[[1]]$spear,
                                  rho_perm_pear = res$permutations[[1]]$pear)

obs_dt_Ag3.vs.Ag4   <- copy(res$summary)


res_Ag3.vs.Ag4      <- res

