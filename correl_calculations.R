
#### Correlatinon Functions




##
signed_logp_twolevel <- function(dt_rel, md, var, ref, lvl) {
  # subset samples in ref vs lvl (two-level)
  samps <- intersect(colnames(dt_rel)[-1], md$sample)
  X     <- as.matrix(dt_rel[, ..samps]); rownames(X) <- dt_rel$KO
  g     <- md[sample %in% samps, .(sample, grp = get(var))]
  keep  <- g$grp %in% c(ref, lvl)
  if (!any(keep)) stop("No samples for contrast: ", ref, " vs ", lvl)
  g2    <- droplevels(factor(g$grp[keep], levels = c(ref, lvl)))
  X2    <- X[, keep, drop = FALSE]

  # Wilcoxon per KO (Sun et al.)
  p <- apply(X2, 1, function(x)
    suppressWarnings(wilcox.test(x[g2 == ref], x[g2 == lvl])$p.value)
  )
  d  <- rowMeans(X2[, g2 == ref, drop = FALSE]) - rowMeans(X2[, g2 == lvl, drop = FALSE])
  Pt <- log10(pmax(p, 1e-300)) * sign(d)
  data.table(KO = rownames(X2), Pt = Pt)
}




inference_test_twolevel <- function(wgs_rel, p2_rel, md, 
                                    var, ref, lvl, 
                                    by = "KO", suffixes = c("_WGS", "_P2"),
                                    nperm = 100L, seed = 1) {
  set.seed(seed)
  A <- signed_logp_twolevel(wgs_rel, md, var, ref, lvl)
  B <- signed_logp_twolevel(p2_rel , md, var, ref, lvl)
  M <- merge(A, B, by = by, suffixes = suffixes )
  M[is.na(M)] <- 0

  # OBSERVED correlations
  rho_obs_spear <- suppressWarnings(cor(M$Pt_WGS, M$Pt_P2, method = "spearman"))
  rho_obs_pear  <- suppressWarnings(cor(M$Pt_WGS, M$Pt_P2, method = "pearson"))

  # Build two-level subset once for permuting WGS within KO
  samps <- intersect(colnames(wgs_rel)[-1], md$sample)
  W     <- as.matrix(wgs_rel[, ..samps]); rownames(W) <- wgs_rel$KO
  gfull <- md[sample %in% samps, .(sample, grp = get(var))]
  keep  <- gfull$grp %in% c(ref, lvl)
  g2    <- droplevels(factor(gfull$grp[keep], levels = c(ref, lvl)))
  W2    <- W[, keep, drop = FALSE]
  idx_ref <- which(g2 == ref); idx_lvl <- which(g2 == lvl)

  # Permutations → both Spearman & Pearson per replicate
  perm_df <- purrr::map_dfr(seq_len(nperm), function(i) {
    Wperm <- t(apply(W2, 1, sample))  # permute per KO across samples
    p <- apply(Wperm, 1, function(x)
      suppressWarnings(wilcox.test(x[idx_ref], x[idx_lvl])$p.value)
    )
    d  <- rowMeans(Wperm[, idx_ref, drop = FALSE]) - rowMeans(Wperm[, idx_lvl, drop = FALSE])
    Pt <- log10(pmax(p, 1e-300)) * sign(d)
    Mperm <- data.table(KO = rownames(Wperm), Pt = Pt)[M[, .(KO, Pt_P2)], on = by, nomatch = 0]
    Mperm[is.na(Mperm)] <- 0
    data.table(
      spear = suppressWarnings(cor(Mperm$Pt, Mperm$Pt_P2, method = "spearman")),
      pear  = suppressWarnings(cor(Mperm$Pt, Mperm$Pt_P2, method = "pearson"))
    )
  }, .progress = TRUE)

  B <- nrow(perm_df)


  res_list <- list(
    contrast       = paste(ref, "vs", lvl),
    n_KO           = nrow(M),
    rho_obs_spear  = rho_obs_spear,
    rho_obs_pear   = rho_obs_pear,
    rho_perm_spear = perm_df$spear,
    rho_perm_pear  = perm_df$pear,

    #p_perm_one_sided_spear = mean(perm_df$spear >= rho_obs_spear),
    #p_perm_one_sided_pear  = mean(perm_df$pear  >= rho_obs_pear)

    # with plus-one correction
    p_perm_one_sided_spear = (sum(perm_df$spear >= rho_obs_spear) + 1) / (B + 1),
    p_perm_one_sided_pear  = (sum(perm_df$pear  >= rho_obs_pear ) + 1) / (B + 1)


  )

}




run_all_vs_ref <- function(preprocess=F, wgs_file, p2_file, md_file,
                           wgs, p2, md,
                           var = "age_groups_all_foodtype",
                           ref = "All_Ag1_breastmilk",
                           nperm = 100L, seed = 1, 
                           ...) {
  if (preprocess) {
    # Load
    wgs <- fread(wgs_file); p2 <- fread(p2_file); md <- fread(md_file)
    # Standardize
    setnames(wgs, 1, "KO"); setnames(p2, 1, "KO")
    # Intersect samples
    samps <- Reduce(intersect, list(colnames(wgs)[-1], colnames(p2)[-1], md$sample))
    wgs <- wgs[, c("KO", samps), with = FALSE]
    p2  <- p2 [, c("KO", samps), with = FALSE]
    md  <- md[sample %in% samps]

    # Relative abundances (Sun used simple relative for Wilcoxon)
    wgsR <- to_rel(wgs); p2R <- to_rel(p2)
  }


  lvls <- setdiff(sort(unique(md[[var]])), ref)
  out_list <- vector("list", length(lvls))

  # i <- 2
  for (i in seq_along(lvls)) {
    lvl <- lvls[i]

    message('Comparing ', ref, ' to ', lvl, '...')

    # Skip tiny groups gracefully
    #nn <- md[get(var) %in% c(ref, lvl), .N, by = ..var][["N"]]
    nn <- md[get(var) %in% c(ref, lvl), .N, by = .(grp = get(var))][["N"]]

    if (any(nn < 3)) {
      out_list[[i]] <- list(contrast = paste(ref, "vs", lvl),
                            n_KO = NA,
                            rho_obs_spear = NA,
                            rho_obs_pear = NA,
                            rho_perm_spear = NA,
                            rho_perm_pear = NA,
                            p_perm_one_sided_spear = NA,
                            p_perm_one_sided_pear = NA)
      next
    }
    out_list[[i]] <- inference_test_twolevel(wgsR, p2R, md, var, ref, lvl, nperm = nperm, seed = seed + i, ...)
  }

  # Tidy summary table
  sumdt <- rbindlist(lapply(out_list, function(z)
    data.table(
      contrast = z$contrast,
      n_KO     = z$n_KO,
      rho_obs_spear = z$rho_obs_spear,
      rho_obs_pear  = z$rho_obs_pear,
      p_perm_one_sided_spear = z$p_perm_one_sided_spear,
      p_perm_one_sided_pear  = z$p_perm_one_sided_pear
    )),
    fill = TRUE)


  # Also return the full permutation vectors per contrast
  list(
    summary = sumdt,
    permutations = setNames(lapply(out_list, function(z)
      list(spear = z$rho_perm_spear,
           pear  = z$rho_perm_pear)),
      sapply(out_list, `[[`, "contrast"))
  )

}




# Naïve per-sample correlations (Pearson + Spearman) ----
naive_cor_per_sample <- function(wgs_rel, p2_rel) {
  stopifnot(colnames(wgs_rel)[1] == "KO", colnames(p2_rel)[1] == "KO")
  samps <- intersect(colnames(wgs_rel)[-1], colnames(p2_rel)[-1])
  X <- merge(wgs_rel[, c("KO", samps), with=FALSE],
             p2_rel [, c("KO", samps), with=FALSE],
             by="KO", suffixes=c("_WGS","_P2"))
  # long -> split by sample
  out <- rbindlist(lapply(samps, function(s){
    x <- X[[paste0(s,"_WGS")]]
    y <- X[[paste0(s,"_P2")]]
    data.table(sample=s,
               pearson = suppressWarnings(cor(x, y, method="pearson",  use="complete.obs")),
               spearman= suppressWarnings(cor(x, y, method="spearman", use="complete.obs")))
  }))
  out[]
}




