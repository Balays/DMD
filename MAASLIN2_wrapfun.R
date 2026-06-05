


#### MAASLIN2_wrapfun.R


Maaslin2_fun <- function(otutab, metadata, t, res.dir,
                         min_abundance   = 0.0001,
                         min_prevalence  = 0.1,
                         min_variance    = 0.0,
                         normalization   = "CLR",
                         transform       = "NONE",
                         analysis_method = "LM",
                         fixed_effects   = c("age_groups_all_foodtype"),
                         random_effects  = c("dog_alias"), ## OR: NULL,
                         reference       = c("age_groups_all_foodtype,All_Ag1_breastmilk") ) {

  dir.create(paste0(res.dir, "/maaslin_results_", t), recursive = T)

  invisible(
    capture.output(
      suppressWarnings(
        suppressMessages(
          maaslin_res <- Maaslin2(
            input_data = otutab,
            input_metadata = metadata,
            min_abundance  = min_abundance,
            min_prevalence = min_prevalence,
            min_variance   = min_variance,
            analysis_method = analysis_method,
            normalization = normalization,
            transform = transform,
            output = paste0(res.dir, "/maaslin_results_", t),
            save_models = TRUE,
            fixed_effects  = fixed_effects,
            random_effects = random_effects,
            reference = reference
          )
        ))))

  return(maaslin_res)

}


