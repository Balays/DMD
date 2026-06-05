suppressPackageStartupMessages({
  library(data.table)
  library(matrixStats)
  library(lme4)
  library(future.apply)
  library(progressr)
})

glmm_prepare_inputs <- function(
    otu,
    sampdat,
    sample_col = "sample"
) {
  otu <- as.matrix(otu)
  if (is.null(rownames(otu)) || is.null(colnames(otu))) {
    stop("otu must have rownames (taxa/features) and colnames (samples).")
  }

  sampdat <- as.data.table(sampdat)
  if (!sample_col %in% names(sampdat)) {
    stop("Sample column not found in metadata: ", sample_col)
  }

  shared <- intersect(colnames(otu), sampdat[[sample_col]])
  if (length(shared) < 5) {
    stop("Too few shared samples between otu and metadata.")
  }

  otu <- otu[, shared, drop = FALSE]
  setkeyv(sampdat, sample_col)
  sampdat <- sampdat[shared]

  if (!all(colnames(otu) == sampdat[[sample_col]])) {
    stop("Sample order mismatch after aligning otu and metadata.")
  }

  list(otu = otu, sampdat = sampdat)
}

glmm_clr_transform <- function(
    x_taxa_by_sample,
    pseudocount = 0.5
) {
  x <- x_taxa_by_sample
  storage.mode(x) <- "double"

  if (any(x < 0, na.rm = TRUE)) {
    stop("otu contains negative values.")
  }

  x <- x + pseudocount
  gm <- exp(colMeans(log(x)))
  sweep(log(x), 2, log(gm), FUN = "-")
}

glmm_filter_taxa <- function(
    otu,
    otu_clr,
    min_var = 0,
    min_prev = 0.10
) {
  vars <- rowVars(otu_clr)
  keep_taxa <- vars > min_var
  otu_clr <- otu_clr[keep_taxa, , drop = FALSE]

  prev <- rowMeans(otu[rownames(otu_clr), , drop = FALSE] > 0)
  otu_clr <- otu_clr[prev >= min_prev, , drop = FALSE]

  otu_clr
}

glmm_validate_model_columns <- function(
    sampdat,
    sample_col,
    fixed_effects,
    random_effects
) {
  needed_cols <- unique(c(sample_col, fixed_effects, random_effects))
  missing_cols <- setdiff(needed_cols, names(sampdat))
  if (length(missing_cols) > 0) {
    stop("Missing metadata columns: ", paste(missing_cols, collapse = ", "))
  }

  for (col in unique(c(fixed_effects, random_effects))) {
    sampdat[, (col) := as.factor(get(col))]
  }

  sampdat
}

glmm_build_formula <- function(
    response = "y",
    fixed_effects,
    random_effects
) {
  if (length(random_effects) == 0) {
    stop("At least one random effect is required.")
  }

  rhs_terms <- c(
    fixed_effects,
    sprintf("(1 | %s)", random_effects)
  )

  as.formula(paste(response, "~", paste(rhs_terms, collapse = " + ")))
}

glmm_fit_one_feature <- function(
    feature_id,
    otu_clr,
    sampdat,
    model_formula,
    primary_random_effect,
    extra_random_effects = character(),
    reml = TRUE
) {
  dt <- copy(sampdat)
  dt[, y := as.numeric(otu_clr[feature_id, ])]

  fit <- tryCatch(
    lmer(
      model_formula,
      data = dt,
      REML = reml,
      control = lmerControl(
        check.rankX = "ignore",
        check.conv.singular = "ignore"
      )
    ),
    error = function(e) e
  )

  if (inherits(fit, "error")) {
    return(data.table(
      feature = feature_id,
      ok = FALSE,
      error = fit$message
    ))
  }

  vc <- VarCorr(fit)
  resid_var <- attr(vc, "sc")^2

  primary_var <- if (primary_random_effect %in% names(vc)) {
    as.numeric(vc[[primary_random_effect]])
  } else {
    NA_real_
  }

  out <- data.table(
    feature = feature_id,
    ok = TRUE,
    target_random_effect = primary_random_effect,
    target_var = primary_var,
    resid_var = resid_var
  )

  for (effect_name in extra_random_effects) {
    effect_var <- if (effect_name %in% names(vc)) {
      as.numeric(vc[[effect_name]])
    } else {
      NA_real_
    }
    out[, (paste0(effect_name, "_var")) := effect_var]
  }

  var_cols <- grep("_var$", names(out), value = TRUE)
  total_var <- rowSums(as.matrix(out[, ..var_cols]), na.rm = TRUE)
  total_var <- total_var + resid_var

  out[, total_var := total_var]
  out[, target_fraction := fifelse(
    is.finite(target_var) & is.finite(total_var) & total_var > 0,
    target_var / total_var,
    NA_real_
  )]

  for (effect_name in extra_random_effects) {
    var_col <- paste0(effect_name, "_var")
    frac_col <- paste0(effect_name, "_fraction")
    out[, (frac_col) := fifelse(
      is.finite(get(var_col)) & is.finite(total_var) & total_var > 0,
      get(var_col) / total_var,
      NA_real_
    )]
  }

  fe <- fixef(fit)
  out[, intercept := unname(fe[[1]])]
  out
}

glmm_empty_success_dt <- function(extra_random_effects = character()) {
  out <- data.table(
    feature = character(),
    ok = logical(),
    target_random_effect = character(),
    target_var = numeric(),
    resid_var = numeric(),
    total_var = numeric(),
    target_fraction = numeric(),
    intercept = numeric()
  )

  for (effect_name in extra_random_effects) {
    out[, (paste0(effect_name, "_var")) := numeric()]
    out[, (paste0(effect_name, "_fraction")) := numeric()]
  }

  out
}

run_glmm_effect_analysis <- function(
    otu,
    sampdat,
    sample_col = "sample",
    fixed_effects = "age_groups_all_foodtype",
    primary_random_effect = "dog_alias",
    extra_random_effects = character(),
    pseudocount = 0.5,
    min_var = 0,
    min_prev = 0.10,
    reml = TRUE,
    workers = max(1, parallel::detectCores() - 1),
    progress = TRUE,
    sort_desc = TRUE,
    output_dir = NULL,
    output_prefix = NULL
) {
  prepped <- glmm_prepare_inputs(
    otu = otu,
    sampdat = sampdat,
    sample_col = sample_col
  )

  otu <- prepped$otu
  sampdat <- prepped$sampdat

  all_random_effects <- unique(c(primary_random_effect, extra_random_effects))
  sampdat <- glmm_validate_model_columns(
    sampdat = sampdat,
    sample_col = sample_col,
    fixed_effects = fixed_effects,
    random_effects = all_random_effects
  )

  otu_clr <- glmm_clr_transform(otu, pseudocount = pseudocount)
  otu_clr <- glmm_filter_taxa(
    otu = otu,
    otu_clr = otu_clr,
    min_var = min_var,
    min_prev = min_prev
  )

  model_formula <- glmm_build_formula(
    fixed_effects = fixed_effects,
    random_effects = all_random_effects
  )

  if (.Platform$OS.type == "unix") {
    future::plan(future::multicore, workers = workers)
  } else {
    future::plan(future::multisession, workers = workers)
  }

  if (isTRUE(progress)) {
    handlers("txtprogressbar")
  }

  feature_ids <- rownames(otu_clr)
  fit_step <- function(feat) {
    glmm_fit_one_feature(
      feature_id = feat,
      otu_clr = otu_clr,
      sampdat = sampdat,
      model_formula = model_formula,
      primary_random_effect = primary_random_effect,
      extra_random_effects = setdiff(all_random_effects, primary_random_effect),
      reml = reml
    )
  }

  if (isTRUE(progress)) {
    with_progress({
      p <- progressor(along = feature_ids)
      res_list <- future_lapply(feature_ids, function(feat) {
        p(sprintf("%s", feat))
        fit_step(feat)
      })
    })
  } else {
    res_list <- future_lapply(feature_ids, fit_step)
  }

  res <- rbindlist(res_list, fill = TRUE)
  res_ok <- res[ok == TRUE]
  res_fail <- res[ok == FALSE]

  if (nrow(res_ok) == 0) {
    res_ok <- glmm_empty_success_dt(
      extra_random_effects = setdiff(all_random_effects, primary_random_effect)
    )
  }

  meta_feature <- data.table(
    feature = rownames(otu_clr),
    prevalence = rowMeans(otu[rownames(otu_clr), , drop = FALSE] > 0),
    mean_count = rowMeans(otu[rownames(otu_clr), , drop = FALSE]),
    var_clr = rowVars(otu_clr)
  )

  res_ok <- merge(res_ok, meta_feature, by = "feature", all.x = TRUE)

  if (isTRUE(sort_desc)) {
    setorder(res_ok, -target_fraction)
  }

  settings <- list(
    sample_col = sample_col,
    fixed_effects = fixed_effects,
    primary_random_effect = primary_random_effect,
    extra_random_effects = extra_random_effects,
    pseudocount = pseudocount,
    min_var = min_var,
    min_prev = min_prev,
    reml = reml,
    workers = workers,
    model_formula = model_formula
  )

  if (!is.null(output_dir)) {
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

    prefix <- if (is.null(output_prefix) || output_prefix == "") {
      primary_random_effect
    } else {
      output_prefix
    }

    fwrite(
      res_ok,
      file.path(output_dir, paste0(prefix, "_variance_ranking.tsv")),
      sep = "\t"
    )

    if (nrow(res_fail) > 0) {
      fwrite(
        res_fail,
        file.path(output_dir, paste0(prefix, "_failed_models.tsv")),
        sep = "\t"
      )
    }
  }

  list(
    res_ok = res_ok,
    res_fail = res_fail,
    otu_clr = otu_clr,
    otu = otu,
    sampdat = sampdat,
    settings = settings
  )
}

run_host_effect_glmm <- function(
    otu,
    sampdat,
    sample_col = "sample",
    fixed_effects = "age_groups_all_foodtype",
    host_col = "dog_alias",
    bio_sample_col = NULL,
    target_method_col = NULL,
    output_dir = NULL,
    output_prefix = "host_effect_glmm"
) {
  extra_random_effects <- character()
  fixed_effects_all <- fixed_effects

  if (!is.null(bio_sample_col)) {
    extra_random_effects <- c(extra_random_effects, bio_sample_col)
  }

  if (!is.null(target_method_col)) {
    fixed_effects_all <- c(fixed_effects_all, target_method_col)
  }

  run_glmm_effect_analysis(
    otu = otu,
    sampdat = sampdat,
    sample_col = sample_col,
    fixed_effects = fixed_effects_all,
    primary_random_effect = host_col,
    extra_random_effects = extra_random_effects,
    output_dir = output_dir,
    output_prefix = output_prefix
  )
}
