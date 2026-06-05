# Host (dog) effect on taxa via CLR + mixed models (Sweeny-style; no plots)
# ----------------------------------------------------------------------
# Goal
#  - Quantify, for each taxon, how strongly abundance varies by host (dog)
#  - Use CLR-normalized abundances (log-ratio, compositional)
#  - Fit per-taxon linear mixed models and extract variance components
#  - Output ranked tables (no plotting in this version)
#
# Design assumptions
#  - You have an OTU/ASV/Taxon table: taxa x samples (counts or non-negative abundances)
#  - You have sample metadata with:
#       * sample (matching column names of otu)
#       * dog_alias
#       * age_groups_all_foodtype
#       * (optional) target.subfragment (technical method)
#  - Repeated measures exist within dog. If you also have technical replicates per
#    biological sample, define bio_sample_id (e.g., dog x age x date) and optionally
#    model it as an additional random effect.
#
# References
#  - Sweeny et al. mSystems 2023 tutorial and framework (GLMMs for the microbiome)
#    https://arsweeny.github.io/microbiome-glmm/

suppressPackageStartupMessages({
  library(data.table)
  library(matrixStats)
  library(lme4)
  library(future.apply)
  library(progressr)
})

# -----------------------------
# 0) Inputs you must provide
# -----------------------------

# otu: matrix/data.frame (taxa x samples). Row names = taxa IDs, colnames = sample IDs
# sampdat: data.frame/data.table with at least columns: sample, dog_alias, age_groups_all_foodtype
# distance-based work is separate; here we focus on per-taxon host variance.

# Example placeholders:
# otu    <- otutab_t  # if your object is taxa x samples and numeric
# sampdat <- as.data.frame(sampdat)

# Ensure metadata has sample column matching otu colnames
stopifnot(exists("otu"), exists("sampdat"))

otu <- as.matrix(otu)
if (is.null(rownames(otu)) || is.null(colnames(otu))) {
  stop("otu must have rownames (taxa) and colnames (samples).")
}

sampdat <- as.data.table(sampdat)
stopifnot("sample" %in% names(sampdat))

# Keep only shared samples, and order consistently
shared <- intersect(colnames(otu), sampdat$sample)
if (length(shared) < 5) stop("Too few shared samples between otu and sampdat.")

otu <- otu[, shared, drop = FALSE]
setkey(sampdat, sample)
sampdat <- sampdat[shared]

# Basic sanity
stopifnot(all(colnames(otu) == sampdat$sample))

# -----------------------------
# 1) CLR normalization
# -----------------------------

# CLR requires strictly positive values. For sparse microbiome data, apply a pseudocount.
# This is the standard pragmatic CLR approach used in many pipelines.
# You can tune pseudocount depending on depth/scaling. Common choices: 0.5 or 1.

clr_transform <- function(x_taxa_by_sample, pseudocount = 0.5) {
  x <- x_taxa_by_sample
  storage.mode(x) <- "double"
  if (any(x < 0, na.rm = TRUE)) stop("otu contains negative values.")

  x <- x + pseudocount
  # geometric mean per sample (column)
  gm <- exp(colMeans(log(x)))
  clr <- sweep(log(x), 2, log(gm), FUN = "-")
  clr
}

otu_clr <- clr_transform(otu, pseudocount = 0.5)

# Optional: drop taxa with near-zero variance after CLR (speeds up modeling)
min_var <- 0.0  # set e.g. 1e-6 or 1e-4 if you want
vars <- rowVars(otu_clr)
keep_taxa <- vars > min_var
otu_clr <- otu_clr[keep_taxa, , drop = FALSE]

# Optional: prevalence filter (on original counts)
min_prev <- 0.10  # e.g. 10% of samples non-zero
prev <- rowMeans(otu[rownames(otu_clr), , drop = FALSE] > 0)
otu_clr <- otu_clr[prev >= min_prev, , drop = FALSE]

message(sprintf("Modeling %d taxa after filters (variance + prevalence).", nrow(otu_clr)))

# -----------------------------
# 2) Define design IDs
# -----------------------------

# Make sure these are factors
sampdat[, dog_alias := as.factor(dog_alias)]
sampdat[, age_groups_all_foodtype := as.factor(age_groups_all_foodtype)]

# If you have technical replicates for each biological sample, define a biological sample ID.
# You can choose the appropriate grouping. The simplest for your earlier use is dog x age.
# If you have a more granular sample identifier (e.g. dog x date), use that instead.

# NOTE: You should define bio_sample_id as the identifier of the SAME biological specimen
# measured multiple times (e.g., across methods). If you only have dog+age, this groups
# multiple specimens together and is NOT a true biological-sample ID.
#
# Preferred: if you have a column like sample_core_id (same across methods), use that.
# Example (uncomment and adapt):
#   sampdat[, bio_sample_id := as.factor(sample_core_id)]
#
# Fallback (only if you truly lack a better ID): dog x age
# sampdat[, bio_sample_id := interaction(dog_alias, age_groups_all_foodtype, drop = TRUE)]

# Quick replication check (should be >=2 for many bio_sample_id levels if you have technical replicates)
rep_check <- sampdat[, .N, by = bio_sample_id][order(N)]
message(sprintf("bio_sample_id replication: min=%d, median=%d, max=%d", min(rep_check$N), as.integer(median(rep_check$N)), max(rep_check$N)))

# If you want to explicitly model technical method as fixed effect (optional):
#   sampdat[, target.subfragment := as.factor(target.subfragment)]

# -----------------------------
# 3) Per-taxon mixed model
# -----------------------------

# Core model (answers: what fraction of per-taxon variance is attributable to dog?)
#   y ~ age_groups_all_foodtype + (1 | dog_alias)
#
# If you ALSO want to absorb repeated technical replicates per biological sample:
#   y ~ age_groups_all_foodtype + (1 | dog_alias) + (1 | bio_sample_id)
#
# If you want to include technical method explicitly (fixed):
#   y ~ age_groups_all_foodtype + target.subfragment + (1 | dog_alias) + (1 | bio_sample_id)
#
# For your specific question (host effect): start with the first or second.

build_model_dt <- function(y_vec, sampdat) {
  # returns a data.table with response + predictors
  dt <- copy(sampdat)
  dt[, y := as.numeric(y_vec)]
  dt
}

fit_one_taxon <- function(taxon_id,
                          otu_clr,
                          sampdat,
                          formula = y ~ age_groups_all_foodtype + (1 | dog_alias),
                          REML = TRUE) {
  y <- otu_clr[taxon_id, ]
  dt <- build_model_dt(y, sampdat)

  # Fit model; catch failures (singular fits can occur)
  fit <- tryCatch(
    lmer(formula, data = dt, REML = REML,
         control = lmerControl(check.rankX = "ignore",
                               check.conv.singular = "ignore")),
    error = function(e) e
  )

  if (inherits(fit, "error")) {
    return(data.table(
      taxon = taxon_id,
      ok = FALSE,
      error = fit$message
    ))
  }

  # Extract variance components
  vc <- VarCorr(fit)

  # Random effect variance for dog
  dog_var <- NA_real_
  if ("dog_alias" %in% names(vc)) {
    dog_var <- as.numeric(vc[["dog_alias"]])
  }

  # Residual variance
  resid_var <- attr(vc, "sc")^2

  # Optional: variance for bio_sample_id if included
  bio_var <- NA_real_
  if ("bio_sample_id" %in% names(vc)) {
    bio_var <- as.numeric(vc[["bio_sample_id"]])
  }

  # Variance fractions
  total_var <- sum(c(dog_var, bio_var, resid_var), na.rm = TRUE)
  dog_frac <- if (is.finite(dog_var) && is.finite(total_var) && total_var > 0) dog_var / total_var else NA_real_
  bio_frac <- if (is.finite(bio_var) && is.finite(total_var) && total_var > 0) bio_var / total_var else NA_real_

  # Fixed-effect summary (optional; keep minimal)
  fe <- fixef(fit)

  out <- data.table(
    taxon = taxon_id,
    ok = TRUE,
    dog_var = dog_var,
    bio_var = bio_var,
    resid_var = resid_var,
    dog_fraction = dog_frac,
    bio_fraction = bio_frac,
    total_var = total_var,
    intercept = unname(fe[[1]])
  )

  out
}

# -----------------------------
# 4) Run across taxa (parallel)
# -----------------------------

# Parallel settings
# Use multicore on Linux, multisession on Windows.
# You can set workers based on your machine.

workers <- max(1, parallel::detectCores() - 1)

if (.Platform$OS.type == "unix") {
  future::plan(future::multicore, workers = workers)
} else {
  future::plan(future::multisession, workers = workers)
}

handlers("txtprogressbar")

taxa_ids <- rownames(otu_clr)

# -----------------------------
# 3a) Model specification via flags
# -----------------------------

# Set flags here
include_bio_sample    <- FALSE   # TRUE if you want (1 | bio_sample_id)
include_target_method <- FALSE   # TRUE if you want target.subfragment as fixed effect

# Safety checks
if (include_target_method) {
  if (!"target.subfragment" %in% names(sampdat)) {
    stop("include_target_method=TRUE but 'target.subfragment' not found in sampdat")
  }
  sampdat[, target.subfragment := as.factor(target.subfragment)]
}

if (include_bio_sample) {
  # warn if bio_sample_id has no replication
  rep_check <- sampdat[, .N, by = bio_sample_id]
  if (all(rep_check$N < 2)) {
    warning("bio_sample_id has no replicated levels; bio_sample_id variance will be non-identifiable")
  }
}

# Build model formula programmatically
rhs_terms <- c("age_groups_all_foodtype")

if (include_target_method) {
  rhs_terms <- c(rhs_terms, "target.subfragment")
}

rand_terms <- c("(1 | dog_alias)")

if (include_bio_sample) {
  rand_terms <- c(rand_terms, "(1 | bio_sample_id)")
}

model_formula <- as.formula(
  paste("y ~", paste(c(rhs_terms, rand_terms), collapse = " + "))
)

message("Using model formula: ", deparse(model_formula))

# IMPORTANT:
#  - bio_var will be NA unless include_bio_sample = TRUE
#  - target.subfragment only affects fixed effects, not variance decomposition


with_progress({
  p <- progressor(along = taxa_ids)
  res_list <- future_lapply(taxa_ids, function(tx) {
    p(sprintf("%s", tx))
    fit_one_taxon(tx, otu_clr = otu_clr, sampdat = sampdat, formula = model_formula)
  })
})

res <- rbindlist(res_list, fill = TRUE)

# -----------------------------
# 5) Post-processing and outputs
# -----------------------------

# Drop failed fits, but keep an error log file if needed
res_ok <- res[ok == TRUE]
res_fail <- res[ok == FALSE]

# Rank taxa by dog fraction
setorder(res_ok, -dog_fraction)

# Optional: add prevalence and mean abundance info
meta_tax <- data.table(
  taxon = rownames(otu_clr),
  prevalence = rowMeans(otu[rownames(otu_clr), , drop = FALSE] > 0),
  mean_count = rowMeans(otu[rownames(otu_clr), , drop = FALSE]),
  var_clr = rowVars(otu_clr)
)

res_ok <- merge(res_ok, meta_tax, by = "taxon", all.x = TRUE)

# Save outputs
out_dir <- paste0(res.dir, "/host_effect_glmm_clr")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

fwrite(res_ok, file.path(out_dir, "taxa_ranked_by_dog_variance_fraction.tsv"), sep = "\t")
if (nrow(res_fail) > 0) {
  fwrite(res_fail, file.path(out_dir, "failed_taxa_models.tsv"), sep = "\t")
}

# Minimal console summary
message("Done.")
message(sprintf("Successful taxa models: %d", nrow(res_ok)))
message(sprintf("Failed taxa models: %d", nrow(res_fail)))
message(sprintf("Top dog-fraction taxa: %s", paste(head(res_ok$taxon, 10), collapse = ", ")))

# -----------------------------
# 6) Notes / extensions (no plots here)
# -----------------------------
#  - If you want to compare dog effects between methods, include target.subfragment as fixed
#    and/or stratify by method.
#  - If you want Bayesian uncertainty (credible intervals) on variance fractions, consider MCMCglmm.
#  - If you have strong zero inflation and prefer modeling counts directly, use glmmTMB with NB.
#  - For interpretability, report dog_fraction with prevalence/mean_count to avoid highlighting
#    ultra-rare taxa with unstable variance estimates.
