suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
})

glmm_resolve_effect_label <- function(effect_label = NULL, res_dt = NULL) {
  if (!is.null(effect_label)) {
    return(effect_label)
  }

  if (!is.null(res_dt) &&
      "target_random_effect" %in% names(res_dt) &&
      nrow(res_dt) > 0 &&
      !all(is.na(res_dt$target_random_effect))) {
    return(unique(na.omit(res_dt$target_random_effect))[1])
  }

  "group"
}

glmm_resolve_feature_col <- function(res_dt, feature_col = NULL) {
  if (!is.null(feature_col)) {
    return(feature_col)
  }

  if ("feature" %in% names(res_dt)) {
    return("feature")
  }

  if ("taxon" %in% names(res_dt)) {
    return("taxon")
  }

  stop("Could not determine feature column. Please provide feature_col.")
}

plot_top_n_effect_bar <- function(
    res_dt,
    n = 20,
    feature_col = NULL,
    fill_col = NULL,
    effect_label = NULL
) {
  feature_col <- glmm_resolve_feature_col(res_dt, feature_col)
  effect_label <- glmm_resolve_effect_label(effect_label, res_dt)
  top_dt <- copy(res_dt[order(-target_fraction)][1:n])

  if (is.null(fill_col) || !fill_col %in% names(top_dt)) {
    top_dt[, ..fill_plot := effect_label]
    fill_col <- "..fill_plot"
  }

  ggplot(
    top_dt,
    aes(x = reorder(get(feature_col), target_fraction), y = target_fraction)
  ) +
    geom_col(aes(fill = get(fill_col)), color = "grey20") +
    coord_flip() +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    labs(
      x = NULL,
      y = paste("Variance fraction explained by", effect_label),
      title = sprintf("Top %d features with strongest %s effect", n, effect_label)
    ) +
    theme_bw(base_size = 12) +
    theme(axis.text.y = element_text(face = "italic"))
}

plot_effect_distribution_by_group <- function(
    res_dt,
    group_col,
    effect_label = NULL
) {
  if (!group_col %in% names(res_dt)) {
    stop("Grouping column not found: ", group_col)
  }

  effect_label <- glmm_resolve_effect_label(effect_label, res_dt)

  ggplot(
    res_dt,
    aes(x = reorder(get(group_col), target_fraction), y = target_fraction)
  ) +
    geom_violin(aes(fill = get(group_col)), color = "transparent", alpha = 0.4) +
    geom_jitter(aes(fill = get(group_col)), size = 3, shape = 21, color = "transparent", alpha = 0.85) +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    coord_flip() +
    labs(
      x = group_col,
      y = paste("Variance fraction explained by", effect_label),
      title = paste(effect_label, "effect by", group_col)
    ) +
    theme_bw(base_size = 12) +
    theme(
      legend.position = "none",
      axis.text.y = element_text(size = 12, face = "italic")
    )
}

plot_effect_vs_prevalence <- function(
    res_dt,
    effect_label = NULL
) {
  effect_label <- glmm_resolve_effect_label(effect_label, res_dt)

  ggplot(res_dt, aes(x = prevalence, y = target_fraction)) +
    geom_point(alpha = 0.6) +
    geom_smooth(method = "loess", se = FALSE, color = "black") +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    scale_x_continuous(labels = percent_format(accuracy = 1)) +
    labs(
      x = "Prevalence across samples",
      y = paste("Variance fraction explained by", effect_label),
      title = paste(effect_label, "effect versus prevalence")
    ) +
    theme_bw(base_size = 12)
}

plot_effect_vs_abundance <- function(
    res_dt,
    abundance_col = "mean_count",
    effect_label = NULL
) {
  if (!abundance_col %in% names(res_dt)) {
    stop("Abundance column not found: ", abundance_col)
  }

  effect_label <- glmm_resolve_effect_label(effect_label, res_dt)

  ggplot(res_dt, aes(x = get(abundance_col), y = target_fraction)) +
    geom_point(alpha = 0.6) +
    scale_x_log10() +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    labs(
      x = paste(abundance_col, "(log10)"),
      y = paste("Variance fraction explained by", effect_label),
      title = paste(effect_label, "effect versus abundance")
    ) +
    theme_bw(base_size = 12)
}

plot_effect_vs_clrvar <- function(
    res_dt,
    effect_label = NULL
) {
  effect_label <- glmm_resolve_effect_label(effect_label, res_dt)

  ggplot(res_dt, aes(x = var_clr, y = target_fraction)) +
    geom_point(alpha = 0.6) +
    geom_smooth(method = "loess", se = FALSE, color = "black") +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    labs(
      x = "CLR variance",
      y = paste("Variance fraction explained by", effect_label),
      title = paste(effect_label, "effect versus CLR variance")
    ) +
    theme_bw(base_size = 12)
}

plot_effect_fraction_histogram <- function(
    res_dt,
    effect_label = NULL,
    thresholds = c(0.1, 0.2, 0.35, 0.5)
) {
  effect_label <- glmm_resolve_effect_label(effect_label, res_dt)
  gg <- ggplot(res_dt, aes(target_fraction)) +
    geom_histogram(alpha = 0.7) +
    scale_x_continuous(labels = percent_format(accuracy = 1)) +
    labs(
      x = paste("Variance fraction explained by", effect_label),
      y = "Frequency",
      title = paste(effect_label, "effect distribution")
    ) +
    theme_bw(base_size = 12)

  if (length(thresholds) > 0) {
    for (thr in thresholds) {
      gg <- gg + geom_vline(xintercept = thr, linetype = "dashed", color = "steelblue")
    }
  }

  gg
}

plot_feature_clr_trajectories <- function(
    feature_id,
    otu_clr,
    sampdat,
    sample_col = "sample",
    x_col,
    group_col,
    color_values = NULL,
    effect_label = NULL
) {
  if (!sample_col %in% names(sampdat)) {
    stop("Sample column not found in metadata: ", sample_col)
  }
  if (!x_col %in% names(sampdat)) {
    stop("x-axis column not found in metadata: ", x_col)
  }
  if (!group_col %in% names(sampdat)) {
    stop("Grouping column not found in metadata: ", group_col)
  }
  if (!feature_id %in% rownames(otu_clr)) {
    stop("Feature not found in otu_clr: ", feature_id)
  }

  effect_label <- glmm_resolve_effect_label(effect_label)

  dt <- data.table(
    sample = colnames(otu_clr),
    value = as.numeric(otu_clr[feature_id, ])
  )

  setnames(dt, "sample", sample_col)
  dt <- merge(dt, as.data.table(sampdat), by = sample_col)

  gg <- ggplot(
    dt,
    aes(x = get(x_col), y = value, group = get(group_col), color = get(group_col))
  ) +
    geom_line(alpha = 0.6) +
    geom_point() +
    labs(
      title = paste("CLR trajectories for", feature_id),
      x = x_col,
      y = "CLR abundance",
      color = effect_label
    ) +
    theme_bw(base_size = 12) +
    theme(legend.position = "none", axis.text.x = element_text(angle = 90, vjust = 1))

  if (!is.null(color_values)) {
    gg <- gg + scale_color_manual(values = color_values)
  }

  gg
}

plot_feature_ratio_trajectories <- function(
    feature_id,
    summary_dt,
    x_col,
    group_col,
    feature_col = NULL,
    abundance_col = "abundance",
    sd_col = "sd",
    color_values = NULL,
    show_legend = FALSE,
    y_label = "Abundance",
    effect_label = NULL
) {
  feature_col <- glmm_resolve_feature_col(summary_dt, feature_col)
  effect_label <- glmm_resolve_effect_label(effect_label)

  needed_cols <- c(feature_col, x_col, group_col, abundance_col)
  missing_cols <- setdiff(needed_cols, names(summary_dt))
  if (length(missing_cols) > 0) {
    stop("Missing columns in summary_dt: ", paste(missing_cols, collapse = ", "))
  }

  plot_data <- summary_dt[get(feature_col) %in% feature_id]

  gg <- ggplot(
    plot_data,
    aes(x = get(x_col), y = get(abundance_col), group = get(group_col))
  ) +
    geom_line(aes(color = get(group_col)), alpha = 0.8, linewidth = 1) +
    geom_point(aes(fill = get(group_col)), color = "grey40", size = 4, shape = 21) +
    labs(
      title = feature_id,
      x = NULL,
      y = y_label,
      color = effect_label,
      fill = effect_label
    ) +
    theme_bw(base_size = 12) +
    theme(
      legend.position = if (isTRUE(show_legend)) "right" else "none",
      plot.title = element_text(face = "italic"),
      axis.text.x = element_text(angle = 90, hjust = 1)
    )

  if (sd_col %in% names(plot_data)) {
    gg <- gg + geom_errorbar(
      aes(
        ymin = get(abundance_col) - get(sd_col),
        ymax = get(abundance_col) + get(sd_col)
      ),
      color = "grey40",
      alpha = 0.8,
      width = 0.2
    )
  }

  if (!is.null(color_values)) {
    gg <- gg +
      scale_fill_manual(values = color_values) +
      scale_color_manual(values = color_values, guide = "none")
  }

  gg
}

classify_effect_strength <- function(
    res_dt,
    tail_prob = 0.90,
    min_fraction = 0.20,
    level_col = NULL,
    breaks = c(0.20, 0.35, 0.50),
    labels = c("low", "moderate", "strong", "very_strong")
) {
  out <- copy(as.data.table(res_dt))

  if (!"target_fraction" %in% names(out)) {
    stop("Expected column 'target_fraction' was not found.")
  }

  if (is.null(level_col) || !level_col %in% names(out)) {
    thr <- max(as.numeric(quantile(out$target_fraction, probs = tail_prob, na.rm = TRUE)), min_fraction)
    out[, host_associated := target_fraction >= thr]
  } else {
    cut_dt <- out[is.finite(target_fraction),
      .(
        n = .N,
        q_tail = as.numeric(quantile(target_fraction, probs = tail_prob, na.rm = TRUE)),
        thr = as.numeric(pmax(
          quantile(target_fraction, probs = tail_prob, na.rm = TRUE),
          min_fraction
        ))
      ),
      by = level_col
    ]

    out[cut_dt, host_associated := (target_fraction >= i.thr), on = level_col]
  }

  out[, effect_tier := fifelse(
    host_associated == TRUE & target_fraction >= breaks[3], labels[4],
    fifelse(
      host_associated == TRUE & target_fraction >= breaks[2], labels[3],
      fifelse(
        host_associated == TRUE & target_fraction >= breaks[1], labels[2], labels[1]
      )
    )
  )]

  out
}
