# =========================================================
# Project      : Shotgun Metagenomics - Microbiome Analysis Pipeline
# Dataset      : PRJNA759642
# Samples      : Human gut microbiome (pediatric ulcerative colitis cohort)
# Script       : Beta Diversity Analysis
# Description  :
#   - Bray-Curtis dissimilarity: species level (primary analysis) and
#     genus level (for comparison with the 16S rRNA analysis)
#   - PCoA ordination (uncorrected, as in the published study)
#   - PERMANOVA adjusted for age and gender (marginal effects)
#   - PERMDISP (homogeneity of multivariate dispersions)
#   - MRM: multiple regression on distance matrices (model of the study)
#   - Sensitivity analyses: cases without treatment and sequencing depth
#   - Exploratory QC plots: species prevalence vs abundance, sequencing depth,
#     MetaPhlAn assignment rate, phylum composition, rarefaction curves
#   - Comparison with the reference values of the published study (optional)
# =========================================================


# =========================================================
# Libraries & Setup
# =========================================================

source(here::here("Setup_Environment", "setup.R"))

set_seed(cfg$seed)

stopifnot(
  !is.null(paths$obj),
  !is.null(paths$obj_beta),
  !is.null(paths$tables_beta),
  !is.null(paths$plot_phy),
  !is.null(paths$plot_beta),
  !is.null(paths$logs),
  exists("group_palette")
)


# =========================================================
# Helper functions
# =========================================================

# Validate a dissimilarity matrix
check_distance_matrix <- function(distance, label) {
  
  mat <- as.matrix(distance)
  
  if (anyNA(mat) || any(!is.finite(mat))) {
    stop("Invalid values in distance matrix: ", label)
  }
  
  if (max(abs(mat - t(mat))) > 1e-10) {
    stop("Distance matrix is not symmetric: ", label)
  }
  
  if (any(abs(diag(mat)) > 1e-10)) {
    stop("Distance matrix diagonal is not zero: ", label)
  }
  
  if (any(mat < -1e-10)) {
    stop("Negative dissimilarities detected: ", label)
  }
  
  message("[QC] Distance matrix passed: ", label)
  
  invisible(TRUE)
}

# Samples x taxa community matrix of a phyloseq object
get_community <- function(ps) {
  
  mat <- as(phyloseq::otu_table(ps), "matrix")
  
  if (phyloseq::taxa_are_rows(ps)) {
    mat <- t(mat)
  }
  
  mat
}

# Model formula "<response> ~ group + covariates (+ extra terms)".
# The response object must exist in the calling environment.
build_formula <- function(response, extra = NULL) {
  
  env <- parent.frame() # chiama l'ambiente con i rispettivi oggetti cosi non li passi in funzione
  
  stats::reformulate(
    c(cfg$group_col, cfg$covariates, extra),
    response = response,
    env = env
  ) # crea la formula ststistica
}

# The model matrix must have full rank (no collinearity or confounding)
check_model <- function(meta_d, label, extra = NULL) {
  
  mm <- stats::model.matrix(
    stats::reformulate(c(cfg$group_col, cfg$covariates, extra)),
    data = meta_d
  )
  
  if (qr(mm)$rank < ncol(mm)) {
    stop(
      "Rank-deficient model (", label, "). ",
      "Check covariate collinearity or confounding."
    )
  }
  
  invisible(TRUE)
}

# PERMANOVA on marginal effects (same model as the 16S analysis)
run_permanova <- function(dist_obj, meta_d, extra = NULL) {
  
  bray_dist <- dist_obj
  
  set.seed(cfg$seed)
  
  vegan::adonis2(
    build_formula("bray_dist", extra),
    data = meta_d,
    permutations = cfg$beta$permutations,
    by = cfg$beta$permanova_by
  )
}

# PERMDISP: homogeneity of multivariate dispersions
run_permdisp <- function(dist_obj, group) {
  
  dispersion <- vegan::betadisper(
    dist_obj,
    group = group,
    type = cfg$beta$permdisp$type,
    bias.adjust = cfg$beta$permdisp$bias_adjust,
    add = cfg$beta$permdisp$add
  )
  
  set.seed(cfg$seed)
  
  test <- vegan::permutest(
    dispersion,
    permutations = cfg$beta$permutations
  )
  
  list(dispersion = dispersion, test = test)
}

# PCoA without correction (ape::pcoa, as used by the published study)
run_pcoa <- function(dist_obj, meta_d) {
  
  pcoa <- ape::pcoa(dist_obj)
  
  stopifnot(ncol(pcoa$vectors) >= 2)
  
  eigenvalues <- pcoa$values$Eigenvalues
  
  coordinates <- data.frame(
    Sample = rownames(pcoa$vectors),
    PCoA1 = pcoa$vectors[, 1],
    PCoA2 = pcoa$vectors[, 2],
    meta_d[rownames(pcoa$vectors), , drop = FALSE],
    row.names = NULL,
    check.names = FALSE
  )
  
  list(
    pcoa = pcoa,
    variance = round(pcoa$values$Relative_eig[1:2] * 100, 2),
    negative_eigenvalue_share = abs(sum(eigenvalues[eigenvalues < 0])) /
      sum(eigenvalues[eigenvalues > 0]),
    coordinates = coordinates
  )
}

# MRM with the dummy variables of the published model:
#   B = b0 + b1*d1 + b2*d2 + b3*age + b4*g1 + b5*g2
#   d1: healthy-UC pairs, d2: UC-UC pairs (reference: healthy-healthy)
#   g1: male-female pairs, g2: female-female pairs (reference: male-male)
#   age: absolute age difference
run_mrm <- function(dist_obj, meta_d) {
  
  labels <- attr(dist_obj, "Labels")
  
  stopifnot(identical(rownames(meta_d), labels))
  
  if (!all(c("Age", "Gender") %in% cfg$covariates)) {
    stop(
      "The MRM implements the model of the published study (Age and Gender). ",
      "Set cfg$beta$mrm$enabled = FALSE or adapt the model."
    )
  }
  
  is_ref  <- meta_d[[cfg$group_col]] == cfg$ref_level
  is_case <- meta_d[[cfg$group_col]] == cfg$case_level
  male    <- meta_d$Gender == cfg$gender_codes[["male"]]
  female  <- meta_d$Gender == cfg$gender_codes[["female"]]
  
  stopifnot(all(is_ref | is_case), all(male | female))
  
  to_dist <- function(m) {
    dimnames(m) <- list(labels, labels)
    stats::as.dist(m)
  }
  
  d1 <- to_dist((is_ref %o% is_case) + (is_case %o% is_ref))
  d2 <- to_dist(is_case %o% is_case)
  g1 <- to_dist((male %o% female) + (female %o% male))
  g2 <- to_dist(female %o% female)
  age_diff <- to_dist(abs(outer(meta_d$Age, meta_d$Age, "-")))
  
  stopifnot(
    length(d1) == length(dist_obj),
    length(age_diff) == length(dist_obj)
  )
  
  set.seed(cfg$seed)
  
  ecodist::MRM(
    dist_obj ~ d1 + d2 + age_diff + g1 + g2,
    nperm = cfg$beta$mrm$nperm
  )
}

# Therapy flags of each sample from the coding defined in the config
parse_treatment_flags <- function(meta_d) {
  
  cols <- cfg$treatment_cols
  
  stopifnot(all(cols %in% colnames(meta_d)))
  
  flags <- vapply(
    cols,
    function(col) {
      
      value <- tolower(trimws(as.character(meta_d[[col]])))
      value[is.na(value)] <- ""
      
      unknown <- setdiff(
        unique(value),
        c(cfg$treatment_positive, cfg$treatment_negative)
      )
      
      if (length(unknown) > 0) {
        stop(
          "Unrecognised values in '", col, "': ",
          paste(unknown, collapse = ", "),
          ". Update cfg$treatment_positive / cfg$treatment_negative."
        )
      }
      
      value %in% cfg$treatment_positive
    },
    logical(nrow(meta_d))
  )
  
  rownames(flags) <- rownames(meta_d)
  
  flags
}

# Format a p-value from a permutation test
format_p <- function(p) {
  if (p < 1e-4) "< 0.0001" else formatC(p, format = "f", digits = 4)
}

# Tidy tables of the statistical tests
tidy_permanova <- function(x, level, scenario, n) {
  
  df <- as.data.frame(x)
  df$Term <- rownames(df)
  rownames(df) <- NULL
  df$Level <- level
  df$Scenario <- scenario
  df$N <- n
  
  df[, c("Level", "Scenario", "N", "Term", "Df", "SumOfSqs", "R2", "F", "Pr(>F)")]
}

tidy_permdisp <- function(x, level, scenario, n) {
  
  df <- as.data.frame(x$test$tab)
  df$Term <- rownames(df)
  rownames(df) <- NULL
  df$Level <- level
  df$Scenario <- scenario
  df$N <- n
  
  df[, c("Level", "Scenario", "N", "Term", "Df", "Sum Sq", "Mean Sq", "F", "N.Perm", "Pr(>F)")]
}

tidy_mrm <- function(x, level, scenario) {
  
  coefficients <- data.frame(
    Term = rownames(x$coef),
    Estimate = x$coef[, 1],
    p_value = x$coef[, 2],
    row.names = NULL
  )
  
  model <- data.frame(
    Term = c("R2", "F"),
    Estimate = c(x$r.squared[["R2"]], x$F.test[["F"]]),
    p_value = c(x$r.squared[["pval"]], x$F.test[["F.pval"]]),
    row.names = NULL
  )
  
  out <- rbind(coefficients, model)
  
  out$Level <- level
  out$Scenario <- scenario
  
  out[, c("Level", "Scenario", "Term", "Estimate", "p_value")]
}

# PCoA plot: colour = disease status, shape = UC therapy, 95% ellipses,
# PERMANOVA result in the corner (as in Fig. 1 of the published study)
plot_pcoa <- function(res, title, subtitle) {
  
  coordinates <- droplevels(res$coordinates)
  
  r2 <- res$permanova[cfg$group_col, "R2"]
  p  <- res$permanova[cfg$group_col, "Pr(>F)"]
  
  annotation <- paste0(
    "PERMANOVA (adjusted for ",
    paste(tolower(cfg$covariates), collapse = " and "),
    ")\nR2 = ", formatC(r2, format = "f", digits = 3),
    ", p = ", format_p(p)
  )
  
  use_shapes <- nlevels(coordinates$Therapy) > 2
  
  p_pcoa <- ggplot2::ggplot(
    coordinates,
    ggplot2::aes(x = PCoA1, y = PCoA2, color = .data[[cfg$group_col]])
  ) +
    ggplot2::stat_ellipse(
      ggplot2::aes(group = .data[[cfg$group_col]]),
      type = "t",
      level = 0.95,
      linewidth = 0.6,
      show.legend = FALSE
    )
  
  if (use_shapes) {
    
    shapes <- c(16, 16, c(1, 2, 3, 4, 7, 5, 6, 8, 9, 10)[seq_len(nlevels(coordinates$Therapy) - 2)])
    
    p_pcoa <- p_pcoa +
      ggplot2::geom_point(
        ggplot2::aes(shape = Therapy),
        size = 3.5,
        alpha = 0.85
      ) +
      ggplot2::scale_shape_manual(
        values = stats::setNames(shapes, levels(coordinates$Therapy))
      )
    
  } else {
    
    p_pcoa <- p_pcoa +
      ggplot2::geom_point(size = 3.5, alpha = 0.85)
  }
  
  p_pcoa +
    ggplot2::scale_color_manual(values = group_palette) +
    ggplot2::annotate(
      "text",
      x = -Inf,
      y = -Inf,
      label = annotation,
      hjust = -0.05,
      vjust = -0.4,
      size = 3.4
    ) +
    ggplot2::labs(
      title = title,
      subtitle = subtitle,
      x = paste0("PCoA 1 (", res$variance[1], "%)"),
      y = paste0("PCoA 2 (", res$variance[2], "%)"),
      color = "Sample type",
      shape = "Therapy"
    ) +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
      plot.subtitle = ggplot2::element_text(hjust = 0.5),
      axis.title = ggplot2::element_text(face = "bold"),
      legend.title = ggplot2::element_text(face = "bold")
    )
}

# Distance of each sample to its group median (PERMDISP)
plot_dispersion <- function(dispersion, group, title) {
  
  distances <- dispersion$distances
  
  df <- data.frame(
    Sample = names(distances),
    DistanceToMedian = as.numeric(distances),
    Group = group[match(names(distances), names(group))]
  )
  
  ggplot2::ggplot(
    df,
    ggplot2::aes(x = Group, y = DistanceToMedian, fill = Group)
  ) +
    ggplot2::geom_boxplot(width = 0.6, alpha = 0.7, outlier.shape = NA) +
    ggplot2::geom_jitter(width = 0.12, size = 2, alpha = 0.75) +
    ggplot2::scale_fill_manual(values = group_palette) +
    ggplot2::labs(
      title = title,
      x = "Sample type",
      y = paste("Distance to group", cfg$beta$permdisp$type)
    ) +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
      axis.title = ggplot2::element_text(face = "bold"),
      legend.position = "none"
    )
}

# Wilcoxon rank-sum p-value between the two groups
group_wilcox_p <- function(value, group) {
  
  stats::wilcox.test(
    value[group == cfg$ref_level],
    value[group == cfg$case_level],
    exact = FALSE
  )$p.value
}

# Prevalence (samples with the taxon detected) and total abundance of each taxon
make_prevalence_table <- function(ps) {
  
  comm <- get_community(ps)
  
  taxonomy <- as.data.frame(
    as(phyloseq::tax_table(ps), "matrix"),
    stringsAsFactors = FALSE
  )[colnames(comm), , drop = FALSE]
  
  data.frame(
    Taxon = colnames(comm),
    Prevalence = colSums(comm > 0),
    TotalAbundance = colSums(comm),
    taxonomy,
    row.names = NULL,
    check.names = FALSE
  )
}

# Prevalence versus total abundance, by phylum (same layout as the 16S analysis)
plot_prevalence <- function(prevalence_df, n_samples) {
  
  ggplot2::ggplot(
    prevalence_df,
    ggplot2::aes(
      x = TotalAbundance,
      y = Prevalence / n_samples,
      color = Phylum
    )
  ) +
    ggplot2::geom_hline(
      yintercept = cfg$prevalence_guide,
      linetype = "dashed",
      color = "grey50"
    ) +
    ggplot2::geom_point(size = 2, alpha = 0.6) +
    ggplot2::scale_x_log10() +
    ggplot2::facet_wrap(~ Phylum, scales = "free_y") +
    ggplot2::labs(
      title = "Species prevalence vs total abundance",
      x = "Total abundance (estimated reads, log10)",
      y = "Prevalence (fraction of samples)"
    ) +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
      axis.title = ggplot2::element_text(face = "bold"),
      legend.position = "none"
    )
}

# Sequencing depth by group, with the QC threshold of the config
plot_depth <- function(meta_all) {
  
  p <- group_wilcox_p(meta_all$reads_processed, meta_all[[cfg$group_col]])
  
  ggplot2::ggplot(
    meta_all,
    ggplot2::aes(x = reads_processed, fill = .data[[cfg$group_col]])
  ) +
    ggplot2::geom_histogram(bins = 15, color = "black") +
    ggplot2::geom_vline(
      xintercept = cfg$qc$min_reads_processed,
      linetype = "dashed",
      color = "grey30"
    ) +
    ggplot2::facet_wrap(cfg$group_col, ncol = 1) +
    ggplot2::scale_fill_manual(values = group_palette, guide = "none") +
    ggplot2::scale_x_continuous(
      labels = scales::label_number(scale = 1e-6, suffix = " M")
    ) +
    ggplot2::labs(
      title = "Shotgun sequencing depth",
      subtitle = paste0(
        "Wilcoxon rank-sum test between groups: p = ", format_p(p),
        " (dashed line: QC threshold)"
      ),
      x = "Reads processed by MetaPhlAn",
      y = "Number of samples"
    ) +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
      plot.subtitle = ggplot2::element_text(hjust = 0.5),
      axis.title = ggplot2::element_text(face = "bold"),
      strip.text = ggplot2::element_text(face = "bold")
    )
}

# Percentage of reads assigned to known clades, by group
plot_assignment <- function(meta_all) {
  
  p <- group_wilcox_p(meta_all$pct_assigned, meta_all[[cfg$group_col]])
  
  ggplot2::ggplot(
    meta_all,
    ggplot2::aes(
      x = .data[[cfg$group_col]],
      y = pct_assigned,
      fill = .data[[cfg$group_col]]
    )
  ) +
    ggplot2::geom_boxplot(width = 0.6, alpha = 0.7, outlier.shape = NA) +
    ggplot2::geom_jitter(width = 0.12, size = 2, alpha = 0.75) +
    ggplot2::geom_hline(
      yintercept = cfg$qc$min_pct_assigned,
      linetype = "dashed",
      color = "grey30"
    ) +
    ggplot2::scale_fill_manual(values = group_palette) +
    ggplot2::scale_y_continuous(limits = c(0, NA)) +
    ggplot2::labs(
      title = "Reads assigned to known clades by MetaPhlAn",
      subtitle = paste0(
        "Wilcoxon rank-sum test between groups: p = ", format_p(p),
        " (dashed line: QC threshold)"
      ),
      x = "Sample type",
      y = "Assigned reads (%)"
    ) +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
      plot.subtitle = ggplot2::element_text(hjust = 0.5),
      axis.title = ggplot2::element_text(face = "bold"),
      legend.position = "none"
    )
}

# Colours of the phyla: Okabe-Ito palette, grey for the grouped minor phyla
phylum_colors <- function(phyla) {
  
  other <- cfg$composition$other_label
  
  major <- setdiff(phyla, other)
  
  base <- unname(grDevices::palette.colors(8, palette = "Okabe-Ito")[-1])
  
  colors <- if (length(major) <= length(base)) {
    base[seq_len(length(major))]
  } else {
    grDevices::colorRampPalette(base)(length(major))
  }
  
  colors <- stats::setNames(colors, major)
  
  if (other %in% phyla) colors[other] <- "grey70"
  
  colors
}

# Relative abundance (samples x taxa) summed at a taxonomic rank
make_rank_matrix <- function(ps_rel, rank) {
  
  comm <- get_community(ps_rel)
  
  taxonomy <- as(phyloseq::tax_table(ps_rel), "matrix")
  
  groups <- taxonomy[colnames(comm), rank]
  
  stopifnot(!anyNA(groups))
  
  mat <- t(rowsum(t(comm), group = groups))
  
  stopifnot(all(abs(rowSums(mat) - 1) < 1e-8))
  
  mat
}

# Stacked bars: phyla above the mean-abundance threshold, the rest grouped
plot_composition <- function(phylum_mat, meta_all) {
  
  mean_abundance <- colMeans(phylum_mat)
  
  major <- names(mean_abundance)[mean_abundance >= cfg$composition$min_mean_abundance]
  minor <- setdiff(colnames(phylum_mat), major)
  
  plot_mat <- phylum_mat[, major, drop = FALSE]
  
  if (length(minor) > 0) {
    plot_mat <- cbind(
      plot_mat,
      stats::setNames(
        rowSums(phylum_mat[, minor, drop = FALSE]),
        cfg$composition$other_label
      )
    )
  }
  
  composition_df <- data.frame(
    Sample = rep(rownames(plot_mat), times = ncol(plot_mat)),
    Phylum = rep(colnames(plot_mat), each = nrow(plot_mat)),
    Abundance = as.vector(plot_mat),
    stringsAsFactors = FALSE
  )
  
  composition_df[[cfg$group_col]] <- meta_all[composition_df$Sample, cfg$group_col]
  
  sample_order <- rownames(meta_all)[order(meta_all[[cfg$group_col]], rownames(meta_all))]
  
  composition_df$Sample <- factor(composition_df$Sample, levels = sample_order)
  
  phylum_order <- names(sort(colMeans(plot_mat)))
  
  composition_df$Phylum <- factor(composition_df$Phylum, levels = phylum_order)
  
  ggplot2::ggplot(
    composition_df,
    ggplot2::aes(x = Sample, y = Abundance, fill = Phylum)
  ) +
    ggplot2::geom_col(width = 0.9) +
    ggplot2::facet_grid(
      stats::reformulate(cfg$group_col),
      scales = "free_x",
      space = "free_x"
    ) +
    ggplot2::scale_fill_manual(values = phylum_colors(phylum_order)) +
    ggplot2::scale_y_continuous(
      labels = scales::percent,
      expand = c(0, 0)
    ) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(
      title = paste0(cfg$composition$rank, "-level microbial composition"),
      x = NULL,
      y = "Relative abundance",
      fill = cfg$composition$rank
    ) +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
      strip.text = ggplot2::element_text(face = "bold", size = 11),
      axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1, size = 7),
      axis.title.y = ggplot2::element_text(face = "bold"),
      legend.title = ggplot2::element_text(face = "bold"),
      legend.text = ggplot2::element_text(size = 9)
    )
}

# Rarefaction curves of the estimated reads (base graphics, as in the 16S analysis)
save_rarefaction_curves <- function(counts_comm, meta_all, file) {
  
  xmax <- if (is.null(cfg$beta$rarecurve$xmax)) {
    max(rowSums(counts_comm))
  } else {
    cfg$beta$rarecurve$xmax
  }
  
  curve_colors <- unname(
    group_palette[as.character(meta_all[rownames(counts_comm), cfg$group_col])]
  )
  
  grDevices::png(file, width = 1800, height = 1200, res = 200)
  
  on.exit(grDevices::dev.off(), add = TRUE)
  
  # Estimated reads have no singletons by construction: the vegan warning
  # about the absence of counts equal to 1 is expected and is muffled here
  withCallingHandlers(
    vegan::rarecurve(
      counts_comm,
      step = cfg$beta$rarecurve$step,
      xlim = c(0, xmax),
      label = FALSE,
      xlab = "Number of estimated reads",
      ylab = "Number of species",
      col = curve_colors
    ),
    warning = function(w) {
      if (grepl("most observed count data have counts 1|function should be used for observed counts", conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    }
  )
  
  graphics::legend(
    "bottomright",
    legend = names(group_palette),
    col = unname(group_palette),
    lwd = 2,
    bty = "n"
  )
  
  invisible(file)
}

# Complete beta-diversity analysis of one relative-abundance phyloseq object
run_beta_analysis <- function(ps_rel, label, meta_all) {
  
  message("[ANALYSIS] ", label, ": Bray-Curtis dissimilarity...")
  
  comm <- get_community(ps_rel)
  
  stopifnot(
    all(is.finite(comm)),
    all(comm >= 0),
    all(abs(rowSums(comm) - 1) < 1e-8)
  )
  
  bray <- vegan::vegdist(comm, method = cfg$beta$distance)
  
  check_distance_matrix(bray, paste(label, "Bray-Curtis"))
  
  meta_d <- meta_all[attr(bray, "Labels"), , drop = FALSE]
  
  stopifnot(identical(rownames(meta_d), attr(bray, "Labels")))
  
  check_model(meta_d, label)
  
  message(
    "[ANALYSIS] ", label, ": PERMANOVA, dissimilarity ~ ",
    paste(c(cfg$group_col, cfg$covariates), collapse = " + "),
    " (", cfg$beta$permanova_by, " effects, ",
    cfg$beta$permutations, " permutations)..."
  )
  
  permanova <- run_permanova(bray, meta_d)
  
  print(permanova)
  
  message("[ANALYSIS] ", label, ": PCoA...")
  
  pcoa <- run_pcoa(bray, meta_d)
  
  message(
    "[QC] ", label, " PCoA variance explained - Axis 1: ", pcoa$variance[1],
    "%; Axis 2: ", pcoa$variance[2], "%; negative eigenvalues: ",
    round(pcoa$negative_eigenvalue_share * 100, 2), "% of the positive total."
  )
  
  message("[ANALYSIS] ", label, ": PERMDISP...")
  
  permdisp <- run_permdisp(bray, meta_d[[cfg$group_col]])
  
  print(permdisp$test)
  
  if (permdisp$test$tab[["Pr(>F)"]][1] < 0.05) {
    message(
      "[QC] ", label, ": dispersion differs between groups; ",
      "interpret the PERMANOVA as a combined effect of location and dispersion."
    )
  }
  
  mrm <- NULL
  
  if (isTRUE(cfg$beta$mrm$enabled)) {
    
    message("[ANALYSIS] ", label, ": MRM (", cfg$beta$mrm$nperm, " permutations)...")
    
    mrm <- run_mrm(bray, meta_d)
    
    print(mrm)
  }
  
  res <- list(
    label = label,
    distance = bray,
    meta = meta_d,
    permanova = permanova,
    pcoa = pcoa$pcoa,
    variance = pcoa$variance,
    negative_eigenvalue_share = pcoa$negative_eigenvalue_share,
    coordinates = pcoa$coordinates,
    permdisp = permdisp,
    mrm = mrm
  )
  
  res$pcoa_plot <- plot_pcoa(
    res,
    title = paste0(label, "-level beta diversity"),
    subtitle = "Bray-Curtis dissimilarity"
  )
  
  res$dispersion_plot <- plot_dispersion(
    permdisp$dispersion,
    stats::setNames(as.character(meta_d[[cfg$group_col]]), rownames(meta_d)),
    paste0(label, "-level multivariate dispersion")
  )
  
  res
}


# =========================================================
# Load phyloseq objects
# =========================================================

message("[LOAD] Loading MetaPhlAn species-level phyloseq objects...")

ps_species <- readRDS(file.path(paths$obj, "phyloseq_shotgun_species_relab.rds"))
ps_counts  <- readRDS(file.path(paths$obj, "phyloseq_shotgun_species_counts.rds"))

stopifnot(
  inherits(ps_species, "phyloseq"),
  inherits(ps_counts, "phyloseq"),
  phyloseq::nsamples(ps_species) == cfg$n_samples,
  setequal(phyloseq::sample_names(ps_species), phyloseq::sample_names(ps_counts)),
  setequal(phyloseq::taxa_names(ps_species), phyloseq::taxa_names(ps_counts))
)

message(
  "[CHECK] Loaded objects: ",
  phyloseq::nsamples(ps_species), " samples x ",
  phyloseq::ntaxa(ps_species), " species."
)


# =========================================================
# Validate abundance data
# =========================================================

message("[CHECK] Validating abundance matrices...")

species_comm <- get_community(ps_species)
counts_comm  <- get_community(ps_counts)[rownames(species_comm), colnames(species_comm)]

stopifnot(
  !anyDuplicated(rownames(species_comm)),
  !anyDuplicated(colnames(species_comm)),
  all(is.finite(species_comm)),
  all(species_comm >= 0),
  all(abs(rowSums(species_comm) - 1) < 1e-8),
  all(is.finite(counts_comm)),
  all(counts_comm >= 0),
  all(counts_comm == round(counts_comm))
)

message("[CHECK] Relative abundances sum to 1 and read counts are integers.")


# =========================================================
# Prepare and validate metadata
# =========================================================

message("[LOAD] Preparing sample metadata...")

# data.frame() returns a plain data frame; as.data.frame() would keep the S4
# class of phyloseq::sample_data, which model.matrix() and wilcox.test() reject
meta <- data.frame(
  phyloseq::sample_data(ps_species),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

stopifnot(identical(class(meta), "data.frame"), !isS4(meta))

meta <- meta[rownames(species_comm), , drop = FALSE]

stopifnot(
  identical(rownames(meta), rownames(species_comm)),
  !anyDuplicated(rownames(meta))
)

required_variables <- c(
  cfg$group_col, cfg$covariates, "LibrarySize", "reads_processed", "pct_assigned"
)

missing_variables <- setdiff(required_variables, colnames(meta))

if (length(missing_variables) > 0) {
  stop("Missing metadata variables: ", paste(missing_variables, collapse = ", "))
}

# Convert variables to appropriate types (through character, never through
# the internal codes of a factor)
meta[[cfg$group_col]] <- factor(
  as.character(meta[[cfg$group_col]]),
  levels = c(cfg$ref_level, cfg$case_level)
)

meta$Age <- suppressWarnings(as.numeric(as.character(meta$Age)))

meta$Gender <- factor(as.character(meta$Gender))

meta$LibrarySize <- as.numeric(meta$LibrarySize)

if (anyNA(meta[, required_variables]) || any(!is.finite(meta$Age))) {
  stop("Missing or invalid values detected in required metadata.")
}

stopifnot(all(levels(meta$Gender) %in% unname(cfg$gender_codes)))

# The library size saved by the import script must match the count table
stopifnot(isTRUE(all.equal(
  unname(rowSums(counts_comm)),
  unname(meta$LibrarySize)
)))

group_sizes <- table(meta[[cfg$group_col]])

if (length(group_sizes) != 2 || any(group_sizes < 2)) {
  stop("Both groups must be represented by at least two samples.")
}

message("[QC] Clinical group distribution:")
print(group_sizes)

message("[QC] Gender distribution:")
print(table(meta$Gender, meta[[cfg$group_col]]))

message("[QC] Age distribution:")

age_group_summary <- meta |>
  dplyr::group_by(.data[[cfg$group_col]]) |>
  dplyr::summarise(
    n = dplyr::n(),
    mean_age = mean(Age),
    sd_age = stats::sd(Age),
    median_age = stats::median(Age),
    min_age = min(Age),
    max_age = max(Age),
    .groups = "drop"
  )

print(age_group_summary)

# Sequencing depth by group: sequencing depth is the main technical confounder
# (the published study reports much lower depth in the case group)
message("[QC] Sequencing depth and assignment rate by clinical group:")

depth_group_summary <- meta |>
  dplyr::group_by(.data[[cfg$group_col]]) |>
  dplyr::summarise(
    n = dplyr::n(),
    median_reads_processed = stats::median(reads_processed),
    min_reads_processed = min(reads_processed),
    max_reads_processed = max(reads_processed),
    median_library_size = stats::median(LibrarySize),
    min_library_size = min(LibrarySize),
    max_library_size = max(LibrarySize),
    median_pct_assigned = stats::median(pct_assigned),
    min_pct_assigned = min(pct_assigned),
    .groups = "drop"
  )

print(depth_group_summary)

depth_test <- stats::wilcox.test(
  meta$LibrarySize[meta[[cfg$group_col]] == cfg$ref_level],
  meta$LibrarySize[meta[[cfg$group_col]] == cfg$case_level],
  exact = FALSE
)

message(
  "[QC] Wilcoxon test of library size between groups: p = ",
  signif(depth_test$p.value, 3)
)

# ---------------------------------------------------------
# Sample independence
# ---------------------------------------------------------

# Free permutations assume independent observational units
if (cfg$subject_col %in% colnames(meta)) {
  
  subject_ids <- as.character(meta[[cfg$subject_col]])
  
  if (anyNA(subject_ids) || any(!nzchar(subject_ids)) || anyDuplicated(subject_ids)) {
    stop(
      "Missing or repeated subject identifiers in '", cfg$subject_col,
      "'. The permutation strategy must be adapted to the study design."
    )
  }
  
  message("[QC] One sample per subject confirmed using: ", cfg$subject_col)
  
} else {
  
  warning(
    "No subject identifier '", cfg$subject_col, "' found in the metadata. ",
    "Verify that each sample is an independent subject before interpreting ",
    "the permutation tests."
  )
}

# ---------------------------------------------------------
# Therapy of the cases (optional module, Fig. 1 of the published study)
# ---------------------------------------------------------

message("[ANALYSIS] Reading therapy information...")

is_ref  <- meta[[cfg$group_col]] == cfg$ref_level
is_case <- meta[[cfg$group_col]] == cfg$case_level

if (length(cfg$treatment_cols) > 0) {
  
  treatment_flags <- parse_treatment_flags(meta)
  
  therapy_code <- apply(
    treatment_flags,
    1,
    function(x) paste0(sort(unname(cfg$treatment_labels[cfg$treatment_cols][x])), collapse = "")
  )
  
  if (any(is_ref & rowSums(treatment_flags) > 0)) {
    warning("Treatments are recorded for samples of the reference group.")
  }
  
  therapy <- ifelse(
    is_ref, cfg$ref_level,
    ifelse(therapy_code == "", cfg$case_level, paste0(cfg$case_level, " with ", therapy_code))
  )
  
  meta$Therapy <- factor(
    therapy,
    levels = c(cfg$ref_level, cfg$case_level, sort(setdiff(unique(therapy), c(cfg$ref_level, cfg$case_level))))
  )
  
  meta$Case_treated <- is_case & rowSums(treatment_flags) > 0
  
  message("[QC] Therapy distribution:")
  print(table(meta$Therapy))
  
  message(
    "[QC] ", cfg$case_level, " cases under treatment: ", sum(meta$Case_treated),
    "; without treatment: ", sum(is_case & !meta$Case_treated)
  )
  
} else {
  
  message(
    "[SKIP] No treatment variables configured: therapy shapes and the ",
    "analysis without treated cases are not performed."
  )
  
  meta$Therapy <- meta[[cfg$group_col]]
  meta$Case_treated <- FALSE
}


# =========================================================
# Exploratory QC plots
# =========================================================

message("[ANALYSIS] Generating exploratory QC plots...")

# ---------------------------------------------------------
# Species prevalence vs abundance
# ---------------------------------------------------------

prevalence_table <- make_prevalence_table(ps_counts)

p_prevalence <- plot_prevalence(prevalence_table, nrow(meta))

print(p_prevalence)

save_plot(
  p_prevalence,
  filename = "species_prevalence_vs_abundance.png",
  dir = paths$plot_phy,
  width = 14,
  height = 10
)

# ---------------------------------------------------------
# Sequencing depth and MetaPhlAn assignment rate
# ---------------------------------------------------------

p_depth <- plot_depth(meta)

print(p_depth)

save_plot(
  p_depth,
  filename = "shotgun_sequencing_depth.png",
  dir = paths$plot_phy,
  width = 8,
  height = 7
)

p_assignment <- plot_assignment(meta)

print(p_assignment)

save_plot(
  p_assignment,
  filename = "metaphlan_assignment_rate.png",
  dir = paths$plot_phy,
  width = 6,
  height = 6
)

# ---------------------------------------------------------
# Phylum composition
# ---------------------------------------------------------

phylum_matrix <- make_rank_matrix(ps_species, cfg$composition$rank)

message(
  "[QC] ", ncol(phylum_matrix), " ", tolower(cfg$composition$rank), "s detected; ",
  sum(colMeans(phylum_matrix) >= cfg$composition$min_mean_abundance),
  " above the mean-abundance threshold of ", cfg$composition$min_mean_abundance, "."
)

p_composition <- plot_composition(phylum_matrix, meta)

print(p_composition)

save_plot(
  p_composition,
  filename = "phylum_composition.png",
  dir = paths$plot_phy,
  width = 14,
  height = 7
)

# ---------------------------------------------------------
# Rarefaction curves (estimated reads)
# ---------------------------------------------------------

if (isTRUE(cfg$beta$rarecurve$enabled)) {
  
  message(
    "[ANALYSIS] Rarefaction curves of the estimated reads ",
    "(a diagnostic of the dependence of richness on depth, not a raw-read rarefaction)..."
  )
  
  save_rarefaction_curves(
    counts_comm,
    meta,
    file.path(paths$plot_phy, "rarefaction_curves_species.png")
  )
}


# =========================================================
# Species-level beta diversity (primary analysis)
# =========================================================

res_species <- run_beta_analysis(ps_species, "Species", meta)

print(res_species$pcoa_plot)

print(res_species$dispersion_plot)


# =========================================================
# Genus-level beta diversity (secondary analysis)
# =========================================================

message("[ANALYSIS] Aggregating species-level profiles to genus...")

ps_genus <- phyloseq::tax_glom(
  ps_species,
  taxrank = "Genus",
  NArm = FALSE
)

# Aggregation sums relative abundances: every sample must still sum to 1
stopifnot(all(abs(phyloseq::sample_sums(ps_genus) - 1) < 1e-8))

message(
  "[CHECK] Genus-level object: ",
  phyloseq::nsamples(ps_genus), " samples x ",
  phyloseq::ntaxa(ps_genus), " genera."
)

res_genus <- run_beta_analysis(ps_genus, "Genus", meta)

print(res_genus$pcoa_plot)

print(res_genus$dispersion_plot)


# =========================================================
# Sensitivity analyses (species level)
# =========================================================

message("[ANALYSIS] Sensitivity analyses...")

sensitivity_rows <- list()
permanova_rows   <- list()
permdisp_rows    <- list()

add_sensitivity <- function(scenario, n, permanova, permdisp = NULL) {
  
  row <- permanova[cfg$group_col, ]
  
  sensitivity_rows[[length(sensitivity_rows) + 1]] <<- data.frame(
    Scenario = scenario,
    N = n,
    R2_group = row[["R2"]],
    p_PERMANOVA = row[["Pr(>F)"]],
    p_PERMDISP = if (is.null(permdisp)) NA_real_ else permdisp$test$tab[["Pr(>F)"]][1]
  )
}

# Primary analysis
add_sensitivity("All samples", nrow(meta), res_species$permanova, res_species$permdisp)

# ---------------------------------------------------------
# Cases without treatment (as in the published study)
# ---------------------------------------------------------

res_species_untreated <- NULL

if (isTRUE(cfg$sensitivity$exclude_treated_cases) && any(meta$Case_treated)) {
  
  message("[ANALYSIS] Species-level analysis without treated UC cases...")
  
  ps_untreated <- phyloseq::prune_samples(
    rownames(meta)[!meta$Case_treated],
    ps_species
  )
  
  res_species_untreated <- run_beta_analysis(
    ps_untreated,
    paste("Species without treated", cfg$case_level),
    meta
  )
  
  print(res_species_untreated$pcoa_plot)
  
  add_sensitivity(
    paste("Without treated", cfg$case_level),
    phyloseq::nsamples(ps_untreated),
    res_species_untreated$permanova,
    res_species_untreated$permdisp
  )
}

# ---------------------------------------------------------
# Sequencing depth as an additional covariate
# ---------------------------------------------------------

if (isTRUE(cfg$sensitivity$depth_covariate)) {
  
  message("[ANALYSIS] PERMANOVA with log10(library size) as covariate...")
  
  meta$log10_LibrarySize <- log10(meta$LibrarySize)
  
  meta_depth <- meta[attr(res_species$distance, "Labels"), , drop = FALSE]
  
  check_model(meta_depth, "depth covariate", extra = "log10_LibrarySize")
  
  permanova_depth <- run_permanova(
    res_species$distance,
    meta_depth,
    extra = "log10_LibrarySize"
  )
  
  print(permanova_depth)
  
  add_sensitivity(
    "Adjusted for log10(library size)",
    nrow(meta_depth),
    permanova_depth
  )
  
  permanova_rows[["depth"]] <- tidy_permanova(
    permanova_depth, "Species", "Adjusted for log10(library size)", nrow(meta_depth)
  )
}

# ---------------------------------------------------------
# Rarefaction to equal depth (averaged over repeated subsamplings)
# ---------------------------------------------------------

if (isTRUE(cfg$beta$rarefaction$enabled)) {
  
  message(
    "[QC] Minimum library size: ", format(min(rowSums(counts_comm)), big.mark = ","),
    " estimated reads."
  )
  
  for (depth in cfg$beta$rarefaction$levels) {
    
    keep <- rownames(counts_comm)[rowSums(counts_comm) >= depth]
    
    groups_kept <- table(meta[keep, cfg$group_col])
    
    if (length(keep) < 6 || any(groups_kept < 2)) {
      message("[SKIP] Rarefaction at ", format(depth, big.mark = ",", scientific = FALSE), ": too few samples.")
      next
    }
    
    message(
      "[ANALYSIS] Rarefaction at ", format(depth, big.mark = ",", scientific = FALSE),
      " reads (", length(keep), " samples, ",
      cfg$beta$rarefaction$n_iterations, " iterations)..."
    )
    
    set.seed(cfg$seed)
    
    # Estimated reads have no singletons by construction: the vegan warning
    # about the absence of counts equal to 1 is expected and is muffled here
    bray_rarefied <- withCallingHandlers(
      vegan::avgdist(
        counts_comm[keep, , drop = FALSE],
        sample = depth,
        iterations = cfg$beta$rarefaction$n_iterations,
        dmethod = cfg$beta$distance
      ),
      warning = function(w) {
        if (grepl("most observed count data have counts 1|function should be used for observed counts", conditionMessage(w))) {
          invokeRestart("muffleWarning")
        }
      }
    )
    
    meta_rarefied <- meta[attr(bray_rarefied, "Labels"), , drop = FALSE]
    
    permanova_rarefied <- run_permanova(bray_rarefied, meta_rarefied)
    
    permdisp_rarefied <- run_permdisp(bray_rarefied, meta_rarefied[[cfg$group_col]])
    
    scenario <- paste0("Rarefied to ", format(depth, big.mark = ",", scientific = FALSE), " reads")
    
    add_sensitivity(scenario, length(keep), permanova_rarefied, permdisp_rarefied)
    
    permanova_rows[[scenario]] <- tidy_permanova(
      permanova_rarefied, "Species", scenario, length(keep)
    )
    
    permdisp_rows[[scenario]] <- tidy_permdisp(
      permdisp_rarefied, "Species", scenario, length(keep)
    )
  }
}

sensitivity_summary <- do.call(rbind, sensitivity_rows)

message("[RESULTS] Sensitivity of the disease effect on beta diversity:")
print(sensitivity_summary)


# =========================================================
# Summary tables and comparison with the published study
# =========================================================

message("[RESULTS] Extracting statistical results...")

permanova_results <- dplyr::bind_rows(
  tidy_permanova(res_species$permanova, "Species", "All samples", nrow(meta)),
  tidy_permanova(res_genus$permanova, "Genus", "All samples", nrow(meta)),
  if (!is.null(res_species_untreated)) {
    tidy_permanova(
      res_species_untreated$permanova, "Species",
      paste("Without treated", cfg$case_level), nrow(res_species_untreated$meta)
    )
  },
  dplyr::bind_rows(permanova_rows)
)

permdisp_results <- dplyr::bind_rows(
  tidy_permdisp(res_species$permdisp, "Species", "All samples", nrow(meta)),
  tidy_permdisp(res_genus$permdisp, "Genus", "All samples", nrow(meta)),
  if (!is.null(res_species_untreated)) {
    tidy_permdisp(
      res_species_untreated$permdisp, "Species",
      paste("Without treated", cfg$case_level), nrow(res_species_untreated$meta)
    )
  },
  dplyr::bind_rows(permdisp_rows)
)

mrm_results <- NULL

if (isTRUE(cfg$beta$mrm$enabled)) {
  
  mrm_results <- dplyr::bind_rows(
    tidy_mrm(res_species$mrm, "Species", "All samples"),
    tidy_mrm(res_genus$mrm, "Genus", "All samples")
  )
}

message("[RESULTS] PERMANOVA summary:")
print(permanova_results)

message("[RESULTS] PERMDISP summary:")
print(permdisp_results)

if (!is.null(mrm_results)) {
  message("[RESULTS] MRM summary:")
  print(mrm_results)
}

# Reference values of the published study (optional module; different
# profiling tools: the numbers are expected to be similar, not identical)
paper_comparison <- NULL

if (!is.null(cfg$paper)) {
  
  comparison_metrics <- c(
    "PERMANOVA R2, group effect (species level)"
  )
  comparison_this <- res_species$permanova[cfg$group_col, "R2"]
  comparison_paper <- cfg$paper$permanova_r2_species
  
  if (!is.null(mrm_results)) {
    
    mrm_species <- mrm_results[mrm_results$Level == "Species", ]
    
    comparison_metrics <- c(
      comparison_metrics,
      "MRM R2 (species level)",
      "MRM coefficient d1 (case-reference vs reference-reference pairs)",
      "MRM coefficient d2 (case-case vs reference-reference pairs)"
    )
    
    comparison_this <- c(
      comparison_this,
      mrm_species$Estimate[mrm_species$Term == "R2"],
      mrm_species$Estimate[mrm_species$Term == "d1"],
      mrm_species$Estimate[mrm_species$Term == "d2"]
    )
    
    comparison_paper <- c(
      comparison_paper,
      cfg$paper$mrm_r2,
      cfg$paper$mrm_d1,
      cfg$paper$mrm_d2
    )
  }
  
  paper_comparison <- data.frame(
    Metric = comparison_metrics,
    This_analysis = comparison_this,
    Paper = comparison_paper
  )
  
  paper_comparison$Difference <- paper_comparison$This_analysis - paper_comparison$Paper
  
  message("[RESULTS] Comparison with the published study:")
  print(paper_comparison)
  
} else {
  
  message("[SKIP] No reference values configured (cfg$paper): comparison not performed.")
}


# =========================================================
# Final diagnostics
# =========================================================

message("[QC] Running final diagnostics...")

stopifnot(
  nrow(res_species$coordinates) == cfg$n_samples,
  nrow(res_genus$coordinates) == cfg$n_samples,
  all(is.finite(res_species$coordinates$PCoA1)),
  all(is.finite(res_species$coordinates$PCoA2)),
  all(is.finite(res_genus$coordinates$PCoA1)),
  all(is.finite(res_genus$coordinates$PCoA2)),
  all(is.finite(permanova_results$R2[!is.na(permanova_results$R2)])),
  all(permanova_results[["Pr(>F)"]][!is.na(permanova_results[["Pr(>F)"]])] > 0)
)

message("[QC] Final diagnostics completed.")


# =========================================================
# Save analysis objects
# =========================================================

message("[OUTPUT] Saving results...")

# ---------------------------------------------------------
# R objects (obj_beta)
# ---------------------------------------------------------

save_rds(res_species$distance, filename = "bray_curtis_distance_species.rds", dir = paths$obj_beta)
save_rds(res_genus$distance, filename = "bray_curtis_distance_genus.rds", dir = paths$obj_beta)
save_rds(res_species$permanova, filename = "permanova_bray_curtis_species.rds", dir = paths$obj_beta)
save_rds(res_genus$permanova, filename = "permanova_bray_curtis_genus.rds", dir = paths$obj_beta)
save_rds(res_species$permdisp, filename = "betadisper_test_bray_curtis_species.rds", dir = paths$obj_beta)
save_rds(res_genus$permdisp, filename = "betadisper_test_bray_curtis_genus.rds", dir = paths$obj_beta)
save_rds(res_species$pcoa, filename = "pcoa_bray_curtis_species.rds", dir = paths$obj_beta)
save_rds(res_genus$pcoa, filename = "pcoa_bray_curtis_genus.rds", dir = paths$obj_beta)
save_rds(ps_genus, filename = "phyloseq_shotgun_genus_relab.rds", dir = paths$obj_beta)

if (isTRUE(cfg$beta$mrm$enabled)) {
  save_rds(res_species$mrm, filename = "mrm_species.rds", dir = paths$obj_beta)
  save_rds(res_genus$mrm, filename = "mrm_genus.rds", dir = paths$obj_beta)
}

# ---------------------------------------------------------
# Result tables: one list saved as an object (obj_beta) and
# every table saved as CSV (tables_beta)
# ---------------------------------------------------------

result_tables <- list(
  permanova_summary = permanova_results,
  permdisp_summary = permdisp_results,
  mrm_summary = mrm_results,
  sensitivity_summary = sensitivity_summary,
  paper_comparison = paper_comparison,
  pcoa_coordinates_species = res_species$coordinates,
  pcoa_coordinates_genus = res_genus$coordinates,
  prevalence_table = prevalence_table,
  age_summary = age_group_summary,
  depth_summary = depth_group_summary
)

result_tables <- result_tables[!vapply(result_tables, is.null, logical(1))]

save_rds(result_tables, filename = "beta_result_tables.rds", dir = paths$obj_beta)

for (table_name in names(result_tables)) {
  save_csv(
    result_tables[[table_name]],
    filename = paste0("beta_", table_name, ".csv"),
    dir = paths$tables_beta
  )
}

# ---------------------------------------------------------
# Beta-diversity plots (plot_beta); the exploratory plots were
# saved in plot_phy when they were generated
# ---------------------------------------------------------

save_plot(res_species$pcoa_plot, filename = "pcoa_bray_curtis_species.png", dir = paths$plot_beta)
save_plot(res_genus$pcoa_plot, filename = "pcoa_bray_curtis_genus.png", dir = paths$plot_beta)
save_plot(res_species$dispersion_plot, filename = "betadisper_species.png", dir = paths$plot_beta)
save_plot(res_genus$dispersion_plot, filename = "betadisper_genus.png", dir = paths$plot_beta)

if (!is.null(res_species_untreated)) {
  save_plot(
    res_species_untreated$pcoa_plot,
    filename = "pcoa_bray_curtis_species_without_treated_cases.png",
    dir = paths$plot_beta
  )
}

message("[OUTPUT] Results saved successfully.")


# =========================================================
# Save session info
# =========================================================

save_session_info(
  filename = "sessionInfo_shotgun_PRJNA759642_beta_diversity.txt",
  dir = paths$logs,
  label = "Shotgun metagenomics - beta diversity (PRJNA759642)"
)

message("=========================================================")
message("[DONE] Shotgun beta-diversity analysis completed.")
message("=========================================================")
