# =========================================================
# Project      : Shotgun Metagenomics - Microbiome Analysis Pipeline
# Dataset      : PRJNA759642
# Samples      : Human gut microbiome (pediatric ulcerative colitis cohort)
# Script       : Alpha-Diversity Analysis
# Description  :
#   - Species-level alpha diversity from the MetaPhlAn profiles
#     (Shannon, Simpson, observed species)
#   - Group comparison: Wilcoxon rank-sum test with effect sizes
#   - Linear regression of log(alpha diversity) on disease status, age and
#     gender (model of the published study), with model diagnostics
#   - Relationship between sequencing depth and alpha diversity
#   - Sensitivity analyses: depth as covariate, rarefaction of the estimated
#     reads, and cases without treatment
#   - Comparison with the reference values of the published study (optional)
# =========================================================


# =========================================================
# Libraries & Setup
# =========================================================

source(here::here("Setup_Environment", "setup.R"))

set_seed(cfg$seed)

stopifnot(
  !is.null(paths$obj),
  !is.null(paths$obj_alpha),
  !is.null(paths$tables_alpha),
  !is.null(paths$plot_alpha),
  !is.null(paths$logs),
  exists("group_palette")
)


# =========================================================
# Helper functions
# =========================================================

# Samples x taxa community matrix of a phyloseq object
get_community <- function(ps) {
  
  mat <- as(phyloseq::otu_table(ps), "matrix")
  
  if (phyloseq::taxa_are_rows(ps)) {
    mat <- t(mat)
  }
  
  mat
}

# Format a p-value
format_p <- function(p) {
  if (p < 1e-4) "< 0.0001" else formatC(p, format = "f", digits = 4)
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

# Alpha-diversity measures of a samples x taxa matrix
compute_alpha <- function(comm, metrics) {
  
  out <- data.frame(
    Sample = rownames(comm),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
  
  if ("Shannon" %in% metrics) {
    out$Shannon <- unname(vegan::diversity(comm, index = "shannon"))
  }
  
  if ("Simpson" %in% metrics) {
    out$Simpson <- unname(vegan::diversity(comm, index = "simpson"))
  }
  
  if ("Observed" %in% metrics) {
    out$Observed <- unname(rowSums(comm > 0))
  }
  
  out
}

# Wilcoxon rank-sum test between the two groups, with effect sizes:
# Hodges-Lehmann shift (case minus reference) and probability of superiority
compare_groups <- function(value, group) {
  
  reference <- value[group == cfg$ref_level]
  case      <- value[group == cfg$case_level]
  
  test <- suppressWarnings(
    stats::wilcox.test(
      case,
      reference,
      exact = FALSE,
      correct = cfg$alpha$wilcox_correct,
      conf.int = TRUE
    )
  )
  
  data.frame(
    n_reference = length(reference),
    n_case = length(case),
    median_reference = stats::median(reference),
    median_case = stats::median(case),
    W = unname(test$statistic),
    p_value = test$p.value,
    HL_shift = unname(test$estimate),
    HL_ci_low = test$conf.int[1],
    HL_ci_high = test$conf.int[2],
    prob_superiority = unname(test$statistic) / (length(case) * length(reference))
  )
}

# Model formula: [log] metric ~ group + covariates (+ extra terms)
alpha_formula <- function(metric, extra = NULL) {
  
  response <- if (isTRUE(cfg$alpha$log_transform)) paste0("log(", metric, ")") else metric
  
  stats::reformulate(c(cfg$group_col, cfg$covariates, extra), response = response)
}

# Linear model of an alpha-diversity measure (model 2 of the published study)
fit_alpha_lm <- function(df, metric, extra = NULL) {
  
  fml <- alpha_formula(metric, extra)
  
  mm <- stats::model.matrix(
    stats::reformulate(c(cfg$group_col, cfg$covariates, extra)),
    data = df
  )
  
  if (qr(mm)$rank < ncol(mm)) {
    stop("Rank-deficient model for ", metric, ". Check collinearity or confounding.")
  }
  
  stats::lm(fml, data = df)
}

# Coefficients, confidence intervals and multiplicative effects of a model
tidy_lm <- function(fit, metric, scenario) {
  
  coefficients <- summary(fit)$coefficients
  intervals <- stats::confint(fit)
  
  out <- data.frame(
    Metric = metric,
    Scenario = scenario,
    Term = rownames(coefficients),
    Estimate = coefficients[, 1],
    Std_error = coefficients[, 2],
    CI_low = intervals[, 1],
    CI_high = intervals[, 2],
    t_value = coefficients[, 3],
    p_value = coefficients[, 4],
    row.names = NULL
  )
  
  if (isTRUE(cfg$alpha$log_transform)) {
    out$Fold_change <- exp(out$Estimate)
    out$FC_ci_low <- exp(out$CI_low)
    out$FC_ci_high <- exp(out$CI_high)
  }
  
  out
}

# Residual diagnostics of a linear model
diagnose_lm <- function(fit, metric) {
  
  residuals_fit <- stats::residuals(fit)
  
  data.frame(
    Metric = metric,
    n = length(residuals_fit),
    Shapiro_p = stats::shapiro.test(residuals_fit)$p.value,
    Max_cooks_distance = max(stats::cooks.distance(fit)),
    Max_abs_studentized_residual = max(abs(stats::rstudent(fit))),
    R2 = summary(fit)$r.squared,
    Adjusted_R2 = summary(fit)$adj.r.squared
  )
}

# Rarefy the samples with enough reads; samples below the depth keep all their
# reads (as in the published study)
rarefy_keep_low_depth <- function(counts, depth, seed) {
  
  set.seed(seed)
  
  out <- counts
  
  enough <- rowSums(counts) >= depth
  
  if (any(enough)) {
    out[enough, ] <- vegan::rrarefy(counts[enough, , drop = FALSE], sample = depth)
  }
  
  out
}

# Label of a sequencing depth ("100K reads", "1M reads")
depth_label <- function(depth) {
  ifelse(
    depth >= 1e6,
    paste0(format(depth / 1e6, trim = TRUE, drop0trailing = TRUE), "M reads"),
    paste0(format(depth / 1e3, trim = TRUE, drop0trailing = TRUE), "K reads")
  )
}

# Shared theme of the plots
theme_alpha <- function() {
  
  ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
      plot.subtitle = ggplot2::element_text(hjust = 0.5),
      axis.title = ggplot2::element_text(face = "bold"),
      axis.text = ggplot2::element_text(color = "black"),
      strip.text = ggplot2::element_text(face = "bold"),
      legend.position = "none"
    )
}

# Boxplot of an alpha-diversity measure by group
plot_alpha_box <- function(df, metric, test_row) {
  
  ggplot2::ggplot(
    df,
    ggplot2::aes(x = .data[[cfg$group_col]], y = .data[[metric]], fill = .data[[cfg$group_col]])
  ) +
    ggplot2::geom_boxplot(color = "black", width = 0.6, outlier.shape = NA) +
    ggplot2::geom_jitter(width = 0.1, size = 2, alpha = 0.7) +
    ggplot2::scale_fill_manual(values = group_palette) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.15))) +
    ggplot2::annotate(
      "text",
      x = 1.5,
      y = Inf,
      vjust = 1.5,
      size = 4,
      label = paste0("Wilcoxon p = ", format_p(test_row$p_value))
    ) +
    ggplot2::labs(
      title = paste(metric, "by clinical group"),
      x = "Sample type",
      y = metric
    ) +
    theme_alpha()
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

species_comm <- get_community(ps_species)
counts_comm  <- get_community(ps_counts)[rownames(species_comm), colnames(species_comm)]

stopifnot(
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
# class of phyloseq::sample_data, which model functions reject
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

required_variables <- c(cfg$group_col, cfg$covariates, "LibrarySize")

missing_variables <- setdiff(required_variables, colnames(meta))

if (length(missing_variables) > 0) {
  stop("Missing metadata variables: ", paste(missing_variables, collapse = ", "))
}

# Convert variables through character, never through the internal codes of a factor
meta[[cfg$group_col]] <- factor(
  as.character(meta[[cfg$group_col]]),
  levels = c(cfg$ref_level, cfg$case_level)
)

if ("Age" %in% cfg$covariates) {
  meta$Age <- suppressWarnings(as.numeric(as.character(meta$Age)))
}

if ("Gender" %in% cfg$covariates) {
  meta$Gender <- factor(as.character(meta$Gender))
}

meta$LibrarySize <- as.numeric(meta$LibrarySize)

if (anyNA(meta[, required_variables]) ||
    any(!is.finite(as.matrix(meta[, intersect("Age", colnames(meta)), drop = FALSE])))) {
  stop("Missing or invalid values detected in required metadata.")
}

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

# ---------------------------------------------------------
# Sample independence
# ---------------------------------------------------------

# The tests assume independent observational units
if (cfg$subject_col %in% colnames(meta)) {
  
  subject_ids <- as.character(meta[[cfg$subject_col]])
  
  if (anyNA(subject_ids) || any(!nzchar(subject_ids)) || anyDuplicated(subject_ids)) {
    stop(
      "Missing or repeated subject identifiers in '", cfg$subject_col,
      "'. Repeated measures require a different analysis design."
    )
  }
  
  message("[QC] One sample per subject confirmed using: ", cfg$subject_col)
  
} else {
  
  warning(
    "No subject identifier '", cfg$subject_col, "' found in the metadata. ",
    "Verify that each sample is an independent subject."
  )
}

# ---------------------------------------------------------
# Treated cases (optional module)
# ---------------------------------------------------------

is_ref  <- meta[[cfg$group_col]] == cfg$ref_level
is_case <- meta[[cfg$group_col]] == cfg$case_level

if (length(cfg$treatment_cols) > 0) {
  
  treatment_flags <- parse_treatment_flags(meta)
  
  meta$Case_treated <- is_case & rowSums(treatment_flags) > 0
  
  message(
    "[QC] ", cfg$case_level, " cases under treatment: ", sum(meta$Case_treated),
    "; without treatment: ", sum(is_case & !meta$Case_treated)
  )
  
} else {
  
  message("[SKIP] No treatment variables configured: the analysis without treated cases is not performed.")
  
  meta$Case_treated <- FALSE
}


# =========================================================
# Alpha diversity
# =========================================================

message("[ANALYSIS] Calculating species-level alpha diversity (", paste(cfg$alpha$metrics, collapse = ", "), ")...")

alpha_values <- compute_alpha(species_comm, cfg$alpha$metrics)

stopifnot(
  identical(alpha_values$Sample, rownames(meta)),
  all(is.finite(as.matrix(alpha_values[, cfg$alpha$metrics, drop = FALSE]))),
  all(alpha_values[, cfg$alpha$metrics, drop = FALSE] > 0)
)

# The observed species must agree with the QC of the import script
if ("Observed" %in% cfg$alpha$metrics && "n_species" %in% colnames(meta)) {
  stopifnot(all(alpha_values$Observed == meta$n_species))
}

alpha_df <- cbind(
  alpha_values,
  meta[, c(cfg$group_col, cfg$covariates, "LibrarySize", "Case_treated"), drop = FALSE]
)

rownames(alpha_df) <- alpha_df$Sample

for (metric in cfg$alpha$metrics) {
  message(
    "[QC] ", metric, " - minimum: ", signif(min(alpha_df[[metric]]), 4),
    "; median: ", signif(stats::median(alpha_df[[metric]]), 4),
    "; maximum: ", signif(max(alpha_df[[metric]]), 4)
  )
}

message("[CHECK] Alpha diversity calculated for ", nrow(alpha_df), " samples.")


# =========================================================
# Group comparison (Wilcoxon rank-sum test)
# =========================================================

message("[ANALYSIS] Comparing alpha diversity between ", cfg$ref_level, " and ", cfg$case_level, "...")

group_tests <- dplyr::bind_rows(lapply(
  cfg$alpha$metrics,
  function(metric) {
    cbind(
      Metric = metric,
      compare_groups(alpha_df[[metric]], alpha_df[[cfg$group_col]])
    )
  }
))

group_tests$p_adjusted <- stats::p.adjust(group_tests$p_value, method = cfg$alpha$p_adjust)

message("[STAT] Group comparisons (p-values adjusted across metrics: ", cfg$alpha$p_adjust, "):")
print(group_tests)

# ---------------------------------------------------------
# Plots
# ---------------------------------------------------------

message("[ANALYSIS] Generating alpha-diversity plots...")

primary <- cfg$alpha$primary

p_distribution <- ggplot2::ggplot(
  alpha_df,
  ggplot2::aes(x = .data[[primary]])
) +
  ggplot2::geom_histogram(bins = 20, fill = "#7A8FA6", color = "black") +
  ggplot2::labs(
    title = paste("Distribution of", primary, "diversity"),
    x = paste(primary, "index"),
    y = "Number of samples"
  ) +
  theme_alpha()

save_plot(
  p_distribution,
  filename = paste0(tolower(primary), "_diversity_distribution.png"),
  dir = paths$plot_alpha
)

box_plots <- list()

for (metric in cfg$alpha$metrics) {
  
  box_plots[[metric]] <- plot_alpha_box(
    alpha_df,
    metric,
    group_tests[group_tests$Metric == metric, ]
  )
  
  print(box_plots[[metric]])
  
  save_plot(
    box_plots[[metric]],
    filename = paste0(tolower(metric), "_diversity_by_sample_type.png"),
    dir = paths$plot_alpha
  )
}


# =========================================================
# Linear regression (model 2 of the published study)
# =========================================================

message(
  "[ANALYSIS] Fitting linear models: ",
  if (isTRUE(cfg$alpha$log_transform)) "log(metric)" else "metric",
  " ~ ", paste(c(cfg$group_col, cfg$covariates), collapse = " + "), "..."
)

alpha_models <- lapply(
  stats::setNames(cfg$alpha$metrics, cfg$alpha$metrics),
  function(metric) fit_alpha_lm(alpha_df, metric)
)

lm_coefficients <- dplyr::bind_rows(lapply(
  cfg$alpha$metrics,
  function(metric) tidy_lm(alpha_models[[metric]], metric, "All samples")
))

group_term <- paste0(cfg$group_col, cfg$case_level)

stopifnot(group_term %in% lm_coefficients$Term)

message("[STAT] Primary model (", primary, "):")
print(summary(alpha_models[[primary]]))
print(round(stats::confint(alpha_models[[primary]]), 3))

if (isTRUE(cfg$alpha$log_transform)) {
  message(
    "[STAT] ", cfg$case_level, " vs ", cfg$ref_level, ", ", primary,
    " fold change: ",
    round(exp(stats::coef(alpha_models[[primary]])[group_term]), 3)
  )
}

# ---------------------------------------------------------
# Model diagnostics
# ---------------------------------------------------------

model_diagnostics <- dplyr::bind_rows(lapply(
  cfg$alpha$metrics,
  function(metric) diagnose_lm(alpha_models[[metric]], metric)
))

message("[QC] Residual diagnostics of the linear models:")
print(model_diagnostics)

if (any(model_diagnostics$Shapiro_p < 0.05)) {
  message("[QC] Residuals depart from normality for at least one metric: rely on the Wilcoxon test as well.")
}

grDevices::png(
  file.path(paths$plot_alpha, paste0(tolower(primary), "_model_diagnostics.png")),
  width = 2000, height = 1000, res = 200
)

graphics::par(mfrow = c(1, 2))

graphics::plot(
  stats::fitted(alpha_models[[primary]]),
  stats::residuals(alpha_models[[primary]]),
  xlab = "Fitted values", ylab = "Residuals",
  main = "Residuals vs fitted", pch = 19
)

graphics::abline(h = 0, lty = 2)

stats::qqnorm(stats::residuals(alpha_models[[primary]]), main = "Normal Q-Q plot", pch = 19)

stats::qqline(stats::residuals(alpha_models[[primary]]))

grDevices::dev.off()


# =========================================================
# Sequencing depth and alpha diversity
# =========================================================

message("[ANALYSIS] Assessing the association between sequencing depth and alpha diversity...")

depth_correlation <- dplyr::bind_rows(lapply(
  cfg$alpha$metrics,
  function(metric) {
    
    subsets <- c(
      list("All samples" = rep(TRUE, nrow(alpha_df))),
      stats::setNames(list(is_ref, is_case), c(cfg$ref_level, cfg$case_level))
    )
    
    dplyr::bind_rows(lapply(
      names(subsets),
      function(subset_name) {
        
        keep <- subsets[[subset_name]]
        
        test <- stats::cor.test(
          alpha_df$LibrarySize[keep],
          alpha_df[[metric]][keep],
          method = "spearman",
          exact = FALSE
        )
        
        data.frame(
          Metric = metric,
          Subset = subset_name,
          n = sum(keep),
          Spearman_rho = unname(test$estimate),
          p_value = test$p.value
        )
      }
    ))
  }
))

message("[STAT] Spearman correlation between library size and alpha diversity:")
print(depth_correlation)

depth_long <- dplyr::bind_rows(lapply(
  cfg$alpha$metrics,
  function(metric) {
    data.frame(
      Sample = alpha_df$Sample,
      Metric = metric,
      Value = alpha_df[[metric]],
      LibrarySize = alpha_df$LibrarySize,
      Group = alpha_df[[cfg$group_col]]
    )
  }
))

p_depth <- ggplot2::ggplot(
  depth_long,
  ggplot2::aes(x = LibrarySize, y = Value, color = Group)
) +
  ggplot2::geom_point(size = 2, alpha = 0.75) +
  ggplot2::geom_smooth(method = "lm", se = FALSE, linewidth = 0.6, formula = y ~ x) +
  ggplot2::scale_x_log10() +
  ggplot2::scale_color_manual(values = group_palette) +
  ggplot2::facet_wrap(~ Metric, scales = "free_y") +
  ggplot2::labs(
    title = "Alpha diversity and sequencing depth",
    x = "Library size (estimated reads, log10)",
    y = "Alpha diversity",
    color = "Sample type"
  ) +
  theme_alpha() +
  ggplot2::theme(legend.position = "bottom")

print(p_depth)

save_plot(
  p_depth,
  filename = "alpha_diversity_vs_sequencing_depth.png",
  dir = paths$plot_alpha,
  width = 12,
  height = 5
)


# =========================================================
# Sensitivity analyses
# =========================================================

message("[SENSITIVITY] Sensitivity analyses of the group effect on ", primary, "...")

sensitivity_rows <- list()
sensitivity_models <- list()

add_scenario <- function(scenario, df, extra = NULL, wilcoxon = TRUE) {
  
  fit <- fit_alpha_lm(df, primary, extra)
  
  tidy <- tidy_lm(fit, primary, scenario)
  
  row <- tidy[tidy$Term == group_term, ]
  
  test <- if (wilcoxon) compare_groups(df[[primary]], df[[cfg$group_col]]) else NULL
  
  sensitivity_rows[[scenario]] <<- data.frame(
    Scenario = scenario,
    N = nrow(df),
    Estimate = row$Estimate,
    CI_low = row$CI_low,
    CI_high = row$CI_high,
    p_value_lm = row$p_value,
    p_value_wilcoxon = if (is.null(test)) NA_real_ else test$p_value
  )
  
  sensitivity_models[[scenario]] <<- fit
  
  invisible(tidy)
}

add_scenario("All samples", alpha_df)

# ---------------------------------------------------------
# Sequencing depth as a covariate
# ---------------------------------------------------------

depth_lm_coefficients <- NULL

if (isTRUE(cfg$sensitivity$depth_covariate)) {
  
  message("[SENSITIVITY] Refitting the model with log10(library size) as a covariate...")
  
  alpha_df$log10_LibrarySize <- log10(alpha_df$LibrarySize)
  
  depth_lm_coefficients <- dplyr::bind_rows(lapply(
    cfg$alpha$metrics,
    function(metric) {
      tidy_lm(
        fit_alpha_lm(alpha_df, metric, extra = "log10_LibrarySize"),
        metric,
        "Adjusted for log10(library size)"
      )
    }
  ))
  
  add_scenario(
    "Adjusted for log10(library size)",
    alpha_df,
    extra = "log10_LibrarySize",
    wilcoxon = FALSE
  )
  
  print(depth_lm_coefficients[depth_lm_coefficients$Metric == primary, ])
}

# ---------------------------------------------------------
# Cases without treatment (as in the published study)
# ---------------------------------------------------------

if (isTRUE(cfg$sensitivity$exclude_treated_cases) && any(alpha_df$Case_treated)) {
  
  message("[SENSITIVITY] Excluding treated ", cfg$case_level, " cases...")
  
  untreated_df <- alpha_df[!alpha_df$Case_treated, , drop = FALSE]
  
  add_scenario(paste("Without treated", cfg$case_level), untreated_df)
}

# ---------------------------------------------------------
# Rarefaction of the estimated reads
# ---------------------------------------------------------

rarefaction_results <- NULL
rarefaction_tests <- NULL

levels_rarefaction <- cfg$alpha$rarefaction$levels

# A level that no sample reaches would not rarefy anything
if (isTRUE(cfg$alpha$rarefaction$enabled)) {
  
  reachable <- vapply(
    levels_rarefaction,
    function(depth) any(rowSums(counts_comm) >= depth),
    logical(1)
  )
  
  if (any(!reachable)) {
    message(
      "[SKIP] Rarefaction levels not reached by any sample: ",
      paste(format(levels_rarefaction[!reachable], big.mark = ",", scientific = FALSE), collapse = ", ")
    )
  }
  
  levels_rarefaction <- levels_rarefaction[reachable]
}

if (isTRUE(cfg$alpha$rarefaction$enabled) && length(levels_rarefaction) > 0) {
  
  n_iterations <- cfg$alpha$rarefaction$n_iterations
  
  message(
    "[QC] Library size (estimated reads) - minimum: ",
    format(min(rowSums(counts_comm)), big.mark = ","),
    "; median: ", format(stats::median(rowSums(counts_comm)), big.mark = ","),
    "; maximum: ", format(max(rowSums(counts_comm)), big.mark = ",")
  )
  
  for (depth in levels_rarefaction) {
    message(
      "[QC] Depth ", format(depth, big.mark = ",", scientific = FALSE), ": ",
      sum(rowSums(counts_comm) < depth), " of ", nrow(counts_comm),
      " samples below the level (retained with all reads)"
    )
  }
  
  message(
    "[ANALYSIS] ", primary, " on ", n_iterations,
    " rarefactions of the estimated reads per sequencing depth ",
    "(several minutes: the cost grows with the depth)..."
  )
  
  # Estimated reads have no singletons by construction: the vegan warning about
  # the absence of counts equal to 1 is expected and is muffled here
  rarefaction_results <- dplyr::bind_rows(lapply(
    levels_rarefaction,
    function(depth) {
      
      repetitions <- withCallingHandlers(
        vapply(
          seq_len(n_iterations),
          function(i) {
            vegan::diversity(
              rarefy_keep_low_depth(counts_comm, depth, seed = cfg$seed + i),
              index = tolower(primary)
            )
          },
          numeric(nrow(counts_comm))
        ),
        warning = function(w) {
          if (grepl("most observed count data have counts 1|function should be used for observed counts", conditionMessage(w))) {
            invokeRestart("muffleWarning")
          }
        }
      )
      
      data.frame(
        Sample = rownames(counts_comm),
        Value = rowMeans(repetitions),
        Value_SD = apply(repetitions, 1, stats::sd),
        Depth = depth,
        stringsAsFactors = FALSE
      )
    }
  ))
  
  if (isTRUE(cfg$alpha$rarefaction$drop_low_depth)) {
    keep <- rowSums(counts_comm)[rarefaction_results$Sample] >= rarefaction_results$Depth
    rarefaction_results <- rarefaction_results[keep, , drop = FALSE]
  }
  
  rarefaction_results <- cbind(
    rarefaction_results,
    meta[rarefaction_results$Sample, c(cfg$group_col, cfg$covariates), drop = FALSE]
  )
  
  rownames(rarefaction_results) <- NULL
  
  rarefaction_results$DepthLabel <- factor(
    depth_label(rarefaction_results$Depth),
    levels = depth_label(levels_rarefaction)
  )
  
  # Group comparison at every depth (the rarefied mean is the alpha value)
  rarefaction_tests <- dplyr::bind_rows(lapply(
    levels_rarefaction,
    function(depth) {
      
      df <- rarefaction_results[rarefaction_results$Depth == depth, ]
      
      test <- compare_groups(df$Value, df[[cfg$group_col]])
      
      cbind(
        Depth = depth,
        test,
        N_below_depth = sum(rowSums(counts_comm) < depth)
      )
    }
  ))
  
  message("[STAT] Wilcoxon test at each rarefaction depth:")
  print(rarefaction_tests[, c("Depth", "n_reference", "n_case", "p_value", "N_below_depth")])
  
  rarefaction_labels <- rarefaction_tests
  
  rarefaction_labels$DepthLabel <- factor(
    depth_label(rarefaction_labels$Depth),
    levels = depth_label(levels_rarefaction)
  )
  
  rarefaction_labels$label <- paste0(
    "Wilcoxon p = ",
    formatC(rarefaction_labels$p_value, digits = 3, format = "g")
  )
  
  p_rarefaction <- ggplot2::ggplot(
    rarefaction_results,
    ggplot2::aes(x = .data[[cfg$group_col]], y = Value, fill = .data[[cfg$group_col]])
  ) +
    ggplot2::geom_boxplot(color = "black", width = 0.6, outlier.shape = NA) +
    ggplot2::geom_jitter(width = 0.1, size = 1.5, alpha = 0.7) +
    ggplot2::geom_text(
      data = rarefaction_labels,
      ggplot2::aes(
        x = 1.5,
        y = Inf,
        label = .data[["label"]]
      ),
      inherit.aes = FALSE,
      vjust = 1.5,
      size = 3.5
    ) +
    ggplot2::facet_wrap(~ DepthLabel, nrow = 2) +
    ggplot2::scale_fill_manual(values = group_palette) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.15))) +
    ggplot2::labs(
      title = paste(primary, "diversity across sequencing depths"),
      subtitle = paste0("Mean over ", n_iterations, " rarefactions of the estimated reads per depth"),
      x = "Sample type",
      y = paste(primary, "index")
    ) +
    theme_alpha()
  
  print(p_rarefaction)
  
  save_plot(
    p_rarefaction,
    filename = paste0(tolower(primary), "_rarefaction_sensitivity.png"),
    dir = paths$plot_alpha,
    width = 12,
    height = 8
  )
  
  # The same linear model on the rarefied values, one scenario per depth
  for (depth in levels_rarefaction) {
    
    df <- rarefaction_results[rarefaction_results$Depth == depth, ]
    
    df[[primary]] <- df$Value
    
    add_scenario(paste("Rarefied to", depth_label(depth)), df)
  }
}

sensitivity_summary <- dplyr::bind_rows(sensitivity_rows)

rownames(sensitivity_summary) <- NULL

message("[RESULTS] Sensitivity of the group effect (", primary, ", log scale):")
print(sensitivity_summary)

# ---------------------------------------------------------
# Forest plot of the group effect across scenarios
# ---------------------------------------------------------

sensitivity_summary$Scenario <- factor(
  sensitivity_summary$Scenario,
  levels = rev(sensitivity_summary$Scenario)
)

p_forest <- ggplot2::ggplot(
  sensitivity_summary,
  ggplot2::aes(y = Scenario, x = Estimate, xmin = CI_low, xmax = CI_high)
) +
  ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  ggplot2::geom_pointrange(color = "black") +
  ggplot2::labs(
    title = paste("Effect of", cfg$case_level, "on", primary, "diversity"),
    subtitle = "Linear-model coefficient with 95% confidence interval",
    x = if (isTRUE(cfg$alpha$log_transform)) "Coefficient (log scale)" else "Coefficient",
    y = NULL
  ) +
  theme_alpha()

print(p_forest)

save_plot(
  p_forest,
  filename = paste0(tolower(primary), "_sensitivity_forest.png"),
  dir = paths$plot_alpha,
  width = 9,
  height = 5
)

sensitivity_summary$Scenario <- as.character(sensitivity_summary$Scenario)


# =========================================================
# Comparison with the published study (optional module)
# =========================================================

paper_comparison <- NULL

if (!is.null(cfg$paper) && primary == "Shannon") {
  
  main_group_row <- lm_coefficients[
    lm_coefficients$Metric == primary & lm_coefficients$Term == group_term,
  ]
  
  paper_comparison <- data.frame(
    Metric = c(
      "Wilcoxon p-value, Shannon (species level)",
      "Linear-model coefficient of the group, log(Shannon)"
    ),
    This_analysis = c(
      group_tests$p_value[group_tests$Metric == primary],
      main_group_row$Estimate
    ),
    Paper = c(cfg$paper$shannon_wilcox_p, cfg$paper$shannon_lm_coef)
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
  nrow(alpha_df) == cfg$n_samples,
  all(is.finite(lm_coefficients$Estimate)),
  all(is.finite(group_tests$p_value)),
  all(group_tests$p_value >= 0 & group_tests$p_value <= 1),
  all(is.finite(sensitivity_summary$Estimate))
)

message("[QC] Final diagnostics completed.")


# =========================================================
# Save analysis objects
# =========================================================

message("[OUTPUT] Saving results...")

# ---------------------------------------------------------
# R objects (obj_alpha)
# ---------------------------------------------------------

save_rds(alpha_df, filename = "alpha_diversity_species.rds", dir = paths$obj_alpha)
save_rds(alpha_models, filename = "alpha_linear_models.rds", dir = paths$obj_alpha)
save_rds(sensitivity_models, filename = "alpha_sensitivity_models.rds", dir = paths$obj_alpha)

if (!is.null(rarefaction_results)) {
  save_rds(rarefaction_results, filename = "alpha_rarefaction_results.rds", dir = paths$obj_alpha)
}

# ---------------------------------------------------------
# Result tables: one list saved as an object (obj_alpha) and
# every table saved as CSV (tables_alpha)
# ---------------------------------------------------------

result_tables <- list(
  values = alpha_df,
  group_tests = group_tests,
  lm_coefficients = lm_coefficients,
  lm_depth_coefficients = depth_lm_coefficients,
  model_diagnostics = model_diagnostics,
  depth_correlation = depth_correlation,
  rarefaction_tests = rarefaction_tests,
  sensitivity_summary = sensitivity_summary,
  paper_comparison = paper_comparison
)

result_tables <- result_tables[!vapply(result_tables, is.null, logical(1))]

save_rds(result_tables, filename = "alpha_result_tables.rds", dir = paths$obj_alpha)

for (table_name in names(result_tables)) {
  save_csv(
    result_tables[[table_name]],
    filename = paste0("alpha_", table_name, ".csv"),
    dir = paths$tables_alpha
  )
}

message("[OUTPUT] Results saved successfully.")


# =========================================================
# Save session info
# =========================================================

save_session_info(
  filename = "sessionInfo_shotgun_PRJNA759642_alpha_diversity.txt",
  dir = paths$logs,
  label = "Shotgun metagenomics - alpha diversity (PRJNA759642)"
)

message("=========================================================")
message("[DONE] Shotgun alpha-diversity analysis completed.")
message("=========================================================")
