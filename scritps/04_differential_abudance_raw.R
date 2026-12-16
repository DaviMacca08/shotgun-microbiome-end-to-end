# =========================================================
# Project      : Shotgun Metagenomics - Microbiome Analysis Pipeline
# Dataset      : PRJNA759642
# Samples      : Pediatric ulcerative colitis cohort
# Script       : Differential Abundance Analysis
#
# Description  :
#   - Species-level differential abundance analysis
#   - Low-prevalence and low-variance filtering
#   - TMM normalization
#   - edgeR exact test (primary analysis, as in the paper)
#   - Taxonomic annotation
#   - MDS, BCV, mean-variance, volcano and heatmap plots
#   - Reproducible output and session information
# =========================================================


# =========================================================
# Libraries & Setup
# =========================================================

source(here::here("Setup_Environment", "setup.R"))

set_seed(cfg$seed)


# =========================================================
# Configuration
# =========================================================

da_cfg <- list(
  zero_fraction_max = 0.90,
  variance_multiplier = 0.50,
  fdr_threshold = 0.25,
  n_labels = 10,
  n_heatmap = 30
)

group_colors <- c(
  "Healthy" = "#0072B2",
  "UC" = "#D55E00"
)


# =========================================================
# Helper functions
# =========================================================

# Extract samples x taxa matrix from phyloseq
get_community <- function(ps) {
  
  mat <- as(phyloseq::otu_table(ps), "matrix")
  
  if (phyloseq::taxa_are_rows(ps)) {
    mat <- t(mat)
  }
  
  mat
}


# Add taxonomy to differential abundance results
add_taxonomy <- function(results, ps) {
  
  tax_df <- as.data.frame(
    phyloseq::tax_table(ps),
    stringsAsFactors = FALSE
  )
  
  tax_df$FeatureID <- rownames(tax_df)
  
  tax_df <- tax_df[
    match(results$FeatureID, tax_df$FeatureID),
    ,
    drop = FALSE
  ]
  
  rownames(tax_df) <- NULL
  
  results <- cbind(
    results,
    tax_df[, setdiff(colnames(tax_df), "FeatureID"), drop = FALSE]
  )
  
  results
}


# Generate readable species labels
make_species_label <- function(results) {
  
  if ("Species" %in% colnames(results)) {
    
    label <- as.character(results$Species)
    
  } else {
    
    label <- results$FeatureID
  }
  
  invalid <- is.na(label) | !nzchar(label)
  
  label[invalid] <- results$FeatureID[invalid]
  
  make.unique(label)
}


# Extract and format edgeR results
extract_edgeR_results <- function(test, feature_ids, ps) {
  
  results <- edgeR::topTags(
    test,
    n = Inf,
    sort.by = "PValue"
  )$table
  
  results$FeatureID <- rownames(results)
  
  results <- add_taxonomy(results, ps)
  
  results$Significant <- results$FDR < da_cfg$fdr_threshold
  
  results$Category <- "Not significant"
  
  results$Category[
    results$Significant & results$logFC > 0
  ] <- "Enriched in UC"
  
  results$Category[
    results$Significant & results$logFC < 0
  ] <- "Depleted in UC"
  
  results$SpeciesLabel <- make_species_label(results)
  
  results <- results[
    order(results$FDR),
    ,
    drop = FALSE
  ]
  
  rownames(results) <- NULL
  
  results
}


# =========================================================
# Load phyloseq objects
# =========================================================

message("[LOAD] Loading shotgun species-level phyloseq objects...")

ps_counts <- readRDS(file.path(paths$obj, "phyloseq_shotgun_species_counts.rds"))

ps_relab <- readRDS(file.path(paths$obj, "phyloseq_shotgun_species_relab.rds"))

stopifnot(
  inherits(ps_counts, "phyloseq"),
  inherits(ps_relab, "phyloseq"),
  phyloseq::nsamples(ps_counts) == cfg$n_samples,
  setequal(
    phyloseq::sample_names(ps_counts),
    phyloseq::sample_names(ps_relab)
  ),
  setequal(
    phyloseq::taxa_names(ps_counts),
    phyloseq::taxa_names(ps_relab)
  )
)

message(
  "[QC] Loaded objects: ",
  phyloseq::nsamples(ps_counts), " samples x ",
  phyloseq::ntaxa(ps_counts), " species."
)


# =========================================================
# Prepare count matrix
# =========================================================

message("[ANALYSIS] Preparing species-level count matrix...")

counts_samples <- get_community(ps_counts)

counts <- t(counts_samples)

# Reorder relative abundance matrix to match count matrix
relab <- get_community(ps_relab)

relab <- relab[
  colnames(counts),
  rownames(counts),
  drop = FALSE
]

stopifnot(
  identical(colnames(counts), rownames(relab)),
  identical(rownames(counts), colnames(relab)),
  all(is.finite(counts)),
  all(counts >= 0),
  all(counts == round(counts)),
  all(rowSums(counts) > 0),
  all(is.finite(relab)),
  all(relab >= 0)
)

message(
  "[QC] Count matrix dimensions: ",
  nrow(counts), " species x ",
  ncol(counts), " samples."
)

message("[QC] Count values are non-negative integers.")


# =========================================================
# Prepare and validate metadata
# =========================================================

message("[LOAD] Preparing sample metadata...")

meta <- data.frame(
  phyloseq::sample_data(ps_counts),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

meta <- meta[colnames(counts), , drop = FALSE]

stopifnot(
  identical(rownames(meta), colnames(counts)),
  !anyDuplicated(rownames(meta))
)

required_variables <- c(
  cfg$group_col,
  "Age",
  "Gender"
)

missing_variables <- setdiff(
  required_variables,
  colnames(meta)
)

if (length(missing_variables) > 0) {
  stop(
    "Missing metadata variables: ",
    paste(missing_variables, collapse = ", ")
  )
}

# Clinical group
group <- factor(
  as.character(meta[[cfg$group_col]]),
  levels = c(cfg$ref_level, cfg$case_level)
)

stopifnot(!anyNA(group))

# Covariates
meta$Age <- suppressWarnings(
  as.numeric(as.character(meta$Age))
)

meta$Gender <- factor(
  as.character(meta$Gender)
)

if (anyNA(meta$Age) || any(!is.finite(meta$Age))) {
  stop("Missing or invalid Age values.")
}

if (anyNA(meta$Gender)) {
  stop("Missing Gender values.")
}

meta[[cfg$group_col]] <- group

message("[QC] Clinical group distribution:")
print(table(group))

message("[QC] Gender distribution:")
print(table(meta$Gender, group))

message("[QC] Age distribution:")

age_summary <- meta |>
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

print(age_summary)


# =========================================================
# Filter low-information species
# =========================================================

message("[ANALYSIS] Filtering low-information species...")

# ---------------------------------------------------------
# Filter 1: remove species with >= 90% zero counts
# ---------------------------------------------------------

zero_fraction <- rowMeans(counts == 0)

keep_zero <- zero_fraction < da_cfg$zero_fraction_max

message(
  "[QC] Species retained after zero-count filtering: ",
  sum(keep_zero), " / ", length(keep_zero)
)

# ---------------------------------------------------------
# Filter 2: remove species with very low variance
# ---------------------------------------------------------

feature_variance <- apply(
  counts,
  1,
  stats::var
)

variance_threshold <- da_cfg$variance_multiplier * stats::median(feature_variance)

keep_variance <- feature_variance >= variance_threshold

keep_combined <- keep_zero & keep_variance

message(
  "[QC] Species retained after variance filtering: ",
  sum(keep_combined), " / ", length(keep_combined),
  " (variance threshold = ",
  signif(variance_threshold, 4), ")"
)

counts_filtered <- counts[
  keep_combined,
  ,
  drop = FALSE
]

if (nrow(counts_filtered) == 0) {
  stop("No species retained after filtering.")
}

message(
  "[QC] Final count matrix: ",
  nrow(counts_filtered), " species x ",
  ncol(counts_filtered), " samples."
)


# =========================================================
# Create edgeR DGEList
# =========================================================

message("[ANALYSIS] Creating edgeR DGEList...")

dge <- edgeR::DGEList(
  counts = counts_filtered,
  group = group
)

stopifnot(
  identical(colnames(dge$counts), rownames(meta)),
  all(dge$samples$lib.size > 0)
)

message("[QC] Library sizes:")
print(summary(dge$samples$lib.size))


# =========================================================
# Quality control before normalization
# =========================================================

message("[QC] Generating pre-normalization diagnostics...")

# Library sizes
open_png(filename = "library_size_before_TMM.png", dir = paths$plot_diff_abu,
  width = 1800, height = 1000)

barplot(
  dge$samples$lib.size / 1e6,
  names.arg = colnames(dge),
  las = 2,
  cex.names = 0.7,
  ylab = "Library size (millions)",
  main = "Species-level library sizes before TMM"
)

close_png()


# Log-CPM before normalization
open_png(filename = "logCPM_before_TMM.png", dir = paths$plot_diff_abu,
  width = 1800, height = 1000
)

boxplot(
  edgeR::cpm(dge, log = TRUE, prior.count = 1),
  las = 2,
  xaxt = "n",
  main = "Log2 CPM before TMM normalization",
  ylab = "log2(CPM)"
)

axis(
  1,
  at = seq_along(colnames(dge)),
  labels = colnames(dge),
  las = 2,
  cex.axis = 0.7
)

close_png()


# =========================================================
# TMM normalization
# =========================================================

message("[ANALYSIS] Calculating TMM normalization factors...")

dge <- edgeR::calcNormFactors(
  dge,
  method = "TMM"
)

stopifnot(
  all(is.finite(dge$samples$norm.factors)),
  all(dge$samples$norm.factors > 0)
)

message("[QC] TMM normalization factors:")
print(dge$samples[, c("lib.size", "norm.factors")])


# Log-CPM after normalization
logCPM <- edgeR::cpm(
  dge,
  log = TRUE,
  prior.count = 1
)

open_png(filename = "logCPM_after_TMM.png", dir = paths$plot_diff_abu,
  width = 1800, height = 1000)

boxplot(
  logCPM,
  las = 2,
  xaxt = "n",
  main = "Log2 CPM after TMM normalization",
  ylab = "log2(CPM)"
)

axis(
  1,
  at = seq_along(colnames(dge)),
  labels = colnames(dge),
  las = 2,
  cex.axis = 0.7
)

close_png()


# =========================================================
# Exploratory data analysis
# =========================================================

message("[ANALYSIS] Generating exploratory plots...")

# ---------------------------------------------------------
# MDS
# ---------------------------------------------------------

open_png(filename = "MDS_plot_TMM.png", dir = paths$plot_diff_abu, width = 1800, height = 1200)

plotMDS(
  dge,
  col = group_colors[as.character(group)],
  pch = 16,
  main = "MDS plot after TMM normalization"
)

legend(
  "topright",
  legend = names(group_colors),
  col = group_colors,
  pch = 16,
  bty = "n"
)

close_png()


# ---------------------------------------------------------
# Sample distance heatmap
# ---------------------------------------------------------

sample_distance <- stats::dist(t(logCPM))


open_png(filename = "sample_distance_heatmap.png", dir = paths$plot_diff_abu,
         width = 1800, height = 1000)

pheatmap::pheatmap(
  as.matrix(sample_distance),
  filename = file.path(paths$plot_diff_abu,"sample_distance_heatmap.png"),
  main = "Sample-to-sample distances",
  annotation_col = data.frame(
    SampleType = group,
    row.names = colnames(logCPM)
  ),
  annotation_row = data.frame(
    SampleType = group,
    row.names = colnames(logCPM)
  ),
  width = 12,
  height = 10
)

close_png()


# =========================================================
# Estimate negative binomial dispersion
# =========================================================

message("[ANALYSIS] Estimating negative binomial dispersion...")

design <- stats::model.matrix(
  ~ group
)

dge <- edgeR::estimateDisp(
  dge,
  design
)

message(
  "[QC] Common dispersion estimate: ",
  signif(dge$common.dispersion, 4)
)

open_png(filename = "BCV_and_meanVariance.png", dir = paths$plot_diff_abu,
  width = 1800, height = 900)

par(mfrow = c(1, 2))

edgeR::plotBCV(dge)
edgeR::plotMeanVar(dge)

par(mfrow = c(1, 1))

close_png()


# =========================================================
# Primary differential abundance analysis
# edgeR exact test (as in the published paper)
# =========================================================

message("[ANALYSIS] Performing edgeR exact test: UC vs Healthy...")

exact_test <- edgeR::exactTest(
  dge,
  pair = c(cfg$ref_level, cfg$case_level)
)

message("[QC] Exact test completed.")


# =========================================================
# Extract primary results
# =========================================================

message("[ANALYSIS] Extracting species-level results...")

da_results <- extract_edgeR_results(
  exact_test,
  rownames(counts_filtered),
  ps_counts
)

message(
  "[STAT] Species with BH-FDR < ",
  da_cfg$fdr_threshold,
  ": ",
  sum(da_results$Significant)
)

message("[STAT] Enriched in UC:")
print(sum(da_results$Category == "Enriched in UC"))

message("[STAT] Depleted in UC:")
print(sum(da_results$Category == "Depleted in UC"))


# =========================================================
# MD plot
# =========================================================

open_png(filename = "MD_plot_exactTest.png", dir = paths$plot_diff_abu,
  width = 1200, height = 900)

plotMD(
  exact_test,
  main = "MD plot - edgeR exact test"
)

abline(h = c(-1, 1), col = "blue", lty = 2)

close_png()


# =========================================================
# Volcano plot
# =========================================================

message("[ANALYSIS] Generating volcano plot...")

da_results$negLog10FDR <- -log10(
  pmax(da_results$FDR, .Machine$double.xmin)
)

label_idx <- which(da_results$Significant)

label_idx <- head(
  label_idx,
  da_cfg$n_labels
)

da_results$Label <- NA_character_

da_results$Label[label_idx] <-
  da_results$SpeciesLabel[label_idx]

volcano_plot <- ggplot2::ggplot(
  da_results,
  ggplot2::aes(
    x = logFC,
    y = negLog10FDR,
    color = Category
  )
) +
  ggplot2::geom_point(
    alpha = 0.75,
    size = 2
  ) +
  ggplot2::geom_text(
    ggplot2::aes(label = Label),
    color = "black",
    size = 3,
    vjust = -0.7,
    check_overlap = TRUE,
    na.rm = TRUE,
    show.legend = FALSE
  ) +
  ggplot2::geom_hline(
    yintercept = -log10(da_cfg$fdr_threshold),
    linetype = "dashed"
  ) +
  ggplot2::scale_color_manual(
    values = c(
      "Enriched in UC" = "#D55E00",
      "Depleted in UC" = "#0072B2",
      "Not significant" = "grey70"
    )
  ) +
  ggplot2::labs(
    title = "Species-level differential abundance",
    subtitle = "edgeR exact test: UC vs Healthy",
    x = "Log2 fold change",
    y = "-Log10(BH-FDR)",
    color = "Association"
  ) +
  ggplot2::theme_classic(base_size = 12) +
  ggplot2::theme(
    plot.title = ggplot2::element_text(
      face = "bold",
      hjust = 0.5
    ),
    axis.title = ggplot2::element_text(face = "bold")
  )

save_plot(volcano_plot, filename = "differential_abundance_volcano_species.png", dir = paths$plot_diff_abu)


# =========================================================
# Heatmap of differentially abundant species
# =========================================================

message("[ANALYSIS] Generating differential abundance heatmap...")

da_significant <- da_results[
  da_results$Significant,
  ,
  drop = FALSE
]

da_significant <- da_significant[
  order(da_significant$FDR),
  ,
  drop = FALSE
]

# Limit heatmap to the top species by FDR
da_heatmap <- head(
  da_significant,
  da_cfg$n_heatmap
)

if (nrow(da_heatmap) > 0) {
  
  da_features <- da_heatmap$FeatureID
  
  logCPM_da <- logCPM[
    da_features,
    ,
    drop = FALSE
  ]
  
  # Row-wise z-score
  logCPM_scaled <- t(
    scale(t(logCPM_da))
  )
  
  logCPM_scaled[!is.finite(logCPM_scaled)] <- 0
  
  rownames(logCPM_scaled) <- make.unique(
    da_heatmap$SpeciesLabel
  )
  
  # Order samples by clinical group
  sample_order <- order(group)
  
  logCPM_scaled <- logCPM_scaled[
    ,
    sample_order,
    drop = FALSE
  ]
  
  heatmap_df <- as.data.frame(
    as.table(logCPM_scaled),
    stringsAsFactors = FALSE
  )
  
  colnames(heatmap_df) <- c(
    "Species",
    "Sample",
    "Zscore"
  )
  
  heatmap_df$Sample <- factor(
    heatmap_df$Sample,
    levels = colnames(logCPM_scaled)
  )
  
  heatmap_df$Species <- factor(
    heatmap_df$Species,
    levels = rev(rownames(logCPM_scaled))
  )
  
  sample_annotation <- data.frame(
    Sample = colnames(logCPM_scaled),
    SampleType = group[colnames(logCPM_scaled)]
  )
  
  heatmap_df <- merge(
    heatmap_df,
    sample_annotation,
    by = "Sample",
    sort = FALSE
  )
  
  heatmap_plot <- ggplot2::ggplot(
    heatmap_df,
    ggplot2::aes(
      x = Sample,
      y = Species,
      fill = Zscore
    )
  ) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient2(
      low = "#F4C2C2",
      mid = "white",
      high = "#5B2C6F",
      midpoint = 0,
      name = "Z-score"
    ) +
    ggplot2::labs(
      title = "Differentially abundant species",
      subtitle = paste0(
        "Top ", nrow(da_heatmap),
        " species ranked by BH-FDR"
      ),
      x = "Samples",
      y = "Species"
    ) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(size = 9),
      plot.title = ggplot2::element_text(
        face = "bold",
        hjust = 0.5
      )
    )
  
  save_plot(heatmap_plot, filename = "differentially_abundant_species_heatmap.png",
    dir = paths$plot_diff_abu,
    width = 14,
    height = max(7, 0.30 * nrow(da_heatmap) + 3)
  )
  
} else {
  
  message(
    "[QC] No species passed the BH-FDR threshold. ",
    "Differential abundance heatmap not generated."
  )
}


# =========================================================
# Summarize associated species by family
# =========================================================

message("[ANALYSIS] Summarizing significant species by family...")

if ("Family" %in% colnames(da_results)) {
  
  family_summary <- da_results |>
    dplyr::filter(Significant) |>
    dplyr::group_by(Family) |>
    dplyr::summarise(
      n_species = dplyr::n(),
      enriched_in_UC = sum(logFC > 0),
      depleted_in_UC = sum(logFC < 0),
      min_FDR = min(FDR),
      .groups = "drop"
    ) |>
    dplyr::arrange(min_FDR)
  
} else {
  
  family_summary <- NULL
  
  warning("Family taxonomy not available: family summary skipped.")
}

if (!is.null(family_summary)) {
  print(family_summary)
}


# =========================================================
# Final diagnostics
# =========================================================

message("[QC] Running final diagnostics...")

stopifnot(
  nrow(da_results) == nrow(counts_filtered),
  all(is.finite(da_results$logFC)),
  all(is.finite(da_results$PValue)),
  all(is.finite(da_results$FDR)),
  all(da_results$FDR >= 0),
  all(da_results$FDR <= 1),
  all(da_results$FDR <= 1)
)

message("[QC] Final diagnostics completed.")


# =========================================================
# Save analysis objects
# =========================================================

message("[OUTPUT] Saving differential abundance results...")

save_rds(
  dge,
  filename = "edgeR_dgelist_species.rds",
  dir = da_dir
)

save_rds(
  exact_test,
  filename = "edgeR_exact_test_species.rds",
  dir = da_dir
)

save_rds(
  da_results,
  filename = "differential_abundance_results_species.rds",
  dir = da_dir
)

save_csv(
  da_results,
  filename = "differential_abundance_results_species.csv",
  dir = da_table_dir
)

if (!is.null(family_summary)) {
  
  save_csv(
    family_summary,
    filename = "differential_abundance_family_summary.csv",
    dir = da_table_dir
  )
}

# Filtering summary
filter_summary <- data.frame(
  Step = c(
    "Initial species",
    "After zero-count filtering",
    "After variance filtering"
  ),
  Retained = c(
    nrow(counts),
    sum(keep_zero),
    sum(keep_combined)
  )
)

save_csv(
  filter_summary,
  filename = "differential_abundance_filtering_summary.csv",
  dir = da_table_dir
)

message("[OUTPUT] Results saved successfully.")


# =========================================================
# Save session information
# =========================================================

save_session_info(
  filename = "sessionInfo_shotgun_PRJNA759642_differential_abundance.txt",
  dir = paths$logs,
  label = "Shotgun metagenomics - Differential abundance (PRJNA759642)"
)


# =========================================================
# Final pipeline message
# =========================================================

message("=========================================================")
message("[DONE] Shotgun differential abundance analysis completed.")
message("=========================================================")
