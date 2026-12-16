# =========================================================
# Analysis configuration (parameters only, no functions)
# Shotgun metagenomics - PRJNA759642 (Zuo et al. 2022)
# =========================================================
# Parameters mirror the 16S scripts (01-04) wherever the same analysis is
# repeated on the shotgun data, and the published study (Zuo et al. 2022)
# elsewhere. Items marked CHECK are assumptions to verify on the data.
#
# Suggested location: Setup_Environment/04_config.R
# Requires `paths` (from 00_paths.R) with at least:
#   paths$metadata      clinical metadata and shotgun run table
#   paths$metaphlan     profiles/ and profiles_read_stats/ (MetaPhlAn output)
#   paths$obj           objects produced by the import script (phyloseq objects, QC)
#   paths$obj_alpha     R objects of the alpha-diversity analysis
#   paths$tables_alpha  tables (CSV) of the alpha-diversity analysis
#   paths$plot_alpha    alpha-diversity plots
#   paths$obj_beta      R objects of the beta-diversity analysis
#   paths$tables_beta   tables (CSV) of the beta-diversity analysis
#   paths$plot_phy      descriptive plots (prevalence, depth, composition, rarefaction)
#   paths$plot_beta     beta-diversity plots
#   paths$logs          session information
#
# Dataset-specific blocks (to adapt for a new project): "Dataset / contrast",
# "Metadata linkage", "Profiling inputs", `paper` (optional reference values).
# Everything else is the statistical skeleton and normally stays unchanged.

stopifnot("`paths` must be defined before sourcing this config" = exists("paths"))
stopifnot("paths$metadata and paths$metaphlan must be defined" =
            !is.null(paths$metadata) && !is.null(paths$metaphlan))

cfg <- list(

  # ---- Dataset / contrast (CHANGE PER PROJECT) ------------
  bioproject  = "PRJNA759642",
  n_samples   = 42,                       # main cohort, one shotgun run per subject
  group_col   = "SampleType",             # as in the 16S scripts
  ref_level   = "Healthy",
  case_level  = "UC",
  sample_col  = "Run",                    # SRR accession of the shotgun run
  covariates  = c("Age", "Gender"),
  gender_codes = c(male = "m", female = "f"),   # coding used in the 16S MRM
  treatment_cols = c("biologic", "immunomodulator", "current.steroid.use", "ASA"),  # CHECK names
  treatment_labels   = c(biologic = "B", immunomodulator = "I",
                         current.steroid.use = "S", ASA = "A"),   # initials used in Fig. 1 of the paper
  treatment_positive = c("1", "yes", "y", "true", "t"),           # CHECK: coding of the treatment variables
  treatment_negative = c("0", "no", "n", "false", "f", "none", ""),   # NA is treated as "no treatment"
  subject_col        = "SampleID",                                # one row per subject (independence check)

  # ---- Metadata linkage (shotgun run -> clinical metadata) -
  # The shotgun run table (SRA + BioSample attributes) is joined to the 16S
  # crosswalk through the shotgun sample name. The crosswalk uses "." as
  # separator (SM030818.102), SRA uses "-" (SM030818-102).
  shotgun_meta_file  = file.path(paths$metadata, "shotgun_main_cohort_metadata.csv"),
  crosswalk_file     = file.path(paths$metadata, "PRJNA759642_16S_main_cohort_FINAL.csv"),
  link_key_shotgun   = "Sample.Name",
  link_key_crosswalk = "shotgun.SampleID",
  link_sep_from      = ".",
  link_sep_to        = "-",
  crosswalk_drop     = c("Experiment", "BioSample", "source_material_id_SRA", "description"),
  crosswalk_run_rename = "Run_16S",       # the crosswalk Run is the 16S run

  # ---- Profiling inputs (MetaPhlAn output) ----------------
  metaphlan = list(
    version           = "4.1.2",
    index             = "mpa_vJun23_CHOCOPhlAnSGB_202403",
    profiles_dir      = file.path(paths$metaphlan, "profiles"),
    read_stats_dir    = file.path(paths$metaphlan, "read_stats"),
    profile_suffix    = "_profile",
    read_stats_suffix = "_read_stats",
    abundance_scale   = 100,              # MetaPhlAn reports percentages (0-100)
    unclassified_estimation = FALSE       # abundances sum to 100% of the classified fraction
  ),

  # ---- General -------------------------------------------
  seed = 1234,

  # ---- Taxonomy and pre-processing -----------------------
  tax_ranks      = c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"),
  kingdoms_keep  = c("Bacteria", "Archaea"),    # the paper maps reads to bacterial genomes
  main_rank      = "Species",                   # alpha / beta analyses (paper: species level)
  round_counts   = TRUE,                        # estimated reads are rounded to integers

  composition = list(rank = "Phylum", min_mean_abundance = 0.02, other_label = "Other"),
  prevalence_guide = 0.05,                      # dashed line in the prevalence plot

  # ---- Sequencing depth QC (flags, not exclusions) -------
  qc = list(
    min_reads_processed = 5e5,   # CHECK: flag samples below this number of processed reads
    min_pct_assigned    = 20,    # CHECK: flag samples with a lower % of reads assigned
    exclude_flagged     = FALSE
  ),

  # ---- Alpha diversity (same tests as 03_phyloseq_alpha_diversity) -----
  alpha = list(
    metrics        = c("Shannon", "Simpson", "Observed"),   # Observed = species detected
    primary        = "Shannon",                 # metric of the sensitivity analyses and of the paper
    input          = "relative_abundance",      # MetaPhlAn relative abundance, species level
    test           = "wilcox",                  # Wilcoxon rank-sum
    wilcox_correct = FALSE,
    log_transform  = TRUE,                      # linear model on log(metric), as in the paper
    p_adjust       = "BH",                      # across the metrics
    rarefaction = list(
      enabled        = TRUE,
      input          = "estimated_reads",
      levels         = c(1e5, 2.5e5, 5e5, 1e6, 2e6, 4e6),   # CHECK: adjust to the library sizes
      n_iterations   = 100,
      drop_low_depth = FALSE                    # samples below the level keep all their reads
    )
  ),

  # ---- Beta diversity (same as 02_phyloseq_beta_diversity) -------------
  beta = list(
    distance        = "bray",
    input           = "relative_abundance",
    permutations    = 9999,     # PERMANOVA and PERMDISP (the 16S scripts used 999)
    permanova_by    = "margin", # adonis2(dist ~ SampleType + Age + Gender, by = "margin")
    permdisp = list(type = "median", bias_adjust = TRUE, add = FALSE),   # betadisper options
    mrm = list(enabled = TRUE, nperm = 9999),                           # model 1 of the paper
    # Sensitivity to sequencing depth (the paper rarefied the samples to equal depth):
    # Bray-Curtis averaged over repeated rarefactions of the estimated reads
    rarefaction = list(enabled = TRUE, levels = c(1e5, 2.5e5, 4e5), n_iterations = 100),
    # Rarefaction curves of the estimated reads (as in the 16S alpha-diversity script)
    rarecurve = list(enabled = TRUE, step = 20000, xmax = 2e6)    # CHECK: xmax = NULL shows the full range
  ),

  # ---- Differential abundance (same as 04_differential_abundance) ------
  # Count-based method: needs the estimated read counts (read_stats), not the
  # relative abundances.
  da = list(
    method      = "edger",
    input       = "estimated_reads",
    ranks       = c("Family", "Species"),
    filters     = list(max_zero_fraction = 0.90,    # drop taxa with >= 90% zeros
                       min_variance_ratio = 0.5),   # drop variance < 0.5 x median variance
    norm_method = "TMM",
    test        = "exactTest",
    fdr_method  = "BH",
    fdr_cutoff  = 0.25,             # as in the paper and in the 16S analysis
    fdr_cutoff_strict = 0.05,       # extra column in the results, for reporting
    lfc_guide   = 1,                # guide lines in the MD plot
    label_top_n = 10,               # labelled taxa in the volcano plot
    # Not implemented in the 16S scripts; kept for a possible sensitivity analysis
    optional_methods = list(
      ancombc2 = list(enabled = FALSE, struct_zero = TRUE, neg_lb = TRUE, pseudo_sens = TRUE),
      maaslin2 = list(enabled = FALSE, input = "relative_abundance", normalization = "TSS",
                      transform = "LOG", analysis_method = "LM", max_significance = 0.05)
    )
  ),

  # ---- Sensitivity analyses (as in the paper) -------------
  sensitivity = list(
    exclude_treated_cases = TRUE,   # repeat the analyses without treated cases (needs treatment_cols)
    depth_covariate    = TRUE
  ),

  # ---- Disease prediction (optional, from the paper) -----
  rf = list(
    enabled    = FALSE,
    n_trees    = 500,               # final model of the paper (100 and 1000 as sensitivity)
    cv_folds   = 5,
    cv_repeats = 50,
    metric     = "AUROC"
  ),

  # ---- Functional profiling (HUMAnN, later stage) --------
  humann = list(
    enabled        = FALSE,
    version        = "3.9",
    protein_db     = "uniref90_ec_filtered_diamond",   # the paper used UniRef90 EC-filtered
    pathway_table  = NULL,                             # set when HUMAnN has been run
    min_prevalence = 0.10,
    da_method      = "edger"
  ),

  # ---- Reference values from Zuo et al. 2022 (validation only, never used in computations)
  paper = list(
    n_by_group           = c(Healthy = 23, UC = 19),     # Table 1
    reads_million_shotgun = c(Healthy = 4.30, UC = 2.45),
    permanova_r2_species = 0.083,
    mrm_r2               = 0.121,
    mrm_d1               = 0.249,
    mrm_d2               = 0.189,
    shannon_wilcox_p     = 0.014,
    shannon_lm_coef      = -0.140,
    da_families_n        = 24,
    da_species_n         = 68,
    rf_auroc_species     = 0.910
  )
)

# Labels derived from the contrast (same wording as the 16S volcano plot)
cfg$label_up   <- paste("Enriched in", cfg$case_level)
cfg$label_down <- paste("Depleted in", cfg$case_level)
cfg$label_ns   <- "Not significant"

# Palette (same as the 16S report)
group_palette  <- stats::setNames(c("#0072B2", "#D55E00"), c(cfg$ref_level, cfg$case_level))
heatmap_colors <- c("#F4C2C2", "white", "#5B2C6F")

# Sanity checks: fail now, not halfway through an analysis
validate_cfg <- function(cfg) {
  stopifnot(
    is.character(cfg$bioproject), length(cfg$bioproject) == 1,
    cfg$ref_level != cfg$case_level,
    cfg$n_samples >= 1,
    is.null(cfg$paper) || sum(cfg$paper$n_by_group) == cfg$n_samples,
    is.null(cfg$paper) || setequal(names(cfg$paper$n_by_group), c(cfg$ref_level, cfg$case_level)),
    cfg$main_rank %in% cfg$tax_ranks,
    all(cfg$da$ranks %in% cfg$tax_ranks),
    all(cfg$kingdoms_keep %in% c("Bacteria", "Archaea", "Eukaryota", "Viruses")),
    cfg$qc$min_reads_processed >= 0,
    cfg$qc$min_pct_assigned >= 0, cfg$qc$min_pct_assigned <= 100,
    cfg$alpha$test %in% c("wilcox"),
    cfg$alpha$input %in% c("relative_abundance", "estimated_reads"),
    all(cfg$alpha$metrics %in% c("Shannon", "Simpson", "Observed")),
    cfg$alpha$primary %in% cfg$alpha$metrics,
    is.logical(cfg$alpha$log_transform), is.logical(cfg$alpha$wilcox_correct),
    cfg$alpha$p_adjust %in% stats::p.adjust.methods,
    all(cfg$alpha$rarefaction$levels > 0), cfg$alpha$rarefaction$n_iterations >= 1,
    cfg$beta$distance %in% c("bray", "jaccard"),
    cfg$beta$permutations >= 999, cfg$beta$mrm$nperm >= 999,
    cfg$beta$permanova_by == "margin",
    cfg$beta$permdisp$type %in% c("median", "centroid"),
    is.logical(cfg$beta$permdisp$bias_adjust),
    isTRUE(cfg$beta$permdisp$add) || isFALSE(cfg$beta$permdisp$add) ||
      cfg$beta$permdisp$add %in% c("lingoes", "cailliez"),
    all(cfg$beta$rarefaction$levels > 0), cfg$beta$rarefaction$n_iterations >= 1,
    cfg$beta$rarecurve$step > 0,
    is.null(cfg$beta$rarecurve$xmax) || cfg$beta$rarecurve$xmax > 0,
    setequal(names(cfg$treatment_labels), cfg$treatment_cols),
    !any(cfg$treatment_positive %in% cfg$treatment_negative),
    length(cfg$gender_codes) == 2,
    cfg$da$method %in% c("edger"),
    cfg$da$input == "estimated_reads",
    cfg$da$filters$max_zero_fraction > 0, cfg$da$filters$max_zero_fraction <= 1,
    cfg$da$filters$min_variance_ratio >= 0,
    cfg$da$fdr_cutoff > 0, cfg$da$fdr_cutoff < 1,
    cfg$da$fdr_cutoff_strict > 0, cfg$da$fdr_cutoff_strict <= cfg$da$fdr_cutoff,
    cfg$rf$cv_folds >= 2, cfg$rf$cv_repeats >= 1
  )
  invisible(cfg)
}

validate_cfg(cfg)
