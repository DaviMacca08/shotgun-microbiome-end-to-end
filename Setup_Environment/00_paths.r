# =========================================================
# Project paths (single source of truth)
# =========================================================

project_root <- Sys.getenv("PROJECT_ROOT", unset = NA_character_)

if (is.na(project_root) || !nzchar(project_root)) {
  project_root <- if (requireNamespace("here", quietly = TRUE)) {
    here::here()
  } else {
    getwd()
  }
}

project_root <- normalizePath(project_root, mustWork = TRUE)
results_dir  <- file.path(project_root, "results")

paths <- list(
  
  base = project_root,
  
  # data 
  metadata = file.path(project_root, "data/metadata"),
  metaphlan = file.path(project_root, "data/metaphlan_profiling"),
  # plot
  plot_qc = file.path(project_root, "results/plot/qc/"),
  plot_phy = file.path(project_root, "results/plot/phyloseq"),
  plot_beta = file.path(project_root, "results/plot/phyloseq_beta"),
  plot_alpha = file.path(project_root, "results/plot/phyloseq_alpha"),
  plot_diff_abu = file.path(project_root, "results/plot/differential_abudance"),
  
  # objects
  obj = file.path(project_root, "results/objects"),
  obj_beta = file.path(project_root, "results/objects/beta"),
  obj_alpha = file.path(project_root, "results/objects/alpha"),
  obj_diff_abu = file.path(project_root, "results/objects/differential_abudance"),
  
  # tables
  tables = file.path(project_root, "results/tables"),
  tables_beta = file.path(project_root, "results/tables/tables_beta"),
  tables_alpha = file.path(project_root, "results/tables/tables_alpha"),
  tables_diff_abu = file.path(project_root, "results/tables/differential_abudance"),
  
  # log
  logs = file.path(project_root, "results/log"),
  
  # references
  ref = file.path(project_root, "references")
)

# Ensure directories exist
invisible(lapply(paths, function(x) {
  if (!dir.exists(x)) dir.create(x, recursive = TRUE, showWarnings = FALSE)
}))