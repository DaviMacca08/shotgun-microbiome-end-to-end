# =========================================================
# Single entry point for every analysis script:
#   source(here::here("SetupEnvironment", "setup.R"))
# =========================================================

local({
  root <- Sys.getenv("PROJECT_ROOT", unset = NA_character_)
  
  if (is.na(root) || !nzchar(root)) {
    if (!requireNamespace("here", quietly = TRUE)) {
      stop("Install the 'here' package or set the PROJECT_ROOT environment variable.",
           call. = FALSE)
    }
    root <- here::here()
  }
  root <- normalizePath(root, mustWork = TRUE)
  
  setup_dir <- file.path(root, "Setup_Environment")
  
  setup_files <- c(
    "00_paths.R",
    "01_environment.R",
    "02_io_helpers.R",
    "03_seed.R",
    "04_config_shotgun.R"
  )
  
  missing_files <- setup_files[!file.exists(file.path(setup_dir, setup_files))]
  if (length(missing_files) > 0) {
    stop("Missing setup file(s) in '", basename(setup_dir), "': ",
         paste(missing_files, collapse = ", "), call. = FALSE)
  }
  
  for (f in setup_files) {
    source(file.path(setup_dir, f), local = FALSE)
  }
})