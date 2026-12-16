# =========================================================
# Project      : Shotgun Metagenomics - Microbiome Analysis Pipeline
# Dataset      : PRJNA759642
# Samples      : Human gut microbiome, shotgun metagenomics (MetaPhlAn 4)
# Script       : Import MetaPhlAn Profiles and Build Phyloseq Objects
# Description  : Read the per-sample MetaPhlAn profiles (relative abundance)
#                and read-statistics files (estimated read counts),
#                validate sample identifiers and cross-check the two outputs,
#                link the clinical metadata,
#                restrict the data to bacteria and archaea,
#                compute sample-level QC (depth and assignment rate),
#                and save species-level phyloseq objects.
# =========================================================


# =========================================================
#                  Libraries & Setup
# =========================================================

source(here::here("Setup_Environment", "setup.R"))

set_seed(cfg$seed)


# =========================================================
# Helper functions
# =========================================================

# Header information of a MetaPhlAn output file
read_metaphlan_header <- function(file) {
  
  lines <- readLines(file, warn = FALSE)
  hdr <- lines[startsWith(lines, "#")]
  
  get_num <- function(pattern) {
    x <- hdr[grepl(pattern, hdr)]
    if (length(x) == 0) return(NA_real_)
    as.numeric(sub(pattern, "\\1", x[1]))
  }
  
  sample_line <- hdr[startsWith(hdr, "#SampleID")]
  
  list(
    sample_id       = if (length(sample_line) > 0) strsplit(sample_line[1], "\t")[[1]][2] else NA_character_,
    index           = sub("^#", "", hdr[1]),
    reads_processed = get_num("^#([0-9]+) reads processed.*"),
    avg_read_length = get_num("^#Average read length ([0-9.]+).*"),
    est_mapped      = get_num("^#estimated_reads_mapped_to_known_clades:([0-9.]+).*")
  )
}

# Species-level values (named by full lineage) of one MetaPhlAn table
read_species_values <- function(file, value_col) {
  
  tab <- read.delim(
    file,
    header = FALSE,
    comment.char = "#",
    quote = "",
    colClasses = "character",
    fill = TRUE
  )
  
  stopifnot(value_col <= ncol(tab))
  
  is_species <- grepl("\\|s__[^|]+$", tab[[1]])
  
  stats::setNames(
    as.numeric(tab[[value_col]][is_species]),
    tab[[1]][is_species]
  )
}

# Species x samples matrix (0 when a species is not detected in a sample)
build_species_matrix <- function(files, value_col) {
  
  values <- lapply(files, read_species_values, value_col = value_col)
  
  species <- sort(unique(unlist(lapply(values, names))))
  
  mat <- matrix(
    0,
    nrow = length(species),
    ncol = length(values),
    dimnames = list(species, names(files))
  )
  
  for (id in names(files)) {
    mat[names(values[[id]]), id] <- values[[id]]
  }
  
  mat
}


# =========================================================
# Locate MetaPhlAn output files
# =========================================================

message("[LOAD] Locating MetaPhlAn output files...")

profile_files <- list.files(
  cfg$metaphlan$profiles_dir,
  pattern = paste0(cfg$metaphlan$profile_suffix, "\\.txt$"),
  full.names = TRUE
)

stats_files <- list.files(
  cfg$metaphlan$read_stats_dir,
  pattern = paste0(cfg$metaphlan$read_stats_suffix, "\\.txt$"),
  full.names = TRUE
)

names(profile_files) <- sub(
  paste0(cfg$metaphlan$profile_suffix, "\\.txt$"), "", basename(profile_files)
)

names(stats_files) <- sub(
  paste0(cfg$metaphlan$read_stats_suffix, "\\.txt$"), "", basename(stats_files)
)

message(
  "[LOAD] Found ", length(profile_files), " profiles and ",
  length(stats_files), " read-statistics files."
)

message("[CHECK] Validating sample identifiers...")

stopifnot(length(profile_files) == cfg$n_samples)
stopifnot(!anyDuplicated(names(profile_files)))
stopifnot(!anyDuplicated(names(stats_files)))
stopifnot(setequal(names(profile_files), names(stats_files)))

sample_ids <- sort(names(profile_files))

profile_files <- profile_files[sample_ids]
stats_files   <- stats_files[sample_ids]

# The SampleID written inside each file (--sample_id) must match the file name,
# and every file must come from the expected database index
hdr_profile <- lapply(profile_files, read_metaphlan_header)
hdr_stats   <- lapply(stats_files, read_metaphlan_header)

stopifnot(all(vapply(hdr_profile, function(h) h$sample_id, character(1)) == sample_ids))
stopifnot(all(vapply(hdr_stats,   function(h) h$sample_id, character(1)) == sample_ids))

indices <- unique(c(
  vapply(hdr_profile, function(h) h$index, character(1)),
  vapply(hdr_stats,   function(h) h$index, character(1))
))

stopifnot(length(indices) == 1, identical(indices, cfg$metaphlan$index))

message("[CHECK] ", length(sample_ids), " samples validated; database index: ", indices)


# =========================================================
# Build species-level matrices
# =========================================================

message("[ANALYSIS] Building species-level matrices...")

# Relative abundance (%) from the standard profiles
rel_raw   <- build_species_matrix(profile_files, value_col = 3)

# Relative abundance (%) and estimated number of reads from the read-statistics files
rel_stats <- build_species_matrix(stats_files, value_col = 3)
reads_raw <- build_species_matrix(stats_files, value_col = 5)

# The two MetaPhlAn runs come from the same mapping: abundances must be identical
stopifnot(identical(dimnames(rel_raw), dimnames(rel_stats)))
stopifnot(isTRUE(all.equal(rel_raw, rel_stats, tolerance = 1e-6)))

message(
  "[QC] Species detected in at least one sample: ", nrow(rel_raw),
  "; maximum deviation of estimated reads from integers: ",
  signif(max(abs(reads_raw - round(reads_raw))), 3)
)


# =========================================================
# Taxonomy table
# =========================================================

message("[ANALYSIS] Parsing lineages...")

lineage <- strsplit(rownames(rel_raw), "|", fixed = TRUE)

stopifnot(all(lengths(lineage) == length(cfg$tax_ranks)))

tax <- do.call(rbind, lineage)
tax <- sub("^[a-z]__", "", tax)
colnames(tax) <- cfg$tax_ranks

species_names <- make.unique(tax[, "Species"])

rownames(tax)       <- species_names
rownames(rel_raw)   <- species_names
rownames(reads_raw) <- species_names

# ---------------------------------------------------------
# Restrict to the kingdoms analysed in the study
# ---------------------------------------------------------

message("[QC] Species by kingdom before filtering:")
print(table(tax[, "Kingdom"]))

keep <- tax[, "Kingdom"] %in% cfg$kingdoms_keep

message(
  "[QC] Species retained (", paste(cfg$kingdoms_keep, collapse = ", "), "): ",
  sum(keep), " / ", length(keep)
)

tax       <- tax[keep, , drop = FALSE]
rel_mat   <- rel_raw[keep, , drop = FALSE]
count_mat <- reads_raw[keep, , drop = FALSE]

# Relative abundance as proportions of the retained species
rel_mat <- sweep(rel_mat, 2, colSums(rel_mat), "/")

stopifnot(all(is.finite(rel_mat)))

if (cfg$round_counts) count_mat <- round(count_mat)


# =========================================================
# Sample-level QC (depth and assignment rate)
# =========================================================

message("[ANALYSIS] Computing sample-level QC...")

qc <- data.frame(
  Run                = sample_ids,
  reads_processed    = unname(vapply(hdr_stats, function(h) h$reads_processed, numeric(1))),
  avg_read_length    = unname(vapply(hdr_stats, function(h) h$avg_read_length, numeric(1))),
  est_reads_assigned = unname(vapply(hdr_stats, function(h) h$est_mapped, numeric(1))),
  stringsAsFactors = FALSE
)

rownames(qc) <- qc$Run

stopifnot(!anyNA(qc))

qc$pct_assigned <- 100 * qc$est_reads_assigned / qc$reads_processed
qc$LibrarySize  <- unname(colSums(count_mat)[qc$Run])
qc$n_species    <- unname(colSums(rel_mat > 0)[qc$Run])

qc$flag_low_depth    <- qc$reads_processed < cfg$qc$min_reads_processed
qc$flag_low_assigned <- qc$pct_assigned < cfg$qc$min_pct_assigned

message(
  "[QC] Reads processed - minimum: ", format(min(qc$reads_processed), big.mark = ","),
  "; median: ", format(median(qc$reads_processed), big.mark = ","),
  "; maximum: ", format(max(qc$reads_processed), big.mark = ",")
)

message(
  "[QC] Reads assigned to known clades (%) - minimum: ", round(min(qc$pct_assigned), 1),
  "; median: ", round(median(qc$pct_assigned), 1),
  "; maximum: ", round(max(qc$pct_assigned), 1)
)

message(
  "[QC] Samples flagged for low depth: ", sum(qc$flag_low_depth),
  "; for low assignment rate: ", sum(qc$flag_low_assigned)
)


# =========================================================
# Clinical metadata
# =========================================================

message("[LOAD] Loading clinical metadata...")

shot_meta <- read.csv(cfg$shotgun_meta_file, stringsAsFactors = FALSE)
cross     <- read.csv(cfg$crosswalk_file, stringsAsFactors = FALSE)

stopifnot(cfg$sample_col %in% names(shot_meta))
stopifnot(cfg$link_key_shotgun %in% names(shot_meta))
stopifnot(cfg$link_key_crosswalk %in% names(cross))

shot_meta <- shot_meta[shot_meta[[cfg$sample_col]] %in% sample_ids, ]

stopifnot(nrow(shot_meta) == cfg$n_samples)
stopifnot(!anyDuplicated(shot_meta[[cfg$sample_col]]))

# ---------------------------------------------------------
# Link shotgun runs to the clinical metadata
# ---------------------------------------------------------

message("[ANALYSIS] Linking shotgun runs to clinical metadata...")

shot_meta$.link <- shot_meta[[cfg$link_key_shotgun]]

cross$.link <- gsub(
  cfg$link_sep_from, cfg$link_sep_to,
  cross[[cfg$link_key_crosswalk]],
  fixed = TRUE
)

cross <- cross[, !(names(cross) %in% cfg$crosswalk_drop), drop = FALSE]

names(cross)[names(cross) == "Run"] <- cfg$crosswalk_run_rename

meta <- merge(
  shot_meta[, c(cfg$sample_col, ".link")],
  cross,
  by = ".link",
  all.x = TRUE,
  sort = FALSE
)

meta$.link <- NULL

stopifnot(nrow(meta) == cfg$n_samples)

if (anyNA(meta[[cfg$group_col]])) {
  stop(
    "Runs without clinical metadata: ",
    paste(meta[[cfg$sample_col]][is.na(meta[[cfg$group_col]])], collapse = ", ")
  )
}

# ---------------------------------------------------------
# Align metadata to the abundance tables and set variable types
# ---------------------------------------------------------

rownames(meta) <- meta[[cfg$sample_col]]

meta <- meta[sample_ids, , drop = FALSE]

stopifnot(identical(rownames(meta), sample_ids))

meta[[cfg$group_col]] <- factor(
  meta[[cfg$group_col]],
  levels = c(cfg$ref_level, cfg$case_level)
)

stopifnot(!anyNA(meta[[cfg$group_col]]))

meta$Age    <- as.numeric(meta$Age)
meta$Gender <- factor(meta$Gender)

stopifnot(!anyNA(meta$Age), !anyNA(meta$Gender))

message("[QC] Sample groups:")
print(table(meta[[cfg$group_col]]))

# Group sizes must match the published cohort
n_obs <- table(meta[[cfg$group_col]])

stopifnot(
  all(as.integer(n_obs[names(cfg$paper$n_by_group)]) == as.integer(cfg$paper$n_by_group))
)

# Add the sample-level QC to the metadata
meta <- cbind(meta, qc[rownames(meta), setdiff(names(qc), "Run")])

message(
  "[CHECK] Metadata linked: ", nrow(meta), " samples, ",
  ncol(meta), " variables."
)


# =========================================================
# Construct phyloseq objects
# =========================================================

message("[ANALYSIS] Constructing phyloseq objects...")

stopifnot(identical(rownames(count_mat), rownames(tax)))
stopifnot(identical(rownames(rel_mat), rownames(tax)))
stopifnot(identical(colnames(count_mat), rownames(meta)))
stopifnot(identical(colnames(rel_mat), rownames(meta)))

tax_tab <- tax_table(tax)
sam_dat <- sample_data(meta)

# Estimated reads: for count-based methods (edgeR, rarefaction, library size)
ps_counts <- phyloseq::phyloseq(
  otu_table(count_mat, taxa_are_rows = TRUE),
  tax_tab,
  sam_dat
)

# MetaPhlAn relative abundance (proportions): for composition, alpha and beta diversity
ps_relab <- phyloseq::phyloseq(
  otu_table(rel_mat, taxa_are_rows = TRUE),
  tax_tab,
  sam_dat
)

message("[CHECK] Validating phyloseq objects...")

stopifnot(nsamples(ps_counts) == cfg$n_samples)
stopifnot(nsamples(ps_relab) == cfg$n_samples)
stopifnot(identical(sample_names(ps_counts), rownames(meta)))
stopifnot(ntaxa(ps_counts) == nrow(count_mat))
stopifnot(all(abs(sample_sums(ps_relab) - 1) < 1e-8))

message(
  "[ANALYSIS] Phyloseq objects constructed successfully: ",
  nsamples(ps_counts), " samples x ", ntaxa(ps_counts), " species."
)


# =========================================================
# Save analysis objects
# =========================================================

message("[OUTPUT] Saving objects...")

save_rds(ps_counts, filename = "phyloseq_shotgun_species_counts.rds", dir = paths$obj)
save_rds(ps_relab,  filename = "phyloseq_shotgun_species_relab.rds",  dir = paths$obj)
save_csv(qc,        filename = "shotgun_sample_qc.csv",               dir = paths$obj)

message("[OUTPUT] Objects saved successfully.")


# =========================================================
# Save session info
# =========================================================

save_session_info(
  filename = "sessionInfo_shotgun_PRJNA759642_import_metaphlan.txt",
  dir = paths$logs,
  label = "Shotgun metagenomics - MetaPhlAn import (PRJNA759642)"
)

message("=================================================")
message("[PIPELINE] MetaPhlAn import completed successfully for PRJNA759642.")
message("=================================================")