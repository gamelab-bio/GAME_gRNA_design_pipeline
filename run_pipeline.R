#!/usr/bin/env Rscript
# =============================================================================
# GAME gRNA design pipeline — single entrypoint
# =============================================================================
# Usage:
#   Rscript run_pipeline.R [config.R]
#
# If no config path is given, ./config.R is used. Edit that file to set the
# species, gene list and parameters — you should not need to touch the R code.
#
# What it does:
#   1. Loads species reference data (genome, gene models, repeats, TSS, bowtie)
#   2. Reads your gene list (.txt / .csv) and picks a transcript per gene
#   3. Designs SpCas9 knockout guides in resumable parallel batches
#   4. Runs QC (PDF plots + summary tables)
# =============================================================================

suppressPackageStartupMessages({
  library(future)
  library(furrr)
})

# --- locate the project root (folder containing this script) -----------------
get_script_dir <- function() {
  args <- commandArgs(FALSE)
  f <- sub("^--file=", "", args[grep("^--file=", args)])
  if (length(f) == 1) return(normalizePath(dirname(f)))
  getwd()
}
ROOT <- get_script_dir()
setwd(ROOT)

# --- source pipeline code ----------------------------------------------------
source(file.path(ROOT, "R", "species_config.R"))
source(file.path(ROOT, "R", "design_functions.R"))
source(file.path(ROOT, "R", "io_helpers.R"))
source(file.path(ROOT, "R", "qc.R"))

# --- read config (plain R script defining a `config` list) -------------------
args        <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1) args[1] else file.path(ROOT, "config.R")
if (!file.exists(config_path)) stop("Config file not found: ", config_path)

cfg_env <- new.env()
sys.source(config_path, envir = cfg_env)
if (!exists("config", envir = cfg_env)) {
  stop("Config file '", config_path, "' must define a list named `config`.")
}
cfg <- get("config", envir = cfg_env)

cat("===========================================================\n")
cat(" GAME gRNA design pipeline\n")
cat(" Config :", config_path, "\n")
cat(" Species:", cfg$species, "\n")
cat(" Genes  :", cfg$genes_file, "\n")
cat(" Output :", cfg$output_dir, "\n")
cat("===========================================================\n\n")

# --- 1. species references ---------------------------------------------------
sp <- load_species_config(cfg$species, bowtie_index = cfg$bowtie_index)

# Sanity-check the bowtie index exists before doing expensive work
if (length(Sys.glob(paste0(sp$bowtie_index, "*.ebwt"))) == 0) {
  warning("No bowtie index files found at '", sp$bowtie_index,
          "'. Alignment will fail. See README section 'Reference data'.",
          call. = FALSE)
}

# --- 2. targets --------------------------------------------------------------
targets <- read_targets(cfg$genes_file, sp,
                        gene_col = cfg$gene_column,
                        tx_col   = cfg$transcript_column)
if (nrow(targets) == 0) stop("No targetable genes found in ", cfg$genes_file)

# --- 3. design ---------------------------------------------------------------
params <- merge_params(cfg$params)
result <- run_design_library(targets, sp, params,
                             out_dir    = cfg$output_dir,
                             batch_size = cfg$batch_size %||% 25,
                             workers    = cfg$workers %||% 2)

# --- 4. QC -------------------------------------------------------------------
run_qc(result$successful, out_dir = cfg$output_dir, targets = targets)

cat("\nDone. Library + QC written to: ", normalizePath(cfg$output_dir), "\n")
