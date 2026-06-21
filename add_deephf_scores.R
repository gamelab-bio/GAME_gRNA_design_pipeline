#!/usr/bin/env Rscript
# =============================================================================
# add_deephf_scores.R — append DeepHF on-target scores to a finished library
# =============================================================================
# WHY THIS IS SEPARATE: reticulate binds only ONE conda env per R session, so
# the main pipeline (which uses the RuleSet3 env for ranking) cannot also run
# DeepHF (a different env). This script runs in its own fresh R process bound to
# the DeepHF env and adds a `score_deephf` column to the already-designed guides.
#
# Run it AFTER run_pipeline.R, from the shell (so Python binds the DeepHF env):
#   Rscript add_deephf_scores.R [config.R]
#
# It reads <output_dir>/all_successful_designs.csv, scores each guide, and writes
# the file back in place with an added/updated `score_deephf` column.
# =============================================================================

args        <- commandArgs(trailingOnly = TRUE)
ROOT        <- tryCatch({
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f) == 1) normalizePath(dirname(f)) else getwd()
}, error = function(e) getwd())
setwd(ROOT)

config_path <- if (length(args) >= 1) args[1] else file.path(ROOT, "config.R")
cfg_env <- new.env(); sys.source(config_path, envir = cfg_env)
cfg <- get("config", envir = cfg_env)

out_dir   <- cfg$output_dir %||% "results"
csv_path  <- file.path(out_dir, "all_successful_designs.csv")
conda_env <- cfg$params$deephf_conda_env
if (is.null(conda_env) || !nzchar(conda_env))
  stop("Set params$deephf_conda_env in ", config_path)
if (!file.exists(csv_path))
  stop("No design file found at ", csv_path, " — run run_pipeline.R first.")

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

cat("Adding DeepHF scores to:", csv_path, "\n")
cat("Using conda env:", conda_env, "\n")

df <- read.csv(csv_path, stringsAsFactors = FALSE)

# DeepHF input = 20 nt spacer + 3 nt PAM = 23 nt
inputs <- toupper(paste0(df$protospacer, df$pam))
ok     <- nchar(inputs) == 23 & !grepl("[^ACGT]", inputs)
if (!all(ok)) {
  cat("  Skipping", sum(!ok), "guide(s) with non-23nt / ambiguous sequence.\n")
}

suppressPackageStartupMessages(library(crisprScore))

scores <- rep(NA_real_, nrow(df))
if (any(ok)) {
  res <- getDeepHFScores(inputs[ok], condaEnv = conda_env)
  # getDeepHFScores returns a data.frame with a `score` column, same order as input
  scores[ok] <- res$score
}
df$score_deephf <- scores

write.csv(df, csv_path, row.names = FALSE)
cat("Done. Wrote score_deephf for", sum(!is.na(scores)), "of", nrow(df), "guides.\n")
cat("Updated:", normalizePath(csv_path), "\n")
