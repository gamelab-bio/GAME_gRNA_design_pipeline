#!/usr/bin/env Rscript
# =============================================================================
# setup.R — one-shot installer for the GAME gRNA design pipeline
# =============================================================================
# Installs everything the pipeline needs and checks your environment:
#   1. CRAN packages          (future, furrr, tidyverse, BiocManager, remotes)
#   2. Bioconductor packages  (crisprVerse stack + crisprScoreData)
#   3. crisprDesignData       (from GitHub: crisprVerse/crisprDesignData)
#   4. Species genome packages (BSgenome.*) for the species in config.R
#   5. Bowtie index           (verifies it exists; can build it from the BSgenome)
#   6. Combined conda env     (DeepHF + RuleSet3 in ONE env) for on-target scoring
#   7. ~/.Rprofile reticulate option (needed by crisprScore)
#
# WHY A PYTHON ENV? The on-target efficiency models (DeepHF, RuleSet3) are
# Python/TensorFlow models. crisprScore runs them via reticulate, which needs a
# conda env holding those Python deps. R cannot run them natively.
#
# Usage:
#   Rscript setup.R                 # install for the species in config.R
#   Rscript setup.R --all-species   # install BOTH human and mouse genomes
#   Rscript setup.R --build-bowtie  # also build a missing bowtie index from BSgenome
#   Rscript setup.R --skip-conda    # don't touch conda / DeepHF env
#
# Safe to re-run: anything already installed is skipped.
# =============================================================================

args         <- commandArgs(trailingOnly = TRUE)
ALL_SPECIES  <- "--all-species"  %in% args
BUILD_BOWTIE <- "--build-bowtie" %in% args
SKIP_CONDA   <- "--skip-conda"   %in% args

ROOT <- tryCatch({
  a <- commandArgs(FALSE); f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f) == 1) normalizePath(dirname(f)) else getwd()
}, error = function(e) getwd())
setwd(ROOT)

status <- list()   # collect pass/fail for the final summary
note   <- function(name, ok, msg = "") status[[name]] <<- list(ok = ok, msg = msg)

# -----------------------------------------------------------------------------
# helpers
# -----------------------------------------------------------------------------
have <- function(pkg) requireNamespace(pkg, quietly = TRUE)

install_cran <- function(pkgs) {
  for (p in pkgs) if (!have(p)) {
    message("Installing CRAN package: ", p)
    tryCatch(install.packages(p, repos = "https://cloud.r-project.org"),
             error = function(e) message("  failed: ", e$message))
  }
}

install_bioc <- function(pkgs) {
  for (p in pkgs) if (!have(p)) {
    message("Installing Bioconductor package: ", p)
    tryCatch(BiocManager::install(p, update = FALSE, ask = FALSE),
             error = function(e) message("  failed: ", e$message))
  }
}

# -----------------------------------------------------------------------------
# 1. CRAN core (need remotes + BiocManager before we can do anything else)
# -----------------------------------------------------------------------------
cat("\n=== [1/7] CRAN packages ===\n")
install_cran(c("BiocManager", "remotes",
               "future", "furrr", "tidyverse"))
for (p in c("future", "furrr", "BiocManager", "remotes"))
  note(p, have(p))

# -----------------------------------------------------------------------------
# read config (plain R) + species registry
# -----------------------------------------------------------------------------
cfg <- list()
if (file.exists("config.R")) {
  cfg_env <- new.env(); sys.source("config.R", envir = cfg_env)
  if (exists("config", envir = cfg_env)) cfg <- get("config", envir = cfg_env)
}
source(file.path(ROOT, "R", "species_config.R"))   # defines SPECIES_REGISTRY

species_keys <- if (ALL_SPECIES || is.null(cfg$species)) {
  names(SPECIES_REGISTRY)
} else {
  tolower(cfg$species)
}
cat("Setting up for species:", paste(species_keys, collapse = ", "), "\n")

# -----------------------------------------------------------------------------
# 2. Bioconductor crisprVerse stack
# -----------------------------------------------------------------------------
cat("\n=== [2/7] Bioconductor crisprVerse packages ===\n")
install_bioc(c("crisprBase", "crisprDesign", "crisprViz",
               "crisprScore", "crisprScoreData", "Rbowtie",
               "Biostrings", "BSgenome", "GenomeInfoDb", "BiocGenerics"))
for (p in c("crisprBase", "crisprDesign", "crisprViz", "crisprScore"))
  note(p, have(p))

# -----------------------------------------------------------------------------
# 3. crisprDesignData (GitHub data package — not on Bioconductor)
# -----------------------------------------------------------------------------
cat("\n=== [3/7] crisprDesignData (GitHub) ===\n")
if (!have("crisprDesignData")) {
  tryCatch(remotes::install_github("crisprVerse/crisprDesignData", upgrade = "never"),
           error = function(e) message("  failed: ", e$message))
}
note("crisprDesignData", have("crisprDesignData"))

# -----------------------------------------------------------------------------
# 4. Species genome (BSgenome.*) packages
# -----------------------------------------------------------------------------
cat("\n=== [4/7] Genome (BSgenome) packages ===\n")
for (key in species_keys) {
  reg <- SPECIES_REGISTRY[[key]]
  if (is.null(reg)) { message("  unknown species '", key, "' — skipping"); next }
  install_bioc(reg$bsgenome_pkg)
  note(paste0("genome:", key), have(reg$bsgenome_pkg), reg$bsgenome_pkg)
}

# -----------------------------------------------------------------------------
# 5. Bowtie indexes
# -----------------------------------------------------------------------------
cat("\n=== [5/7] Bowtie indexes ===\n")
build_bowtie_from_bsgenome <- function(bsgenome_pkg, index_prefix) {
  idx_dir <- dirname(index_prefix); idx_pref <- basename(index_prefix)
  if (!have("Rbowtie")) { message("  Rbowtie missing — cannot build"); return(FALSE) }
  suppressPackageStartupMessages(library(bsgenome_pkg, character.only = TRUE))
  bs <- get(bsgenome_pkg)
  if (!dir.exists(idx_dir)) dir.create(idx_dir, recursive = TRUE)
  fa <- file.path(idx_dir, paste0(idx_pref, ".fa"))
  message("  Writing genome FASTA (large, one-time, RAM-heavy): ", fa)
  chrs <- GenomeInfoDb::seqnames(bs)
  seqs <- Biostrings::DNAStringSet(lapply(chrs, function(ch) bs[[ch]]))
  names(seqs) <- chrs
  Biostrings::writeXStringSet(seqs, fa)
  rm(seqs); gc()
  message("  Building bowtie index ...")
  Rbowtie::bowtie_build(fa, outdir = idx_dir, prefix = idx_pref, force = TRUE)
  length(Sys.glob(paste0(index_prefix, "*.ebwt"))) > 0
}

for (key in species_keys) {
  reg <- SPECIES_REGISTRY[[key]]; if (is.null(reg)) next
  idx <- reg$bowtie_index
  if (length(Sys.glob(paste0(idx, "*.ebwt"))) > 0) {
    message("  OK: ", idx); note(paste0("bowtie:", key), TRUE, idx)
  } else if (BUILD_BOWTIE) {
    ok <- tryCatch(build_bowtie_from_bsgenome(reg$bsgenome_pkg, idx),
                   error = function(e) { message("  build failed: ", e$message); FALSE })
    note(paste0("bowtie:", key), ok, idx)
  } else {
    message("  MISSING: ", idx,
            "  (copy a prebuilt index here, or re-run with --build-bowtie)")
    note(paste0("bowtie:", key), FALSE, paste0("missing: ", idx))
  }
}

# -----------------------------------------------------------------------------
# 6. Combined DeepHF + RuleSet3 conda environment (on-target scoring)
# -----------------------------------------------------------------------------
# rankSpacers' default SpCas9 ranking needs BOTH score_deephf AND score_ruleset3,
# but reticulate allows only ONE conda env per R session. So we build a single
# COMBINED env containing both models' dependencies (they're compatible: both
# pin python=3.8 / biopython=1.78). Point config.R$params$conda_env at it.
COMBINED_ENV <- "crispr-combined-env"

# Locate a conda binary even if it's not on the Rscript PATH (common on macOS)
find_conda <- function() {
  for (p in c(Sys.which("conda"), Sys.which("mamba"),
              path.expand(c("~/miniconda3/bin/conda", "~/miniforge3/bin/conda",
                            "~/anaconda3/bin/conda", "~/mambaforge/bin/conda")),
              "/opt/homebrew/bin/conda", "/opt/miniconda3/bin/conda")) {
    if (nzchar(p) && file.exists(p)) return(p)
  }
  ""
}

cat("\n=== [6/7] Combined DeepHF + RuleSet3 conda env ===\n")
if (SKIP_CONDA) {
  message("  --skip-conda set; skipping.")
  note("conda-env", NA, "skipped")
} else {
  conda <- find_conda()
  pyd   <- if (have("crisprScore")) system.file("python", package = "crisprScore") else ""
  deephf_local <- file.path(pyd, "deephf")

  if (!nzchar(conda)) {
    message("  conda NOT found from this R process (it may still be installed —")
    message("  Rscript often lacks conda on its PATH). Check in your TERMINAL:")
    message("      conda --version    &&    conda info --base")
    message("  If conda is installed: build the env manually (README section")
    message("  'If the conda step (6/7) fails' -> step 4). If not installed:")
    message("      https://github.com/conda-forge/miniforge")
    note("conda-env", FALSE, "conda not found from R — see README troubleshooting")
  } else if (!nzchar(pyd) || !dir.exists(deephf_local)) {
    message("  crisprScore python sources not found — is crisprScore installed?")
    note("conda-env", FALSE, "crisprScore python dir missing")
  } else {
    # Already built?
    existing <- tryCatch(system2(conda, c("env", "list"), stdout = TRUE), error = function(e) "")
    if (any(grepl(paste0("(^|/)", COMBINED_ENV, "( |$|/)"), existing)) ||
        any(grepl(COMBINED_ENV, existing, fixed = TRUE))) {
      message("  '", COMBINED_ENV, "' already exists — skipping build.")
      note("conda-env", TRUE, COMBINED_ENV)
    } else {
      # Write the merged environment file (absolute path to DeepHF local package)
      yml <- file.path(ROOT, "crispr-combined-env.yml")
      writeLines(c(
        paste0("name: ", COMBINED_ENV),
        "channels:",
        "  - conda-forge",
        "dependencies:",
        "  - python=3.8",
        "  - pandas=1.3.5",
        "  - scikit-learn=1.0.2",
        "  - biopython=1.78",
        "  - lightgbm=3.2.1",
        "  - h5py",
        "  - dotmap",
        "  - gpy",
        "  - viennarna",
        "  - matplotlib",
        "  - pip",
        "  - pip:",
        "    - tensorflow",
        "    - Theano",
        "    - sglearn==1.2.5",
        "    - rs3",
        paste0("    - ", deephf_local)
      ), yml)
      message("  Wrote merged env file: ", yml)
      message("  Building '", COMBINED_ENV, "' (TensorFlow + RuleSet3; takes a few min)...")
      rc <- tryCatch(system2(conda, c("env", "create", "-f", shQuote(yml))),
                     error = function(e) { message("  ", e$message); 1L })
      ok <- identical(rc, 0L)
      note("conda-env", ok,
           if (ok) COMBINED_ENV else "build failed — see README troubleshooting (step 6)")
      if (ok) {
        message("  Built. Now set params$conda_env in config.R to the env path:")
        message("      ", conda, " env list   # copy the crispr-combined-env path")
        message("  Then RESTART R before running the pipeline.")
      } else {
        message("  Build did not complete. Try it by hand from your terminal —")
        message("  README section 'If the conda step (6/7) fails' -> step 4.")
      }
    }
  }
}

# -----------------------------------------------------------------------------
# 7. ~/.Rprofile reticulate option (required by crisprScore)
# -----------------------------------------------------------------------------
cat("\n=== [7/7] ~/.Rprofile reticulate option ===\n")
rp   <- file.path(path.expand("~"), ".Rprofile")
line <- "options(reticulate.useImportHook = FALSE)"
existing <- if (file.exists(rp)) readLines(rp, warn = FALSE) else character()
if (!any(grepl("reticulate.useImportHook", existing))) {
  cat(line, file = rp, append = TRUE, sep = "\n")
  message("  Added: ", line, "  -> ", rp)
} else message("  Already present in ~/.Rprofile")
note("rprofile", TRUE)

# -----------------------------------------------------------------------------
# Summary
# -----------------------------------------------------------------------------
cat("\n===========================================================\n")
cat(" SETUP SUMMARY\n")
cat("===========================================================\n")
for (nm in names(status)) {
  s <- status[[nm]]
  mark <- if (is.na(s$ok)) "—  " else if (isTRUE(s$ok)) "OK " else "XX "
  cat(sprintf("  [%s] %-18s %s\n", mark, nm, s$msg))
}
failed <- names(Filter(function(s) isFALSE(s$ok), status))
cat("-----------------------------------------------------------\n")
if (length(failed) == 0) {
  cat(" All set. Next:  Rscript run_pipeline.R config.R\n")
} else {
  cat(" Needs attention:", paste(failed, collapse = ", "), "\n")
  cat(" See messages above. Conda/bowtie steps can be re-run any time.\n")
}
cat("===========================================================\n")
