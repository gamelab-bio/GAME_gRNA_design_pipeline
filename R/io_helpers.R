# =============================================================================
# io_helpers.R — gene-list reading + resumable parallel batch design
# =============================================================================

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || is.na(a[1])) b else a

# Read a CSV, returning an empty data.frame for missing / empty / unreadable files
safe_read_csv <- function(path) {
  if (!file.exists(path) || file.info(path)$size == 0) return(data.frame())
  tryCatch({
    df <- read.csv(path, stringsAsFactors = FALSE)
    if (nrow(df) == 0) data.frame() else df
  }, error = function(e) data.frame())
}


# -----------------------------------------------------------------------------
# read_targets() — load a gene list (.txt or .csv) into a (gene, transcript) df
# -----------------------------------------------------------------------------
#   path        : path to .txt (one gene/line) or .csv
#   sp          : species config (used to auto-pick transcripts when missing)
#   gene_col    : CSV column with gene symbols (default "gene"; auto-guessed if absent)
#   tx_col      : CSV column with Ensembl transcript IDs (optional; NULL -> auto-pick)
# -----------------------------------------------------------------------------
read_targets <- function(path, sp, gene_col = "gene", tx_col = NULL) {

  if (!file.exists(path)) stop("Gene file not found: ", path)
  ext <- tolower(tools::file_ext(path))

  if (ext == "txt") {
    lines <- readLines(path, warn = FALSE)
    genes <- trimws(lines)
    genes <- genes[genes != "" & !grepl("^#", genes)]
    df <- data.frame(gene = unique(genes), transcript = NA_character_,
                     stringsAsFactors = FALSE)

  } else if (ext %in% c("csv", "tsv")) {
    sep <- if (ext == "tsv") "\t" else ","
    raw <- read.delim(path, sep = sep, stringsAsFactors = FALSE, check.names = FALSE)

    # Resolve the gene column
    if (!is.null(gene_col) && gene_col %in% names(raw)) {
      gcol <- gene_col
    } else {
      guesses <- c("gene", "gene_symbol", "symbol", "mouse_gene_id",
                   "human_gene", "gene_name")
      gcol <- intersect(tolower(guesses), tolower(names(raw)))[1]
      gcol <- names(raw)[match(gcol, tolower(names(raw)))]
      if (is.na(gcol)) gcol <- names(raw)[1]   # fall back to first column
      message("  Using gene column: '", gcol, "'")
    }

    df <- data.frame(gene = trimws(as.character(raw[[gcol]])), stringsAsFactors = FALSE)
    df$transcript <- if (!is.null(tx_col) && tx_col %in% names(raw)) {
      trimws(as.character(raw[[tx_col]]))
    } else NA_character_

    df <- df[df$gene != "" & !is.na(df$gene), , drop = FALSE]
    df <- df[!duplicated(df$gene), , drop = FALSE]

  } else {
    stop("Unsupported file type '.", ext, "'. Use .txt, .csv or .tsv.")
  }

  # Auto-pick transcripts for any gene missing one
  need <- is.na(df$transcript) | df$transcript == ""
  if (any(need)) {
    message("Selecting best transcript for ", sum(need), " gene(s) from ",
            sp$label, " gene models ...")
    df$transcript[need] <- vapply(df$gene[need], get_best_transcript,
                                  character(1), txObject = sp$txObject)
  }

  dropped <- df[is.na(df$transcript), , drop = FALSE]
  if (nrow(dropped) > 0) {
    warning(nrow(dropped), " gene(s) had no transcript in ", sp$label,
            " and will be skipped: ", paste(dropped$gene, collapse = ", "),
            call. = FALSE)
  }
  out <- df[!is.na(df$transcript), , drop = FALSE]
  rownames(out) <- NULL
  message("Targets ready: ", nrow(out), " gene(s) with a transcript.")
  out
}


# -----------------------------------------------------------------------------
# run_design_library() — resumable, parallel, batched design over all targets
# -----------------------------------------------------------------------------
# Mirrors the batching/resume behaviour of the original scripts 7-9:
#   * processes genes in batches of `batch_size`
#   * after each batch, writes per-batch CSVs + refreshes the combined CSVs
#   * on re-run, genes already present in successful/failed outputs are skipped
#     so an interrupted run can simply be restarted.
#
# Outputs (under out_dir):
#   successful_designs_batch_<n>.csv / failed_genes_batch_<n>.csv
#   all_successful_designs.csv       / all_failed_genes.csv
# Returns: list(successful = df, failed = df)
# -----------------------------------------------------------------------------
run_design_library <- function(targets, sp, params,
                               out_dir    = "results",
                               batch_size = 25,
                               workers    = 2) {

  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  sp$plot_dir <- file.path(out_dir, "guide_plots")

  # The gene-model / genome objects are sent to each worker; raise future's
  # default 500 MB global-export cap so large references don't abort the run.
  options(future.globals.maxSize = max(getOption("future.globals.maxSize", 0),
                                       6 * 1024^3))

  succ_path <- file.path(out_dir, "all_successful_designs.csv")
  fail_path <- file.path(out_dir, "all_failed_genes.csv")

  all_successful <- safe_read_csv(succ_path)
  all_failed     <- safe_read_csv(fail_path)

  done_genes <- unique(c(all_successful$gene, all_failed$gene))
  remaining  <- targets[!targets$gene %in% done_genes, , drop = FALSE]

  cat("\n=== LIBRARY DESIGN STATUS ===\n")
  cat("Total target genes :", nrow(targets), "\n")
  cat("Already processed  :", length(done_genes), "\n")
  cat("Remaining to design:", nrow(remaining), "\n\n")

  if (nrow(remaining) == 0) {
    cat("Nothing to do — all genes already processed.\n")
    return(list(successful = all_successful, failed = all_failed))
  }

  total_batches <- ceiling(nrow(remaining) / batch_size)
  next_batch_no <- next_batch_number(out_dir)

  for (b in seq_len(total_batches)) {
    s <- (b - 1) * batch_size + 1
    e <- min(b * batch_size, nrow(remaining))
    batch        <- remaining[s:e, , drop = FALSE]
    batch_no     <- next_batch_no + b - 1

    cat("=== BATCH", batch_no, "(", b, "of", total_batches, ") —",
        nrow(batch), "genes ===\n")
    cat("Genes:", paste(batch$gene, collapse = ", "), "\n")

    # ---- parallel design over the batch ----
    # Explicitly attach crisprVerse + genome packages in each worker so S4
    # methods (findSpacers, addSpacerAlignments, ...) resolve reliably.
    worker_pkgs <- c("crisprBase", "crisprDesign", "crisprDesignData",
                     "crisprViz", "GenomeInfoDb", "BiocGenerics", sp$bsgenome_pkg)
    future::plan(future::multisession, workers = workers)
    res <- furrr::future_map(seq_len(nrow(batch)), function(i) {
      r <- design_guides_for_gene(batch$gene[i], batch$transcript[i], sp, params)
      if (is.null(r)) list(ok = FALSE, gene = batch$gene[i], transcript = batch$transcript[i])
      else            list(ok = TRUE,  data = r)
    }, .options = furrr::furrr_options(seed = TRUE, packages = worker_pkgs))
    future::plan(future::sequential)

    succ <- Filter(function(x)  x$ok, res)
    fail <- Filter(function(x) !x$ok, res)

    succ_df <- if (length(succ) > 0) do.call(rbind, lapply(succ, `[[`, "data")) else NULL
    fail_df <- if (length(fail) > 0) {
      data.frame(gene       = vapply(fail, `[[`, "", "gene"),
                 transcript = vapply(fail, `[[`, "", "transcript"),
                 stringsAsFactors = FALSE)
    } else NULL

    # ---- save per-batch + refresh combined ----
    if (!is.null(succ_df)) {
      write.csv(succ_df, file.path(out_dir, paste0("successful_designs_batch_", batch_no, ".csv")),
                row.names = FALSE)
      all_successful <- unique(rbind_fill(all_successful, succ_df))
    }
    if (!is.null(fail_df)) {
      write.csv(fail_df, file.path(out_dir, paste0("failed_genes_batch_", batch_no, ".csv")),
                row.names = FALSE)
      all_failed <- unique(rbind_fill(all_failed, fail_df))
    }
    write.csv(all_successful, succ_path, row.names = FALSE)
    write.csv(all_failed,     fail_path, row.names = FALSE)

    cat("  batch done — success:", if (!is.null(succ_df)) length(unique(succ_df$gene)) else 0,
        "| fail:", if (!is.null(fail_df)) nrow(fail_df) else 0,
        "| cumulative guides:", nrow(all_successful), "\n\n")
  }

  cat("=== LIBRARY DESIGN COMPLETE ===\n")
  cat("Total guides    :", nrow(all_successful), "\n")
  cat("Genes succeeded :", length(unique(all_successful$gene)), "\n")
  cat("Genes failed    :", nrow(all_failed), "\n")
  cat("Gene success rate:",
      round(length(unique(all_successful$gene)) / nrow(targets) * 100, 1), "%\n\n")

  list(successful = all_successful, failed = all_failed)
}


# -----------------------------------------------------------------------------
# helpers
# -----------------------------------------------------------------------------

# Next batch number based on existing batch files (so resumed runs don't clash)
next_batch_number <- function(out_dir) {
  files <- list.files(out_dir,
                      pattern = "(successful_designs|failed_genes)_batch_\\d+\\.csv",
                      full.names = FALSE)
  if (length(files) == 0) return(1)
  nums <- as.numeric(gsub(".*batch_(\\d+)\\.csv", "\\1", files))
  max(nums, na.rm = TRUE) + 1
}

# rbind two data.frames that may have different columns (union, fill with NA)
rbind_fill <- function(a, b) {
  if (nrow(a) == 0) return(b)
  if (is.null(b) || nrow(b) == 0) return(a)
  cols <- union(names(a), names(b))
  for (c in setdiff(cols, names(a))) a[[c]] <- NA
  for (c in setdiff(cols, names(b))) b[[c]] <- NA
  rbind(a[, cols, drop = FALSE], b[, cols, drop = FALSE])
}
