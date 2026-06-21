# =============================================================================
# qc.R — quality-control plots + summary for a finished library
# =============================================================================
# Generalized from the original 14-final_qc.R. Reads the combined successful
# designs and writes PNG plots + summary CSVs into <out_dir>/QC/.
# =============================================================================

run_qc <- function(successful, out_dir = "results", targets = NULL) {

  suppressPackageStartupMessages({
    library(ggplot2)
    library(dplyr)
    library(tidyr)
  })

  # Accept either a data.frame or a path to the combined CSV
  if (is.character(successful)) successful <- read.csv(successful, stringsAsFactors = FALSE)
  if (is.null(successful) || nrow(successful) == 0) {
    message("QC: no successful designs to summarise."); return(invisible(NULL))
  }

  qc_dir <- file.path(out_dir, "QC")
  if (!dir.exists(qc_dir)) dir.create(qc_dir, recursive = TRUE)

  score_cols <- intersect(c("score_deephf", "score_ruleset3", "score_deepspcas9",
                            "score_cfd", "score_mit"),
                          names(successful))

  # --- 1. Guides per gene ----------------------------------------------------
  gpg <- successful %>% group_by(gene) %>% summarise(guide_count = n(), .groups = "drop")

  ggsave(file.path(qc_dir, "guides_per_gene.pdf"),
         ggplot(gpg, aes(guide_count)) +
           geom_histogram(binwidth = 1, fill = "steelblue", alpha = 0.8) +
           labs(title = "Guides per gene", x = "Guides per gene", y = "Number of genes") +
           theme_minimal(),
         width = 7, height = 5)

  # --- 2. On/off-target score distributions ----------------------------------
  if (length(score_cols) > 0) {
    score_long <- successful %>%
      select(all_of(score_cols)) %>%
      pivot_longer(everything(), names_to = "score_type", values_to = "score") %>%
      filter(!is.na(score))
    ggsave(file.path(qc_dir, "score_distributions.pdf"),
           ggplot(score_long, aes(score, fill = score_type)) +
             geom_density(alpha = 0.5) +
             facet_wrap(~score_type, scales = "free") +
             labs(title = "gRNA efficiency / specificity scores", x = "Score", y = "Density") +
             theme_minimal() + theme(legend.position = "none"),
           width = 8, height = 6)
  }

  # --- 3. Position within CDS ------------------------------------------------
  if ("percentCDS" %in% names(successful)) {
    ggsave(file.path(qc_dir, "percentCDS_distribution.pdf"),
           ggplot(successful, aes(percentCDS)) +
             geom_histogram(binwidth = 5, fill = "darkgreen", alpha = 0.8) +
             labs(title = "Guide position within CDS", x = "% along CDS", y = "Guides") +
             theme_minimal(),
           width = 7, height = 5)
  }

  # --- 4. Targeted region breakdown ------------------------------------------
  if ("region" %in% names(successful)) {
    region_tab <- successful %>%
      count(region, name = "count") %>%
      mutate(percentage = round(count / sum(count) * 100, 1)) %>%
      arrange(desc(count))
    write.csv(region_tab, file.path(qc_dir, "region_breakdown.csv"), row.names = FALSE)
    ggsave(file.path(qc_dir, "region_breakdown.pdf"),
           ggplot(region_tab, aes(reorder(region, count), count)) +
             geom_col(fill = "darkorange", alpha = 0.85) + coord_flip() +
             labs(title = "Guides by targeted region", x = NULL, y = "Guides") +
             theme_minimal(),
           width = 7, height = 5)
  }

  # --- 5. Score correlation (only where there's enough data) -----------------
  usable <- score_cols[vapply(score_cols,
                              function(c) sum(!is.na(successful[[c]])) >= 2, logical(1))]
  if (length(usable) >= 2) {
    cmat <- tryCatch(cor(successful[, usable], use = "pairwise.complete.obs"),
                     error = function(e) NULL)
    if (!is.null(cmat) && !all(is.na(cmat))) {
      write.csv(round(cmat, 3), file.path(qc_dir, "score_correlations.csv"))
    } else {
      message("QC: not enough overlapping score data for correlations — skipped.")
    }
  } else {
    message("QC: fewer than 2 populated score columns — skipping correlations.")
  }

  # --- 6. Summary table ------------------------------------------------------
  n_genes  <- length(unique(successful$gene))
  n_guides <- nrow(successful)
  summary_tbl <- data.frame(
    Metric = c("Total genes with guides", "Total guides", "Mean guides/gene",
               "Median guides/gene", "Genes with 1 guide",
               "Genes with 2-5 guides", "Genes with 6+ guides",
               "Guides in repeats", "Mean deepHF score", "Mean CFD (off-target)"),
    Value = c(
      n_genes, n_guides,
      round(mean(gpg$guide_count), 2),
      median(gpg$guide_count),
      sum(gpg$guide_count == 1),
      sum(gpg$guide_count >= 2 & gpg$guide_count <= 5),
      sum(gpg$guide_count >= 6),
      if ("inRepeats" %in% names(successful)) sum(successful$inRepeats, na.rm = TRUE) else NA,
      if ("score_deephf" %in% names(successful)) round(mean(successful$score_deephf, na.rm = TRUE), 3) else NA,
      if ("score_cfd" %in% names(successful)) round(mean(successful$score_cfd, na.rm = TRUE), 3) else NA
    )
  )

  # Library coverage vs requested targets, if provided
  if (!is.null(targets)) {
    covered <- length(intersect(unique(successful$gene), unique(targets$gene)))
    summary_tbl <- rbind(summary_tbl, data.frame(
      Metric = c("Requested genes", "Coverage (%)"),
      Value  = c(nrow(targets), round(covered / nrow(targets) * 100, 1))
    ))
  }

  write.csv(summary_tbl, file.path(qc_dir, "library_summary.csv"), row.names = FALSE)

  cat("\n=== LIBRARY QC SUMMARY ===\n")
  print(summary_tbl, row.names = FALSE)
  cat("\nQC plots + tables written to:", qc_dir, "\n")

  invisible(summary_tbl)
}
