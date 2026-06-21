# =============================================================================
# design_functions.R — core gRNA design logic (species-agnostic)
# =============================================================================
# One generalized version of the designTopSpacers_*() functions from the
# original surfaceome pipeline. Species-specific references are passed in via
# the `sp` object (see R/species_config.R); design behaviour is controlled by
# the `params` list (see config.R -> params).
# =============================================================================


# -----------------------------------------------------------------------------
# default_params() — design defaults (match the original surfaceome library)
# -----------------------------------------------------------------------------
default_params <- function() {
  list(
    guides_per_gene  = 6,
    min_percent_cds  = 5,                          # avoid the immediate post-ATG re-initiation zone
    max_percent_cds  = 40,
    unique_match_col = "n0",                       # "n0" (genome-wide) or "n0_c" (CDS)
    n_mismatches     = 2,
    # NOTE: "deepspcas9"/"azimuth" (Python 2) were removed from crisprScore and
    # no longer run on any current install. "deephf" is the recommended model
    # (needs a miniforge conda env; see README). ruleset1/crisprscan/crisprater
    # are pure-R and need no Python.
    ontarget_methods = c("deephf"),
    conda_env        = NULL,                        # path to DeepHF/RuleSet3 conda env
    require_cut_cds  = TRUE,
    save_plots       = TRUE
  )
}

# Merge user params over defaults (so a partial params list still works)
merge_params <- function(user = list()) {
  p <- default_params()
  for (nm in names(user)) p[[nm]] <- user[[nm]]
  # Coerce to the expected forms (robust to list/scalar inputs)
  p$ontarget_methods <- as.character(unlist(p$ontarget_methods))
  p$guides_per_gene  <- as.integer(p$guides_per_gene)
  p$min_percent_cds  <- as.numeric(p$min_percent_cds %||% 0)
  p$max_percent_cds  <- as.numeric(p$max_percent_cds)
  p$n_mismatches     <- as.integer(p$n_mismatches)
  p$require_cut_cds  <- isTRUE(p$require_cut_cds)
  p$save_plots       <- isTRUE(p$save_plots)
  # conda_env may be NULL, a single path, or a named list (per scoring method).
  # Normalise an empty/blank single path to NULL.
  if (is.character(p$conda_env) && length(p$conda_env) == 1 &&
      (is.na(p$conda_env) || !nzchar(p$conda_env))) p$conda_env <- NULL
  p
}


# -----------------------------------------------------------------------------
# ensure_rank() — guarantee a usable 'rank' column on a GuideSet
# -----------------------------------------------------------------------------
# crisprDesign::rankSpacers() builds its recommended SpCas9 ranking from a
# composite of the on-target ML scores (DeepHF + DeepSpCas9). DeepSpCas9 was
# removed from crisprScore, so DeepHF alone now drives it — that still works.
# But if NO ML on-target score is available (pure-R methods only), rankSpacers
# produces no 'rank', which breaks the top-N selection. This fallback then
# builds a rank from whatever scores ARE present:
#   primary  : mean of available on-target scores (higher = better)
#   tie-break: off-target specificity (CFD, higher = more specific)
# It is a reasonable substitute, NOT identical to the crisprVerse-recommended
# DeepHF ranking — prefer DeepHF when you can build the conda env.
# -----------------------------------------------------------------------------
ensure_rank <- function(gs) {
  if ("rank" %in% names(mcols(gs)) && !all(is.na(gs$rank))) return(gs)

  on_cols <- intersect(c("score_deephf", "score_deepspcas9", "score_ruleset3",
                         "score_ruleset1", "score_crisprscan", "score_crisprater"),
                       names(mcols(gs)))
  if (length(on_cols) > 0) {
    message("  computing fallback rank from: ", paste(on_cols, collapse = ", "),
            " (+ CFD tie-break)")
  } else {
    message("  computing fallback rank (no on-target score available)")
  }
  comp_on <- if (length(on_cols) > 0) {
    rowMeans(as.data.frame(mcols(gs)[, on_cols, drop = FALSE]), na.rm = TRUE)
  } else rep(0, length(gs))
  comp_on[is.nan(comp_on)] <- 0

  spec <- if ("score_cfd" %in% names(mcols(gs))) gs$score_cfd else rep(0, length(gs))
  spec[is.na(spec)] <- 0

  ord <- order(-comp_on, -spec)           # rank 1 = best
  rnk <- integer(length(gs))
  rnk[ord] <- seq_along(ord)
  gs$rank <- rnk
  gs
}


# -----------------------------------------------------------------------------
# add_ontarget_scores() — call addOnTargetScores, forwarding a conda env if the
# installed crisprDesign supports it and the user supplied one.
# -----------------------------------------------------------------------------
add_ontarget_scores <- function(gs, methods, conda_env = NULL) {
  # Different Python models (DeepHF, RuleSet3) need DIFFERENT conda envs, and
  # addOnTargetScores takes a single condaEnv. So score one method at a time,
  # each with its own env. `conda_env` may be:
  #   NULL          -> no env passed (pure-R methods)
  #   a path string -> used for every Python method
  #   a named list  -> per-method paths, e.g. list(deephf=..., ruleset3=...)
  env_for <- function(m) {
    if (is.null(conda_env)) return(NULL)
    if (is.list(conda_env)) return(conda_env[[m]])   # NULL if not listed
    conda_env                                          # single shared path
  }

  for (m in methods) {
    env  <- env_for(m)
    if (is.null(env)) {
      gs <- do.call(addOnTargetScores, list(gs, methods = m))
    } else {
      gs <- tryCatch(
        do.call(addOnTargetScores, list(gs, methods = m, condaEnv = env)),
        error = function(e) {
          if (grepl("unused argument|condaEnv", e$message)) {
            message("  (addOnTargetScores did not accept condaEnv for ", m,
                    "; relying on active reticulate env)")
            do.call(addOnTargetScores, list(gs, methods = m))
          } else stop(e)
        })
    }
  }
  gs
}


# -----------------------------------------------------------------------------
# select_guides_progressive() — fill the per-gene quota by relaxing filters
# -----------------------------------------------------------------------------
# Picks up to `guides_per_gene` guides using a tiered strategy. Tiers are
# nested, so each tier only ADDS guides the stricter tiers couldn't supply,
# always taking the best by `rank` first:
#
#   Tier 1 (strict)  : cut_cds  &  percentCDS < max  &  <unique_match_col> == 1
#                      (default unique col = n0: unique perfect match in genome)
#   Tier 2 (relax to CDS-level uniqueness):
#                      cut_cds  &  percentCDS < max  &  n0_c == 1
#                      (rescues genes whose only "off-targets" are non-coding,
#                       e.g. pseudogenes/paralogs — like Kras)
#   Tier 3 (drop CDS filter):
#                      n0_c == 1, ignoring cut_cds / percentCDS, top-ranked
#
# Returns list(idx = integer positions in `processed`,
#              tier = named vector of tier number per selected spacer_id),
# or NULL if nothing at all qualifies.
# -----------------------------------------------------------------------------
select_guides_progressive <- function(processed, gene_anno, gene, params) {
  n    <- length(processed)
  need <- params$guides_per_gene
  mc   <- mcols(processed)
  rnk  <- processed$rank

  # cut_cds membership (by base spacer id) for THIS gene
  if (isTRUE(params$require_cut_cds)) {
    cds_ids  <- gene_anno$spacer_id[gene_anno$cut_cds == TRUE &
                                      gene_anno$gene_symbol == gene]
    cds_base <- unique(gsub("\\..*", "", cds_ids))
    cut_ok   <- gsub("\\..*", "", names(processed)) %in% cds_base
  } else cut_ok <- rep(TRUE, n)

  pcds_ok <- processed$percentCDS >= (params$min_percent_cds %||% 0) &
             processed$percentCDS <  params$max_percent_cds
  pcds_ok[is.na(pcds_ok)] <- FALSE

  uniq <- function(col) {
    if (!col %in% names(mc)) return(rep(FALSE, n))
    v <- mc[[col]] == 1; v[is.na(v)] <- FALSE; v
  }
  tier1_col <- params$unique_match_col %||% "n0"
  u1  <- uniq(tier1_col)                       # genome-wide unique perfect match
  uc  <- if ("n0_c" %in% names(mc)) uniq("n0_c") else u1  # CDS-level uniqueness

  tiers <- list(
    which(cut_ok & pcds_ok & u1),   # Tier 1
    which(cut_ok & pcds_ok & uc),   # Tier 2
    which(uc)                       # Tier 3
  )

  chosen <- integer(0); tier_of <- integer(0)
  for (t in seq_along(tiers)) {
    pool <- setdiff(tiers[[t]], chosen)
    pool <- pool[order(rnk[pool])]
    if (length(pool)) {
      chosen  <- c(chosen, pool)
      tier_of <- c(tier_of, rep(t, length(pool)))
    }
    if (length(chosen) >= need) break
  }
  if (length(chosen) == 0) return(NULL)

  keep <- seq_len(min(need, length(chosen)))
  idx  <- chosen[keep]
  list(idx = idx, tier = setNames(tier_of[keep], names(processed)[idx]))
}


`%||%` <- function(a, b) if (is.null(a) || length(a) == 0 || is.na(a[1])) b else a


# -----------------------------------------------------------------------------
# get_best_transcript() — pick the most complete CDS transcript for a gene
# -----------------------------------------------------------------------------
# Used when the user does not supply a transcript. Strategy (from the
# human_celltypes pipeline): the transcript annotated with the most CDS
# regions is the best proxy for the canonical / most complete isoform.
# Returns NA_character_ if the gene is not in the txObject.
# -----------------------------------------------------------------------------
get_best_transcript <- function(gene, txObject) {
  tryCatch({
    gr <- queryTxObject(txObject    = txObject,
                        featureType = "cds",
                        queryColumn = "gene_symbol",
                        queryValue  = gene)
    if (length(gr) == 0) return(NA_character_)
    tx_counts <- sort(table(gr$tx_id), decreasing = TRUE)
    names(tx_counts)[1]
  }, error = function(e) {
    message("  transcript lookup failed for ", gene, ": ", e$message)
    NA_character_
  })
}


# -----------------------------------------------------------------------------
# design_guides_for_gene() — design top guides for one (gene, transcript)
# -----------------------------------------------------------------------------
# Returns a tidy data.frame of the selected guides, or NULL if the gene fails
# (no CDS, no spacers, or nothing passes the quality filters).
# -----------------------------------------------------------------------------
design_guides_for_gene <- function(gene, transcript, sp, params = default_params()) {
  tryCatch({

    # 1. Query CDS features for this gene -------------------------------------
    gr <- queryTxObject(txObject    = sp$txObject,
                        featureType = "cds",
                        queryColumn = "gene_symbol",
                        queryValue  = gene)
    if (length(gr) == 0) {
      message("[SKIP] no CDS features: ", gene, " (", transcript, ")"); return(NULL)
    }

    # 2. Restrict to the chosen transcript ------------------------------------
    gr <- gr[gr$tx_id == transcript]
    if (length(gr) == 0) {
      message("[SKIP] transcript not found: ", transcript, " for ", gene); return(NULL)
    }

    # 3. Find all spacers in the CDS ------------------------------------------
    guideSet <- findSpacers(gr,
                            bsgenome      = sp$bsgenome,
                            crisprNuclease = sp$nuclease)
    if (length(guideSet) == 0) {
      message("[SKIP] no spacers: ", gene, " (", transcript, ")"); return(NULL)
    }

    # 4. Full annotation pipeline ---------------------------------------------
    processed <- tryCatch({
      gs <- guideSet |>
        addSequenceFeatures() |>
        addSpacerAlignments(
          aligner        = "bowtie",
          aligner_index  = sp$bowtie_index,
          bsgenome       = sp$bsgenome,
          n_mismatches   = params$n_mismatches,
          txObject       = sp$txObject,
          all_alignments = FALSE      # cap bowtie output -> avoids RAM blow-ups
        ) |>                          # on highly repetitive guides
        removeRepeats(gr.repeats = sp$grRepeats) |>
        addOffTargetScores()          # CFD/MIT — pure R, no Python needed

      # On-target scores (DeepHF/RuleSet3 may need a conda env on Apple Silicon)
      gs <- add_ontarget_scores(gs, params$ontarget_methods, params$conda_env)

      gs <- gs |>
        addRestrictionEnzymes() |>
        addGeneAnnotation(txObject = sp$txObject)

      # TSS annotation is optional (only if the species has a TSS object)
      if (!is.null(sp$tssObject)) {
        gs <- tryCatch(addTssAnnotation(gs, tssObject = sp$tssObject),
                       error = function(e) { message("  TSS step skipped: ", e$message); gs })
      }

      # rankSpacers builds its composite from the on-target ML scores. If no
      # ML score is present (pure-R methods only) it can fail or leave no
      # 'rank' column — ensure_rank() guarantees a usable ranking either way.
      gs <- tryCatch(rankSpacers(gs, tx_id = transcript),
                     error = function(e) {
                       message("  rankSpacers failed (", e$message,
                               ") — using fallback rank"); gs })
      gs <- ensure_rank(gs)
      addIsoformAnnotation(gs, tx_id = transcript)
    }, error = function(e) {
      message("[ERROR] annotation pipeline failed for ", gene, ": ", e$message); NULL
    })
    if (is.null(processed)) return(NULL)

    # 5. Select guides via the progressive (tiered) filter --------------------
    #    Tier 1: cut_cds & percentCDS<max & unique perfect match (n0==1)
    #    Tier 2: relax to CDS-level uniqueness (n0_c==1)
    #    Tier 3: drop the CDS filter, take top-ranked, to fill the quota
    gene_anno <- as.data.frame(geneAnnotation(processed))
    gene_anno$spacer_id <- rownames(gene_anno)

    sel <- select_guides_progressive(processed, gene_anno, gene, params)
    if (is.null(sel) || length(sel$idx) == 0) {
      message("[FAIL] no guides for ", gene, " even after relaxing filters"); return(NULL)
    }
    if (length(sel$idx) < params$guides_per_gene) {
      message("  note: ", gene, " filled ", length(sel$idx), "/",
              params$guides_per_gene, " guides (max tier used: ", max(sel$tier), ")")
    }
    top_spacers <- processed[sel$idx]

    # 6. Assemble the results data.frame --------------------------------------
    df <- build_guide_df(top_spacers, processed, gene_anno, gene, transcript, sp,
                         tier_by_id = sel$tier)

    # 8. Optional per-gene guide plot -----------------------------------------
    if (isTRUE(params$save_plots) && !is.null(sp$plot_dir)) {
      save_guide_plot(processed[names(top_spacers)], gene, transcript, sp)
    }

    message("[OK] ", gene, " (", sp$key, ") — ", nrow(df), " guides")
    df

  }, error = function(e) {
    message("[FATAL] ", gene, ": ", e$message); NULL
  })
}


# -----------------------------------------------------------------------------
# build_guide_df() — turn a selected GuideSet into a tidy data.frame
# -----------------------------------------------------------------------------
build_guide_df <- function(top_spacers, processed, gene_anno, gene, transcript, sp,
                           tier_by_id = NULL) {

  top_names <- names(top_spacers)
  top_base  <- gsub("\\..*", "", top_names)

  # Gene-annotation summary for the selected guides (deduplicated by base id)
  anno_cols <- c("protein_id", "exon_id", "aminoAcidIndex", "cut_cds",
                 "cut_fiveUTRs", "cut_threeUTRs", "cut_introns", "downstreamATG",
                 "percentTx", "nIsoforms", "totalIsoforms")
  anno_cols <- intersect(anno_cols, names(gene_anno))

  top_anno <- gene_anno[gsub("\\..*", "", gene_anno$spacer_id) %in% top_base, , drop = FALSE]
  top_anno$spacer_base <- gsub("\\..*", "", top_anno$spacer_id)
  anno_summary <- top_anno[!duplicated(top_anno$spacer_base),
                           c("spacer_base", anno_cols), drop = FALSE]

  df <- data.frame(
    species     = sp$key,
    gene        = gene,
    transcript  = transcript,
    spacer_id   = top_names,
    chr         = as.character(GenomeInfoDb::seqnames(top_spacers)),
    start       = BiocGenerics::start(top_spacers),
    end         = BiocGenerics::end(top_spacers),
    strand      = as.character(BiocGenerics::strand(top_spacers)),
    protospacer = as.character(top_spacers$protospacer),
    pam         = as.character(top_spacers$pam),
    pam_site    = top_spacers$pam_site,
    cut_site    = top_spacers$cut_site,
    region      = top_spacers$region,
    percentCDS  = top_spacers$percentCDS,
    stringsAsFactors = FALSE
  )

  # Merge in the gene-annotation summary
  df$spacer_base <- gsub("\\..*", "", df$spacer_id)
  df <- merge(df, anno_summary, by = "spacer_base", all.x = TRUE)
  df$spacer_base <- NULL

  # Scores + off-target counts (whatever is present on the object)
  score_cols <- c("score_deephf", "score_ruleset3", "score_ruleset1",
                  "score_crisprscan", "score_crisprater", "score_deepspcas9",
                  "score_cfd", "score_mit",
                  "n0", "n1", "n2", "n0_c", "n1_c", "n2_c", "inRepeats")
  for (col in score_cols) {
    df[[col]] <- if (col %in% names(mcols(top_spacers))) mcols(top_spacers)[[col]] else NA
  }

  # Which selection tier supplied each guide (1=strict, 2=CDS-unique, 3=relaxed)
  if (!is.null(tier_by_id)) df$selection_tier <- unname(tier_by_id[df$spacer_id])

  # Original rank within the full (unfiltered) guideSet
  df$original_rank <- processed$rank[match(df$spacer_id, names(processed))]

  # Isoform annotation
  iso_cols <- c("percentCodingIsoforms", "isCommonCodingExon", "score_cds")
  for (col in iso_cols) {
    df[[col]] <- if (col %in% names(mcols(top_spacers))) {
      mcols(top_spacers)[[col]]
    } else {
      if (col == "isCommonCodingExon") FALSE else NA
    }
  }

  df <- df[order(df$original_rank), , drop = FALSE]
  rownames(df) <- NULL
  df
}


# -----------------------------------------------------------------------------
# save_guide_plot() — per-gene guide plot PDF (crisprViz)
# -----------------------------------------------------------------------------
save_guide_plot <- function(candidate_guides, gene, transcript, sp) {
  tryCatch({
    if (!dir.exists(sp$plot_dir)) dir.create(sp$plot_dir, recursive = TRUE)
    plot_file <- file.path(sp$plot_dir, paste0(gene, "_", transcript, "_guidePlot.pdf"))

    # Use whichever on-target score is actually present (preference order)
    score_pref <- c("score_deephf", "score_ruleset3", "score_ruleset1",
                    "score_crisprscan", "score_crisprater")
    score_col  <- intersect(score_pref, names(mcols(candidate_guides)))[1]

    # Frame the window to span ALL selected guides (+ margin) so none are
    # clipped — the tiered selection can spread guides across the gene.
    margin <- 200
    from   <- min(BiocGenerics::start(candidate_guides)) - margin
    to     <- max(BiocGenerics::end(candidate_guides))   + margin

    pdf(plot_file, width = 12, height = 8)
    on.exit(dev.off(), add = TRUE)
    plot_args <- list(candidate_guides,
                      geneModel  = sp$txObject,
                      targetGene = gene,
                      from       = from,
                      to         = to)
    if (!is.na(score_col)) plot_args$onTargetScore <- score_col
    print(do.call(plotGuideSet, plot_args))
  }, error = function(e) message("  plot failed for ", gene, ": ", e$message))
}
