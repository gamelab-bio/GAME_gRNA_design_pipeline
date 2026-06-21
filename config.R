# =============================================================================
# GAME gRNA design pipeline — run configuration
# =============================================================================
# Edit the values below, then run:   Rscript run_pipeline.R config.R
# This is plain R: NULL means "unset", TRUE/FALSE are logicals, c(...) is a vector.
# =============================================================================

config <- list(

  # --- What to design --------------------------------------------------------
  species = "mouse",                    # "human" or "mouse" (see R/species_config.R)

  genes_file        = "data/example_genes.csv",  # your gene list (.txt / .csv / .tsv)
  gene_column       = "gene",           # CSV: column holding gene symbols (NULL for .txt)
  transcript_column = NULL,             # CSV: optional column of Ensembl transcript IDs.
                                        #   NULL -> auto-pick the best transcript per gene.

  # Optional override of the bowtie index prefix. NULL -> species default
  # from R/species_config.R (e.g. "bowtie_index_mm_mm10/mm10").
  bowtie_index = NULL,

  # --- Where results go ------------------------------------------------------
  output_dir = "results",               # all CSVs, plots and QC are written here

  # --- Design parameters (defaults match the original surfaceome library) ----
  params = list(
    guides_per_gene  = 6,               # max guides returned per gene
    min_percent_cds  = 5,               # skip the first 5% of CDS (post-ATG re-initiation zone)
    max_percent_cds  = 40,              # keep guides cutting before 40% of the CDS
    unique_match_col = "n0",            # one perfect genome match: "n0" or "n0_c"
    n_mismatches     = 2,               # bowtie off-target search tolerance

    # crisprScore on-target models used DURING design. This crisprDesign builds
    # its default rankSpacers ranking from BOTH score_deephf AND score_ruleset3,
    # so we compute both. They run in ONE combined conda env (built from both
    # *-env.yml files) so reticulate's single-env-per-session limit is satisfied
    # and rankSpacers gets the genuine composite ranking.
    # Pure-R, no-Python options: "ruleset1", "crisprscan", "crisprater".
    ontarget_methods = c("deephf", "ruleset3"),

    # conda_env: a single path is used for ALL Python methods. Point this at the
    # combined env that contains both DeepHF and RuleSet3 dependencies.
    conda_env = "/Users/canozcan/miniconda3/envs/crispr-combined-env",

    require_cut_cds  = TRUE,            # guide must cut within the coding sequence
    save_plots       = TRUE            # write a per-gene guide plot PDF
  ),

  # --- Compute ---------------------------------------------------------------
  batch_size = 25,                      # genes per batch (results saved after each batch)
  workers    = 2                        # parallel cores (raise on bigger machines)
)
