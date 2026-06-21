# =============================================================================
# species_config.R — species registry + loader
# =============================================================================
# A single place that maps a species key ("human", "mouse", ...) to all the
# reference objects the design pipeline needs:
#   - BSgenome package         (the genome sequence)
#   - txObject                 (gene models, from crisprDesignData)
#   - gr.repeats               (repeat regions to mask, from crisprDesignData)
#   - tssObject                (optional TSS annotation)
#   - bowtie index prefix      (built locally by the user; see README)
#
# TO ADD A NEW SPECIES:
#   1. Install its BSgenome package and build a bowtie index.
#   2. Add an entry to SPECIES_REGISTRY below with the relevant object names.
#      The loader does the rest. Nothing else in the codebase changes.
# =============================================================================

SPECIES_REGISTRY <- list(

  human = list(
    label        = "Homo sapiens",
    genome       = "hg38",
    bsgenome_pkg = "BSgenome.Hsapiens.UCSC.hg38",
    txdb_data    = "txdb_human",        # crisprDesignData (Ensembl v104, hg38)
    repeats_data = "gr.repeats.hg38",   # crisprDesignData
    tss_data     = "tss_human",         # crisprDesignData; NULL to skip TSS step
    bowtie_index = "bowtie_index_hs_hg38/hg38"
  ),

  mouse = list(
    label        = "Mus musculus",
    genome       = "mm10",
    bsgenome_pkg = "BSgenome.Mmusculus.UCSC.mm10",
    txdb_data    = "txdb_mouse",        # crisprDesignData (Ensembl v102, mm10)
    repeats_data = "gr.repeats.mm10",   # crisprDesignData
    tss_data     = "tss_mouse",         # crisprDesignData; NULL to skip TSS step
    bowtie_index = "bowtie_index_mm_mm10/mm10"
  )

  # --- template for a new species ------------------------------------------
  # rat = list(
  #   label        = "Rattus norvegicus",
  #   genome       = "rn6",
  #   bsgenome_pkg = "BSgenome.Rnorvegicus.UCSC.rn6",
  #   txdb_data    = "txdb_rat",
  #   repeats_data = "gr.repeats.rn6",
  #   tss_data     = NULL,
  #   bowtie_index = "bowtie_index_rn_rn6/rn6"
  # )
)


# -----------------------------------------------------------------------------
# load_species_config() — resolve a species key into live R objects
# -----------------------------------------------------------------------------
# Returns a list with everything the design functions need. The heavy data
# objects are loaded once here (not inside the per-gene function), so workers
# inherit them efficiently.
#
#   species         : "human" / "mouse" / ... (case-insensitive)
#   bowtie_index    : optional override of the index prefix; NULL -> registry default
#   nuclease        : crisprBase nuclease object name (default "SpCas9")
# -----------------------------------------------------------------------------
load_species_config <- function(species,
                                bowtie_index = NULL,
                                nuclease     = "SpCas9") {

  key <- tolower(trimws(species))
  if (!key %in% names(SPECIES_REGISTRY)) {
    stop("Unknown species: '", species, "'. Known species: ",
         paste(names(SPECIES_REGISTRY), collapse = ", "),
         ". Add it to SPECIES_REGISTRY in R/species_config.R.")
  }
  cfg <- SPECIES_REGISTRY[[key]]

  message("Loading reference data for ", cfg$label, " (", cfg$genome, ") ...")

  # Core crisprVerse packages
  suppressPackageStartupMessages({
    library(crisprBase)
    library(crisprDesign)
    library(crisprDesignData)
    library(crisprViz)
  })

  # Genome package (object name == package name for BSgenome.* packages)
  if (!requireNamespace(cfg$bsgenome_pkg, quietly = TRUE)) {
    stop("Missing genome package '", cfg$bsgenome_pkg,
         "'. Install with: BiocManager::install('", cfg$bsgenome_pkg, "')")
  }
  suppressPackageStartupMessages(
    library(cfg$bsgenome_pkg, character.only = TRUE)
  )
  bsgenome <- get(cfg$bsgenome_pkg)

  # Nuclease, gene models and repeats
  data(list = nuclease,          package = "crisprBase",        envir = environment())
  data(list = cfg$txdb_data,     package = "crisprDesignData",  envir = environment())
  data(list = cfg$repeats_data,  package = "crisprDesignData",  envir = environment())

  # TSS annotation is optional — degrade gracefully if the object is unavailable
  tssObject <- NULL
  if (!is.null(cfg$tss_data)) {
    ok <- tryCatch({
      data(list = cfg$tss_data, package = "crisprDesignData", envir = environment())
      TRUE
    }, error = function(e) FALSE, warning = function(w) FALSE)
    if (ok) {
      tssObject <- get(cfg$tss_data)
    } else {
      message("  (TSS object '", cfg$tss_data,
              "' not found — TSS annotation step will be skipped.)")
    }
  }

  idx <- if (!is.null(bowtie_index)) bowtie_index else cfg$bowtie_index

  message("  Reference data ready. Bowtie index: ", idx)

  list(
    key          = key,
    label        = cfg$label,
    genome       = cfg$genome,
    bsgenome     = bsgenome,
    bsgenome_pkg = cfg$bsgenome_pkg,
    txObject     = get(cfg$txdb_data),
    grRepeats    = get(cfg$repeats_data),
    tssObject    = tssObject,
    bowtie_index = idx,
    nuclease     = get(nuclease)
  )
}
