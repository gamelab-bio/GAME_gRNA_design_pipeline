# GAME gRNA Design Pipeline

A small, reusable R pipeline for designing SpCas9 knockout sgRNA libraries from a
list of gene names. Built on the [crisprVerse](https://github.com/crisprVerse)
Bioconductor stack. You pick a **species**, drop in a **gene list** (`.txt` or
`.csv`), and the pipeline designs guides, applies quality filters, and writes the
library plus QC — all driven by a single config file.

Internal GAME lab use. Not for public distribution.

---

## What it does

For each gene it queries the coding sequence (CDS) of the canonical transcript,
finds every SpCas9 spacer, then annotates and scores them (Bowtie off-target
alignment, CFD/MIT off-target scores, DeepHF + RuleSet3 on-target scores, repeat
masking, gene/isoform annotation), and ranks them with crisprDesign's
`rankSpacers`. Guides are selected with a **progressive tiered filter** that fills
the per-gene quota by relaxing constraints only as needed:

- **Tier 1 (strict):** cut a constitutive CDS region, in the
  `min_percent_cds`–`max_percent_cds` window (default 5–40%), unique perfect
  genome match (`n0 == 1`).
- **Tier 2:** relax to CDS-level uniqueness (`n0_c == 1`) — rescues genes whose
  only off-targets are non-coding (pseudogenes/paralogs, e.g. *Kras*).
- **Tier 3:** drop the CDS-position filter and take top-ranked guides to fill the
  quota.

It returns up to `guides_per_gene` (default 6), each tagged with the
`selection_tier` it came from. All thresholds are configurable in `config.R`.

Runs in **resumable parallel batches**: results are saved after every batch, and
re-running skips genes that are already done — so an interrupted run just needs to
be restarted.

### Why a Python environment is required

The on-target efficiency scores (**DeepHF** and **RuleSet3**) are Python /
TensorFlow machine-learning models. `crisprScore` runs them through `reticulate`,
which needs a conda environment containing those Python dependencies — R cannot
execute them on its own. The off-target scores (CFD/MIT) and the pure-R on-target
models (RuleSet1, CRISPRscan, CRISPRater) need no Python.

Two practical consequences, both handled by this repo:

1. **`rankSpacers`' default ranking needs BOTH `score_deephf` and
   `score_ruleset3`.** (The original DeepHF + DeepSpCas9 composite changed when
   DeepSpCas9 — a Python 2 model — was removed from `crisprScore`; RuleSet3
   replaced it.)
2. **`reticulate` allows only ONE conda env per R session.** Since both models
   must be computed in the same run for the ranking, they live in a single
   **combined conda env** (`crispr-combined-env`) that holds both sets of Python
   dependencies. `setup.R` builds it for you.

---

## Repository layout

```
GAME_gRNA_design_pipeline/
├── setup.R                 # ← run once: installs everything (incl. combined conda env)
├── run_pipeline.R          # ← then run this
├── config.R                # ← edit this (species, gene file, parameters)
├── add_deephf_scores.R     # optional: append DeepHF to a finished library (legacy two-pass)
├── R/
│   ├── species_config.R    # species registry (add new species here)
│   ├── design_functions.R  # core per-gene design, tiered selection, ranking
│   ├── io_helpers.R        # gene-list reading + batch/resume runner
│   └── qc.R                # QC plots (PDF) + summary tables
├── data/
│   ├── example_genes.csv   # example inputs
│   └── example_genes.txt
└── results/                # created on run (git-ignored)
```

Large reference data (Bowtie indexes, genomes) and all outputs are **git-ignored**
— see `.gitignore`. Clone the repo, then add reference data locally (below).

---

## One-time setup

### Quick start — automated installer

From the repo root, run the bootstrapper. It installs the whole stack, the genome
package for your configured species, checks/builds the bowtie index, and sets up
the DeepHF conda env — and it's safe to re-run:

```bash
Rscript setup.R                 # install for the species in config.R
Rscript setup.R --all-species   # install BOTH human and mouse genomes
Rscript setup.R --build-bowtie  # also build a missing bowtie index from the BSgenome
Rscript setup.R --skip-conda    # skip the DeepHF/conda step
```

It prints a pass/fail summary at the end. The conda step builds the **combined
DeepHF + RuleSet3 env** (`crispr-combined-env`). If conda isn't installed yet, it
tells you — install [miniforge](https://github.com/conda-forge/miniforge) (native
arm64) and re-run. After it builds the env, set `params$conda_env` in `config.R`
to that env's path (from `conda env list`). The manual steps below are equivalent.

### If the conda step (`[6/7]`) fails or shows `[XX]`

Everything else can succeed while step 6 doesn't — the rest of the pipeline still
installs. Step 6 is the *only* part that needs conda. Work through these:

**1. Is conda actually installed?** In your **terminal** (not via R):
```bash
conda --version          # if "command not found", install miniforge (link above)
conda info --base        # shows where conda lives, e.g. /Users/<you>/miniconda3
```

**2. Did setup.R just fail to *find* conda?** This is the most common cause:
`Rscript` runs in a non-login shell that often doesn't have conda on its `PATH`,
even though your interactive terminal does. The summary then says
`[XX] conda-env  conda not found`. setup.R checks the common install locations,
but if yours is elsewhere, build the env by hand (step 4 below). This is **not**
an error in your setup — your other tools (e.g. `mageck`) are unaffected.

**3. Did the env build but the run still fail at scoring?** Then it's a config
pointer problem, not a build problem:
```bash
conda env list           # confirm crispr-combined-env exists + note its path
```
Set `params$conda_env` in `config.R` to that exact path, and **restart R**
(reticulate binds one env per session — a stale binding causes
`failed to initialize requested version of Python`).

**4. Build the combined env manually** (always works from your terminal):
```bash
PYDIR=$(Rscript -e 'cat(system.file("python", package="crisprScore"))')
cat > ~/crispr-combined-env.yml <<EOF
name: crispr-combined-env
channels: [conda-forge]
dependencies:
  - python=3.8
  - pandas=1.3.5
  - scikit-learn=1.0.2
  - biopython=1.78
  - lightgbm=3.2.1
  - h5py
  - dotmap
  - gpy
  - viennarna
  - matplotlib
  - pip
  - pip:
    - tensorflow
    - Theano
    - sglearn==1.2.5
    - rs3
    - $PYDIR/deephf
EOF
conda env create -f ~/crispr-combined-env.yml
```

**5. Verify the models actually run** before a full library (catches a bad solve):
```r
library(crisprScore)
getDeepHFScores("ATCGATGCTGATGCTAGATAAGG",
                condaEnv = "/Users/<you>/miniconda3/envs/crispr-combined-env")
getRuleSet3Scores(paste0("ACCT","ATCGATGCTGATGCTAGATA","AGG","TTG"),
                  tracrRNA = "Hsu2013",
                  condaEnv = "/Users/<you>/miniconda3/envs/crispr-combined-env")
```
Both should print a numeric score. If the conda solve failed (rare; usually a
transient network issue), re-run `conda env create`; if a package has no arm64
build, retry with `CONDA_SUBDIR=osx-64 conda env create -f ~/crispr-combined-env.yml`
(runs under Rosetta — works, not native).

### 1. R packages (manual)

```r
install.packages(c("future", "furrr", "tidyverse"))

install.packages("BiocManager")
BiocManager::install(c(
  "crisprBase", "crisprDesign", "crisprViz", "crisprScore",
  "BSgenome.Hsapiens.UCSC.hg38",      # human
  "BSgenome.Mmusculus.UCSC.mm10"      # mouse
))

# crisprDesignData is a data package from the crisprVerse GitHub org:
BiocManager::install("crisprVerse/crisprDesignData")
```

**On-target scoring & Python:** DeepHF and RuleSet3 need a conda environment (see
the Apple Silicon section). **`deepspcas9` and `azimuth` were removed from current
`crisprScore` and will fail.** `rankSpacers`' default ranking needs both
`score_deephf` and `score_ruleset3`, and `reticulate` allows only one conda env
per session — so both models live in one **combined env** (built by `setup.R`).
Off-target CFD/MIT scores are always pure-R.

### 2. Reference data (Bowtie indexes)

The pipeline aligns guides with Bowtie and expects an index at the repo root.
Defaults (set in `R/species_config.R`):

| species | expected index prefix            |
|---------|----------------------------------|
| human   | `bowtie_index_hs_hg38/hg38`      |
| mouse   | `bowtie_index_mm_mm10/mm10`      |

Copy your existing index folders into the repo root, **or** build them once:

```r
library(Rbowtie)
bowtie_build("mm10.fa.gz", outdir = "bowtie_index_mm_mm10",
             prefix = "mm10", force = TRUE)
```

You can also set `bowtie_index` in `config.R` to any custom path.

---

## Apple Silicon (M1 / M2 / M3 / M4 / M5) — important

If an earlier version of this workflow "only ran on Intel Macs", this is why and
how to fix it. **A newer/faster Apple chip does not fix it on its own** — every
M-series chip (including M5) is ARM64, the same architecture that the old setup
choked on. The fix is the software stack, not the hardware.

**What used to break:** old `crisprScore` auto-built the Python scoring
environments via `basilisk`, and the `deepspcas9` / `azimuth` models were pinned
to **Python 2 / x86-only** conda packages. Those resolve on Intel but cannot be
built on ARM64, so scoring failed on M1/M3 unless you ran R under Rosetta.

**What changed:** current `crisprScore` **removed the Python-2 models entirely**
(`deepspcas9`, `azimuth`, `deepcpf1`, `crisprai`) and now expects **you** to build
the conda environment for the remaining models (`deephf`, `ruleset3`) using
**miniforge/miniconda**, which has native ARM64 builds. With that, the models run
**natively** on Apple Silicon — no Rosetta.

**Why one *combined* env:** `rankSpacers` needs both `score_deephf` and
`score_ruleset3`, but `reticulate` binds only one conda env per R session. So we
build a single env containing both models' dependencies. They're compatible (both
pin `python=3.8` and `biopython=1.78`), so this just works.

**Setup on the M5 — the easy way:** `Rscript setup.R` builds the combined env for
you. To do it by hand:

1. Install miniforge (native arm64): <https://github.com/conda-forge/miniforge>
2. Make sure crisprScore is current (`BiocManager::install("crisprScore")`).
3. Build the combined env (writes a merged spec with DeepHF's local package):
   ```bash
   PYDIR=$(Rscript -e 'cat(system.file("python", package="crisprScore"))')
   cat > ~/crispr-combined-env.yml <<EOF
   name: crispr-combined-env
   channels: [conda-forge]
   dependencies:
     - python=3.8
     - pandas=1.3.5
     - scikit-learn=1.0.2
     - biopython=1.78
     - lightgbm=3.2.1
     - h5py
     - dotmap
     - gpy
     - viennarna
     - matplotlib
     - pip
     - pip:
       - tensorflow
       - Theano
       - sglearn==1.2.5
       - rs3
       - $PYDIR/deephf
   EOF
   conda env create -f ~/crispr-combined-env.yml
   conda env list        # note the env path
   ```
4. Point the pipeline at it in `config.R` (inside the `params` list):
   ```r
   ontarget_methods = c("deephf", "ruleset3"),
   conda_env        = "/Users/<you>/miniconda3/envs/crispr-combined-env",
   ```
5. RStudio users: add `options(reticulate.useImportHook = FALSE)` to `~/.Rprofile`
   (`setup.R` does this for you).

**Restart R before the first run** so reticulate binds the combined env cleanly.

**Zero-Python alternative (with a caveat):** you *can* set
`ontarget_methods = c("ruleset1", "crisprscan", "crisprater")` and leave
`conda_env = NULL` to avoid Python entirely. Then there is no ML on-target score,
so `rankSpacers` can't build its default ranking and the pipeline falls back to a
simpler internal rank (mean of the available pure-R scores, tie-broken by CFD).
The top-N selection still works, but it is **not** the crisprVerse-recommended
ranking. For a production library, use the combined env with `deephf` + `ruleset3`.

> The pipeline passes `conda_env` to `addOnTargetScores`; if your `crisprDesign`
> doesn't accept it, activate the env before launching R
> (`conda activate crispr-combined-env && Rscript run_pipeline.R`).

---

## Usage

1. Put your genes in a file:

   **`.txt`** — one gene symbol per line (`#` comments allowed):
   ```
   Trp53
   Kras
   Brca2
   ```

   **`.csv`** — a column of gene symbols (default column name `gene`). Optionally
   add a `transcript` column with specific Ensembl transcript IDs; otherwise the
   pipeline auto-picks the most complete CDS transcript per gene.

2. Edit `config.R` (species, `genes_file`, parameters).

3. Run:
   ```bash
   Rscript run_pipeline.R config.R
   ```
   or from inside R: `source("run_pipeline.R")` after setting the config path.

---

## Outputs (under `results/`)

| file                                    | contents                                    |
|-----------------------------------------|---------------------------------------------|
| `all_successful_designs.csv`            | the full guide library (all batches)        |
| `all_failed_genes.csv`                  | genes that produced no passing guide         |
| `successful_designs_batch_<n>.csv`      | per-batch designs (resume bookkeeping)       |
| `failed_genes_batch_<n>.csv`            | per-batch failures                           |
| `guide_plots/<gene>_<tx>_guidePlot.pdf` | per-gene guide track plot                    |
| `QC/library_summary.csv`                | key library metrics                          |
| `QC/*.pdf`                              | guides-per-gene, score, %CDS, region plots   |

---

## Configuration reference (`config.R`)

| key                       | meaning                                                        |
|---------------------------|----------------------------------------------------------------|
| `species`                 | `human` or `mouse` (extensible — see below)                    |
| `genes_file`              | path to your `.txt` / `.csv` gene list                         |
| `gene_column`             | CSV column with gene symbols (auto-guessed if absent)          |
| `transcript_column`       | CSV column with transcript IDs; `NULL` → auto-pick             |
| `bowtie_index`            | override index prefix; `NULL` → species default                |
| `output_dir`              | where results are written                                      |
| `params.guides_per_gene`  | max guides returned per gene (default 6)                       |
| `params.min_percent_cds`  | skip the first N% of CDS — post-ATG re-initiation zone (default 5) |
| `params.max_percent_cds`  | keep guides cutting before N% of CDS (default 40)             |
| `params.unique_match_col` | Tier-1 uniqueness column: `n0` (genome) or `n0_c` (CDS)        |
| `params.n_mismatches`     | Bowtie off-target tolerance (default 2)                        |
| `params.ontarget_methods` | crisprScore models (default `c("deephf","ruleset3")`; pure-R: ruleset1/crisprscan/crisprater) |
| `params.conda_env`        | combined conda env path (single string for all Python methods), `NULL` if pure-R, or a named per-method list |
| `params.require_cut_cds`  | require the guide to cut the CDS (default true)                |
| `params.save_plots`       | write per-gene guide PDFs (default true)                       |
| `batch_size`              | genes per batch (default 25)                                  |
| `workers`                 | parallel cores (default 2; raise on bigger machines)          |

---

## Adding a new species

Edit `R/species_config.R` and add one entry to `SPECIES_REGISTRY` (a template is
included in the file). You need: a `BSgenome` package, a `txdb` + `gr.repeats`
object (from `crisprDesignData`, or build your own), and a Bowtie index. No other
code changes are needed.

---

## Notes & caveats

- **On-target scores** require the combined conda env (DeepHF + RuleSet3); the
  first run downloads the model weights to a cache (slow once, fast after).
  **Restart R before the first run** so `reticulate` binds the env cleanly.
- **Ranking:** `rankSpacers` needs both `score_deephf` and `score_ruleset3`. With
  the combined env both are present, so you get the genuine composite ranking. If
  only one (or no) ML score is available, the pipeline logs a fallback rank built
  from whatever scores exist — usable, but not the recommended ranking.
- **TSS annotation** is optional — if a species has no TSS object it's skipped
  automatically. It is not needed for CDS-targeting knockout libraries.
- Memory: `addSpacerAlignments(..., all_alignments = FALSE)` caps Bowtie output to
  prevent RAM spikes on repetitive guides. With ~8 GB RAM, keep `workers = 2`.
- This pipeline designs **knockout** (CDS-cutting) libraries. CRISPRa/CRISPRi
  (TSS-targeting) would need a different spacer search and filter set.
