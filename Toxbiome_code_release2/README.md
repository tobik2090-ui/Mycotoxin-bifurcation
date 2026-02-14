# Wheat head mycobiome fungicide bifurcation – public analysis pipeline (data-safe)

This repository contains a **sanitised** R pipeline organised from **feature construction** through to
**ordination, PERMANOVA, descriptive log2 fold-changes, association networks, and toxin summaries**.

No study data are included. The scripts are written so that a user can **plug in their own data** that conform to the
schemas described in `data_dictionary.md`.

## How to run

1. Open RStudio in the project root.
2. Edit `config/config_public.R` to point to your local input files.
3. Run:

```r
source("scripts/00_run_all.R")
```

All outputs are written to `outputs/`.

## Key analysis choices (as implemented)

- DADA2 parameters are fixed as specified: `truncLen=c(240,200)`, `maxEE=c(2,2)`, `minOverlap=12` (optional scripts 01–03).
- Genus/species “differential abundance” is implemented as **descriptive log2 fold-change** (Treated vs Untreated), not a model-based test.
- Network inference uses **Spearman correlation threshold |rho| >= 0.40** on CLR-transformed core genera.
- BLAST high-confidence Fusarium species assignments use **percent identity >= 99%** (configurable).
