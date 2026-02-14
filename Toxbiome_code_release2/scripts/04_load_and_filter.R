# scripts/04_load_and_filter.R
# Load ITS seqtab, taxonomy, and metadata; filter to comparable design.

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
})

seqtab_ITS <- readRDS(cfg$paths$its_seqtab_rds)   # samples x ASVs
taxa_ITS   <- readRDS(cfg$paths$its_taxa_rds)     # ASVs x ranks
meta_all   <- readxl::read_excel(cfg$paths$toxin_xlsx) %>% as.data.frame()

meta_all[[cfg$design$id_col]] <- as.character(meta_all[[cfg$design$id_col]])

req_cols <- c(cfg$design$id_col, cfg$design$location_col, cfg$design$treatment_col, cfg$design$toxins)
missing <- setdiff(req_cols, colnames(meta_all))
if (length(missing) > 0) stop("Metadata is missing required columns: ", paste(missing, collapse = ", "))

meta_its <- meta_all %>%
  dplyr::filter(.data[[cfg$design$location_col]] %in% cfg$design$sites_keep) %>%
  dplyr::mutate(
    SampleID = .data[[cfg$design$id_col]],
    Location = as.character(.data[[cfg$design$location_col]]),
    Treatment = as.character(.data[[cfg$design$treatment_col]])
  ) %>%
  dplyr::select(SampleID, Location, Treatment, dplyr::all_of(cfg$design$toxins), dplyr::everything())

if (is.null(rownames(seqtab_ITS))) stop("ITS seqtab must have rownames as SampleID.")
seqtab_ITS <- as.matrix(seqtab_ITS)

seqtab_ITS_f <- seqtab_ITS[meta_its$SampleID, , drop = FALSE]

stopifnot(nrow(seqtab_ITS_f) == nrow(meta_its))
stopifnot(identical(meta_its$SampleID, rownames(seqtab_ITS_f)))

saveRDS(meta_its, file.path(cfg$paths$out_dir, "meta_filtered.rds"))
saveRDS(seqtab_ITS_f, file.path(cfg$paths$out_dir, "its_seqtab_filtered.rds"))
saveRDS(taxa_ITS, file.path(cfg$paths$out_dir, "its_taxa.rds"))
