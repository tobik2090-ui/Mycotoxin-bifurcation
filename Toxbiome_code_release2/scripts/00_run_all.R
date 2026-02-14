# scripts/00_run_all.R
# Master runner for the public, data-safe pipeline.

source("config/config_public.R")
source("R/shared_functions.R")

ensure_dir(cfg$paths$out_dir)
set.seed(cfg$seed)
write_session_info(cfg$paths$out_dir)

source("scripts/04_load_and_filter.R")
source("scripts/05_ordination_permanova.R")
source("scripts/06_log2fc_and_toxins.R")
source("scripts/07_networks.R")

message("DONE. Outputs written to: ", cfg$paths$out_dir)
