# scripts/06_log2fc_and_toxins.R

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

meta_its <- readRDS(file.path(cfg$paths$out_dir, "meta_filtered.rds"))
seqtab_ITS_f <- readRDS(file.path(cfg$paths$out_dir, "its_seqtab_filtered.rds"))
taxa_ITS <- readRDS(file.path(cfg$paths$out_dir, "its_taxa.rds"))

genus_mat <- agglomerate_to_genus(seqtab_ITS_f, taxa_ITS)

calc_log2fc_site <- function(site) {
  idx <- meta_its$Location == site
  tab <- genus_mat[idx, , drop = FALSE]
  m <- meta_its[idx, , drop = FALSE]
  lf <- log2fc_by_group(tab, m, "Treatment", "Treated", "Untreated", pseudocount = 1)
  tibble(Genus = names(lf), Site = site, log2FC = as.numeric(lf))
}

log2fc_tbl <- bind_rows(lapply(unique(meta_its$Location), calc_log2fc_site)) %>%
  arrange(Site, desc(abs(log2FC)))

write.csv(log2fc_tbl, file.path(cfg$paths$out_dir, "ITS_log2FC_genus_bySite.csv"), row.names = FALSE)

tox_long <- meta_its %>%
  select(Location, Treatment, SampleID, all_of(cfg$design$toxins)) %>%
  pivot_longer(cols = all_of(cfg$design$toxins), names_to = "Toxin", values_to = "Value")

fc_tox <- tox_long %>%
  group_by(Location, Toxin) %>%
  summarise(
    Treated = mean(Value[Treatment == "Treated"], na.rm = TRUE),
    Untreated = mean(Value[Treatment == "Untreated"], na.rm = TRUE),
    log2FC = log2((Treated + 1e-12) / (Untreated + 1e-12)),
    p = wilcox.test(Value ~ Treatment, exact = cfg$stats$wilcox_exact)$p.value,
    .groups = "drop"
  )

write.csv(fc_tox, file.path(cfg$paths$out_dir, "Toxin_log2FC_bySite.csv"), row.names = FALSE)

saveRDS(genus_mat, file.path(cfg$paths$out_dir, "genus_mat.rds"))
