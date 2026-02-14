# scripts/05_ordination_permanova.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(vegan)
  library(compositions)
})

meta_its <- readRDS(file.path(cfg$paths$out_dir, "meta_filtered.rds"))
seqtab_ITS_f <- readRDS(file.path(cfg$paths$out_dir, "its_seqtab_filtered.rds"))

its_clr <- clr_counts(seqtab_ITS_f, pseudocount = cfg$transforms$clr_pseudocount)

pca_its <- prcomp(its_clr, scale. = TRUE)
pca_df <- data.frame(
  SampleID = rownames(its_clr),
  PC1 = pca_its$x[, 1],
  PC2 = pca_its$x[, 2]
) %>% left_join(meta_its, by = "SampleID")

p_pca <- ggplot(pca_df, aes(PC1, PC2, color = Treatment, shape = Location)) +
  geom_point(size = 3, alpha = 0.9) +
  stat_ellipse(level = cfg$stats$ellipse_level_pca) +
  coord_fixed() +
  theme_bw(base_size = 14)

ggsave(file.path(cfg$paths$out_dir, "ITS_CLR_PCA.png"), p_pca, width = 8, height = 6, dpi = 600)

for (site in unique(meta_its$Location)) {
  meta_s <- meta_its %>% filter(Location == site)
  clr_s <- its_clr[meta_s$SampleID, , drop = FALSE]
  d_s <- aitchison_dist(clr_s)
  p_s <- plot_pcoa(d_s, meta_s, colour_col = "Treatment",
                   title = site, ellipse_level = cfg$stats$ellipse_level_pcoa)
  ggsave(file.path(cfg$paths$out_dir, paste0("ITS_Aitchison_PCoA_", site, ".png")),
         p_s, width = 7, height = 5, dpi = 600)
}

dist_its <- aitchison_dist(its_clr)
perm_all <- vegan::adonis2(dist_its ~ Treatment * Location, data = meta_its,
                           permutations = cfg$stats$permanova_perm)
write.csv(as.data.frame(perm_all), file.path(cfg$paths$out_dir, "PERMANOVA_all.csv"))

for (site in unique(meta_its$Location)) {
  meta_s <- meta_its %>% filter(Location == site)
  clr_s <- its_clr[meta_s$SampleID, , drop = FALSE]
  perm_s <- vegan::adonis2(dist(clr_s) ~ Treatment, data = meta_s,
                           permutations = cfg$stats$permanova_perm)
  write.csv(as.data.frame(perm_s), file.path(cfg$paths$out_dir, paste0("PERMANOVA_", site, ".csv")))
}

saveRDS(its_clr, file.path(cfg$paths$out_dir, "its_clr.rds"))
