# scripts/07_networks.R

suppressPackageStartupMessages({
  library(dplyr)
  library(compositions)
  library(igraph)
})

meta_its <- readRDS(file.path(cfg$paths$out_dir, "meta_filtered.rds"))
genus_mat <- readRDS(file.path(cfg$paths$out_dir, "genus_mat.rds"))

mean_abund <- colMeans(genus_mat, na.rm = TRUE)
topN <- names(sort(mean_abund, decreasing = TRUE))[seq_len(min(cfg$network$core_topN, length(mean_abund)))]

key <- grep("Fusarium|Alternaria|Cladosporium|Microdochium|Sporobolomyces|Filobasidium|Vishniacozyma",
            colnames(genus_mat), value = TRUE, ignore.case = TRUE)

core_set <- unique(c(topN, key))
genus_core <- genus_mat[, core_set, drop = FALSE]

core_clr <- clr_counts(genus_core, pseudocount = cfg$transforms$clr_pseudocount)

idx_u <- meta_its$Treatment == "Untreated"
idx_t <- meta_its$Treatment == "Treated"

net_u <- build_spearman_network(core_clr[idx_u, , drop = FALSE], threshold = cfg$network$rho_threshold)
net_t <- build_spearman_network(core_clr[idx_t, , drop = FALSE], threshold = cfg$network$rho_threshold)

g_u <- net_u$graph
g_t <- net_t$graph

net_metrics <- tibble(
  Treatment = c("Untreated", "Treated"),
  Nodes = c(vcount(g_u), vcount(g_t)),
  Edges = c(ecount(g_u), ecount(g_t)),
  MeanDegree = c(mean(degree(g_u)), mean(degree(g_t)))
)

write.csv(net_metrics, file.path(cfg$paths$out_dir, "ITS_network_metrics.csv"), row.names = FALSE)

saveRDS(list(core_set = core_set, g_untreated = g_u, g_treated = g_t),
        file.path(cfg$paths$out_dir, "ITS_network_objects.rds"))
