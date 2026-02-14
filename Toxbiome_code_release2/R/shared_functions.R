# R/shared_functions.R
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(vegan)
  library(compositions)
  library(igraph)
})

ensure_dir <- function(p) dir.create(p, showWarnings = FALSE, recursive = TRUE)

write_session_info <- function(out_dir) {
  ensure_dir(out_dir)
  writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
}

# Genus aggregation (ASV columns -> Genus columns)
agglomerate_to_genus <- function(seqtab, tax) {
  tax <- as.data.frame(tax)
  if (!"Genus" %in% colnames(tax)) stop("Tax table must contain a 'Genus' column.")
  tax$Genus <- ifelse(is.na(tax$Genus) | tax$Genus == "", "Unassigned", tax$Genus)

  common <- intersect(colnames(seqtab), rownames(tax))
  if (length(common) == 0) stop("No overlap between seqtab colnames and tax rownames.")
  seqtab <- seqtab[, common, drop = FALSE]
  tax <- tax[common, , drop = FALSE]

  genus <- tax$Genus
  genus_mat <- tapply(colnames(seqtab), genus, function(asv) rowSums(seqtab[, asv, drop = FALSE]))
  genus_mat <- do.call(cbind, genus_mat)
  rownames(genus_mat) <- rownames(seqtab)
  genus_mat
}

# CLR on count matrix (samples x features)
clr_counts <- function(X, pseudocount = 1) {
  compositions::clr(as.matrix(X) + pseudocount)
}

# Aitchison distance = Euclidean on CLR
aitchison_dist <- function(clr_mat) {
  dist(clr_mat)
}

plot_pcoa <- function(dist_obj, meta_df, colour_col, title, ellipse_level = 0.68) {
  ord <- cmdscale(dist_obj, eig = TRUE, k = 2)
  var_exp <- 100 * ord$eig / sum(ord$eig)
  df <- data.frame(
    Axis1 = ord$points[,1],
    Axis2 = ord$points[,2]
  )
  df$SampleID <- rownames(df)
  df <- df %>% left_join(meta_df, by = "SampleID")

  ggplot(df, aes(x = Axis1, y = Axis2, colour = .data[[colour_col]])) +
    geom_point(size = 3, alpha = 0.9) +
    stat_ellipse(level = ellipse_level) +
    coord_fixed() +
    theme_bw(base_size = 14) +
    labs(title = title,
         x = paste0("PCoA1 (", round(var_exp[1], 1), "%)"),
         y = paste0("PCoA2 (", round(var_exp[2], 1), "%)"))
}

log2fc_by_group <- function(mat, meta, group_col, groupA, groupB, pseudocount = 1) {
  idxA <- meta[[group_col]] == groupA
  idxB <- meta[[group_col]] == groupB
  mA <- colMeans(mat[idxA, , drop = FALSE], na.rm = TRUE)
  mB <- colMeans(mat[idxB, , drop = FALSE], na.rm = TRUE)
  log2((mA + pseudocount) / (mB + pseudocount))
}

make_adj <- function(cor_mat, threshold = 0.40) {
  adj <- abs(cor_mat) > threshold
  adj[is.na(adj)] <- FALSE
  adj <- adj | t(adj)
  diag(adj) <- FALSE
  adj
}

build_spearman_network <- function(clr_mat, threshold = 0.40) {
  cmat <- cor(clr_mat, method = "spearman", use = "pairwise.complete.obs")
  adj <- make_adj(cmat, threshold = threshold)
  g <- graph_from_adjacency_matrix(adj, mode = "undirected", diag = FALSE)
  list(graph = g, cor = cmat)
}
