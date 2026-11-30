# =====================================================================
# 02 - Sensitivity of the clusters to the neighbourhood size k
# Fontana et al. - Sex differences in zebrafish novel tank behaviour
# https://github.com/BarbaraDFontana/ML_NTT_SexDifferences
# ---------------------------------------------------------------------
# Purpose : re-run the full pipeline for k = 7-13 over 100 Louvain seeds; ARI and per-cluster Jaccard vs k = 9 (run after 01_clustering_phenotyping_transitions.R in the same session)
# Inputs  : objects from 01_clustering_phenotyping_transitions.R
# Outputs : results/Behavioral_Phenotyping/Cluster_k_Sensitivity.csv
# Paper   : Table S3B (Reviewer 2, major 4)
# Finds the repository folder automatically; paths are set in config.R.
# =====================================================================
# --- locate the repository root (folder with config.R), wherever this is run from ---
local({
  d <- getwd()
  if (!file.exists(file.path(d, "config.R")) &&
      requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
    if (nzchar(p)) d <- dirname(normalizePath(p))
  }
  while (!file.exists(file.path(d, "config.R")) && dirname(d) != d) d <- dirname(d)
  if (!file.exists(file.path(d, "config.R")))
    stop("config.R not found. Open ML_NTT_SexDifferences.Rproj, or setwd() to the repository folder.")
  setwd(d)
})
source("config.R")

# =========================================================
# CLUSTER SENSITIVITY TO k (for Table S3B)
# Run AFTER Script_6_Phenotyping.R in the same session: it reuses
# feat_scaled, clusters_final, cluster_pipeline() and min_cluster_size.
# For each k, re-runs the full pipeline (k-NN graph + Louvain + 15% merge)
# over 100 Louvain seeds and compares with the k = 9 solution.
# =========================================================
library(mclust)   # adjustedRandIndex()  install.packages("mclust")

best_jaccard <- function(ref, new, cl) {
  a <- which(ref == cl)
  max(sapply(unique(new), function(b) {
    bb <- which(new == b); length(intersect(a, bb)) / length(union(a, bb))
  }))
}

k_sens <- dplyr::bind_rows(lapply(7:13, function(k) {
  runs <- lapply(1:100, function(s) {
    set.seed(s)
    p <- cluster_pipeline(feat_scaled, k, min_cluster_size)
    c(ari = adjustedRandIndex(clusters_final, p),
      n_clusters = length(unique(p)),
      setNames(sapply(1:4, function(cl) best_jaccard(clusters_final, p, cl)),
               paste0("J_cluster", 1:4)))
  })
  m <- do.call(rbind, runs)
  data.frame(k = k,
             pct_4_clusters = 100 * mean(m[, "n_clusters"] == 4),
             median_ARI = median(m[, "ari"]),
             ARI_p05 = quantile(m[, "ari"], 0.05), ARI_p95 = quantile(m[, "ari"], 0.95),
             t(apply(m[, paste0("J_cluster", 1:4)], 2, median)))
}))
print(k_sens, digits = 3)
readr::write_csv(k_sens, file.path(out_dir, "Cluster_k_Sensitivity.csv"))
