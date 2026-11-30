# =====================================================================
# 01 - Behavioural profiles (Louvain clustering) and state transitions
# Fontana et al. - Sex differences in zebrafish novel tank behaviour
# https://github.com/BarbaraDFontana/ML_NTT_SexDifferences
# ---------------------------------------------------------------------
# Purpose : kNN-graph Louvain clustering, k selection, bootstrap Jaccard stability, UMAP, cluster x sex enrichment, transition matrices, cluster comparisons incl. variables not used for clustering
# Inputs  : data/NTT_5min_with_behaviors.csv, data/NTT_30sec_with_behaviors.csv, data/ID.xlsx, data/Predicted_Behaviors.rds
# Outputs : results/Behavioral_Phenotyping/
# Paper   : Fig. 1B, Fig. 4, Fig. S2, Table S3A, Table S3C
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
# INDIVIDUAL BEHAVIORAL PHENOTYPING — SUMMARY-ONLY PIPELINE
#
# Clustering is built on the 5-min summary features only.
# All 30-sec binned / temporal features have been removed.
#
# COLOUR CONVENTION (matches sex-difference figures):
#   - bars / filled areas (ribbons)      -> light cluster palette
#   - individual points / lines / borders-> dark  cluster palette
#   - cluster graphs WITHOUT points       -> dark palette throughout
#
# Pipeline:
#   1. Feature matrix (5-min summary)
#   2. PCA + biplot
#   3. Louvain clustering on k-NN similarity network
#   4. k selection by internal metrics (CH / silhouette / DB)
#   5. Bootstrap cluster stability (Jaccard)
#   6. PCA + UMAP coloured by cluster
#   7. Cluster x sex enrichment (permutation + BH correction)
#   8. Cluster profiles (z-score boxplots)
#   9. Behavioural transition matrix (frame-level, descriptive)
#   10. Cluster summary table + means plot
#   11. Excel report
# =========================================================
library(dplyr)
library(tidyr)
library(readr)
library(readxl)
library(ggplot2)
library(ggrepel)
library(writexl)

# ---------------------------------------------------------
# Resolve namespace conflicts: force dplyr verbs to win.
# Packages loaded later (igraph, clusterCrit, MASS via deps)
# mask select()/filter()/count() etc. These global aliases are
# searched before any attached package, so they win regardless
# of load order.
# ---------------------------------------------------------
select    <- dplyr::select
filter    <- dplyr::filter
count     <- dplyr::count
rename    <- dplyr::rename
mutate    <- dplyr::mutate
summarise <- dplyr::summarise
summarize <- dplyr::summarize
arrange   <- dplyr::arrange
group_by  <- dplyr::group_by
distinct  <- dplyr::distinct
union     <- dplyr::union          # igraph masks base::union for graphs
recode    <- dplyr::recode         # car masks dplyr::recode

# =========================================================
# PATHS & SETTINGS
# =========================================================
base_path  <- DATA_DIR
out_dir    <- file.path(RESULTS_DIR, "Behavioral_Phenotyping")
plot_dir   <- file.path(out_dir, "Plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

sex_colors  <- c(F = "#C77CFF", M = "#00BFC4")
FPS         <- 30    # frames per second (for frame-level analyses)
trial_len_s <- 300   # analysis window: first 300 s of the trial only
set.seed(14)   # global seed for reproducibility

# =========================================================
# LOAD DATA
# =========================================================
df_5min <- read_csv(file.path(base_path, "NTT_5min_with_behaviors.csv"),
                    show_col_types = FALSE)

id_df <- read_excel(file.path(base_path, "ID.xlsx")) %>%
  mutate(ID = as.integer(ID))

# =========================================================
# 1. FEATURE MATRIX  (5-min summary only)
# =========================================================
feat_5min <- df_5min %>%
  mutate(
    ID                  = as.integer(ID),
    Distance_cm         = Distance_m * 100,
    Mean_dist_bottom_cm = Mean_dist_from_bottom_m * 100
  ) %>%
  select(ID, Distance_cm, Mean_dist_bottom_cm, Top_time_s,
         IM_time_s, NB_time_s, HS_time_s, TR_time_s)

feat_matrix <- feat_5min %>%
  left_join(id_df, by = "ID") %>%
  mutate(Sex = factor(Sex, levels = c("F", "M")))
check_n_per_sex(feat_matrix, "04_clustering")

# Core clustering feature set (6 summary variables).
# NOTE: IM/NB/HS/TR are time-in-behaviour and may be near-compositional
# (they can sum to ~total trial time). If they sum to a constant, one is
# linearly redundant. Check colSums(feat_matrix[,c("IM_time_s","NB_time_s",
# "HS_time_s","TR_time_s")]) per animal; if ~constant, consider dropping one.
feat_cols <- c("Distance_cm", "Mean_dist_bottom_cm",
               "IM_time_s", "NB_time_s", "HS_time_s", "TR_time_s")

feat_scaled <- feat_matrix %>%
  select(all_of(feat_cols)) %>%
  mutate(across(everything(),
                ~ replace_na(., median(., na.rm = TRUE)))) %>%
  scale()

write_csv(feat_matrix, file.path(out_dir, "Feature_Matrix.csv"))

# =========================================================
# 2. PCA
# feat_scaled is already centred & scaled -> prcomp without re-scaling
# =========================================================
pca_res <- prcomp(feat_scaled, center = FALSE, scale. = FALSE)
pca_df  <- as.data.frame(pca_res$x) %>%
  mutate(ID = feat_matrix$ID, Sex = feat_matrix$Sex)

n_pc        <- ncol(pca_res$x)
var_exp     <- round(summary(pca_res)$importance[2, 1:n_pc] * 100, 1)
cum_var_exp <- round(summary(pca_res)$importance[3, 1:n_pc] * 100, 1)

# Scree
scree_df <- data.frame(PC     = paste0("PC", 1:n_pc),
                       VarExp = var_exp,
                       CumVar = cum_var_exp) %>%
  mutate(PC = factor(PC, levels = PC))

p_scree <- ggplot(scree_df, aes(x = PC, y = VarExp)) +
  geom_col(fill = "#4E9AF1", color = "black", width = 0.6) +
  geom_line(aes(y = CumVar, group = 1),
            color = "gray30", linewidth = 1, linetype = "dashed") +
  geom_point(aes(y = CumVar), color = "gray30", size = 3) +
  geom_text(aes(label = paste0(VarExp, "%")), vjust = -0.5, size = 3.8) +
  scale_y_continuous(sec.axis = sec_axis(~ ., name = "Cumulative %")) +
  labs(title = "PCA Scree Plot",
       x = "Principal Component", y = "Variance Explained (%)") +
  theme_classic(base_size = 13) +
  theme(plot.title = element_text(face = "bold"))
ggsave(file.path(plot_dir, "PCA_Scree.pdf"),
       p_scree, width = 7, height = 4, dpi = 600)

# Biplot PC1 vs PC2
loadings_df  <- as.data.frame(pca_res$rotation[, 1:2]) %>%
  mutate(feature = rownames(pca_res$rotation))
scale_factor <- max(abs(pca_df[, c("PC1", "PC2")])) /
  max(abs(loadings_df[, c("PC1", "PC2")])) * 0.55

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Sex)) +
  geom_point(size = 3, alpha = 0.85) +
  geom_text_repel(aes(label = ID), size = 2.8, max.overlaps = 20) +
  geom_segment(data = loadings_df,
               aes(x = 0, y = 0,
                   xend = PC1 * scale_factor,
                   yend = PC2 * scale_factor),
               arrow = arrow(length = unit(0.2, "cm")),
               color = "gray50", linewidth = 0.5,
               inherit.aes = FALSE) +
  geom_text_repel(data = loadings_df,
                  aes(x = PC1 * scale_factor,
                      y = PC2 * scale_factor,
                      label = feature),
                  color = "gray25", size = 3, inherit.aes = FALSE) +
  scale_color_manual(values = sex_colors) +
  labs(title = "PCA — Individual Behavioral Profiles",
       x = paste0("PC1 (", var_exp[1], "%)"),
       y = paste0("PC2 (", var_exp[2], "%)")) +
  theme_classic(base_size = 13) +
  theme(plot.title = element_text(face = "bold"))
ggsave(file.path(plot_dir, "PCA_Biplot.pdf"),
       p_pca, width = 9, height = 7, dpi = 600)

# =========================================================
# 3. LOUVAIN CLUSTERING ON k-NN SIMILARITY NETWORK
#   similarity = 1 / (1 + Euclidean distance)
#   symmetric k-NN graph -> Louvain community detection
#   k chosen by Calinski-Harabasz + silhouette + Davies-Bouldin
# =========================================================
library(igraph)
library(cluster)
library(clusterCrit)   # install.packages("clusterCrit")

n_fish <- nrow(feat_scaled)

# ---- Reusable helpers ------------------------------------------------------
# Build symmetric k-NN graph and return Louvain membership (integer labels)
louvain_knn <- function(mat, k) {
  n        <- nrow(mat)
  dist_mat <- as.matrix(dist(mat, method = "euclidean"))
  sim_mat  <- 1 / (1 + dist_mat)
  adj      <- matrix(0, n, n)
  for (i in seq_len(n)) {
    top_k <- order(sim_mat[i, ], decreasing = TRUE)[2:(k + 1)]
    adj[i, top_k] <- sim_mat[i, top_k]
    adj[top_k, i] <- sim_mat[top_k, i]
  }
  g <- graph_from_adjacency_matrix(adj, mode = "undirected", weighted = TRUE)
  as.integer(membership(cluster_louvain(g)))
}

# Merge clusters smaller than min_size into nearest retained centroid
enforce_min_size <- function(mat, cl, min_size) {
  cl <- as.integer(factor(cl))
  repeat {
    tab   <- table(cl)
    small <- as.integer(names(tab)[tab < min_size])
    if (length(small) == 0) break
    keep  <- setdiff(unique(cl), small)
    if (length(keep) == 0) break   # nothing large enough to merge into
    centroids <- lapply(keep, function(c)
      colMeans(mat[cl == c, , drop = FALSE], na.rm = TRUE))
    names(centroids) <- as.character(keep)
    for (idx in which(cl %in% small)) {
      d <- sapply(centroids, function(ce) sum((mat[idx, ] - ce)^2))
      cl[idx] <- as.integer(names(which.min(d)))
    }
    cl <- as.integer(factor(cl))
  }
  as.integer(factor(cl))
}

# Full clustering pipeline (graph + size enforcement) for a given k
cluster_pipeline <- function(mat, k, min_size) {
  cl <- louvain_knn(mat, k)
  enforce_min_size(mat, cl, min_size)
}

# ---- Evaluate k range ------------------------------------------------------
k_range          <- 3:15
min_cluster_size <- ceiling(0.15 * n_fish)   # clusters must be >= 15% of n
cat(sprintf("Minimum cluster size (15%%): %d animals\n", min_cluster_size))

cat("\nEvaluating k values for Louvain clustering...\n")
k_metrics <- bind_rows(lapply(k_range, function(k) {
  clusters <- louvain_knn(feat_scaled, k)
  if (length(unique(clusters)) < 2) {
    return(data.frame(k = k, n_clusters = 1, CH = NA, sil = NA, DB = NA))
  }
  crit <- intCriteria(feat_scaled, as.integer(clusters),
                      c("Calinski_Harabasz", "Silhouette", "Davies_Bouldin"))
  data.frame(
    k          = k,
    n_clusters = length(unique(clusters)),
    CH         = crit$calinski_harabasz,
    sil        = crit$silhouette,
    DB         = crit$davies_bouldin
  )
}))
print(k_metrics)
write_csv(k_metrics, file.path(out_dir, "Louvain_k_metrics.csv"))

# ---- Select best k: maximise CH + silhouette, minimise DB (combined rank) --
k_metrics_clean <- k_metrics %>%
  filter(!is.na(CH)) %>%
  mutate(rank_sum = rank(-CH) + rank(-sil) + rank(DB))
best_k_idx <- which.min(k_metrics_clean$rank_sum)
best_k     <- k_metrics_clean$k[best_k_idx]
cat(sprintf("Best k by combined rank: %d\n", best_k))

# ---- k used for the final partition (revision R1) -------------------------
# k is kept at 9, the value selected in the original n = 80 analysis and
# reported in the paper. With animals 63 and 64 excluded (n = 78), the
# combined-rank rule above is sensitive to Louvain's randomness: k = 9 ranked
# third (after k = 12 and 11) in R 4.4.0 on Windows, while a Linux run ranked
# k = 7 first. Set K_FIXED <- NA to use the data-driven choice instead.
K_FIXED <- 9
if (!is.na(K_FIXED)) {
  cat(sprintf("Using fixed k = %d (combined rank would select k = %d)\n", K_FIXED, best_k))
  best_k <- K_FIXED
}

# "Good range" = k's in the top quartile of combined rank (close contenders
# to the winner) -> used only to shade a band on the plot below, not to pick k.
rank_cut   <- quantile(k_metrics_clean$rank_sum, 0.15)
good_range <- range(k_metrics_clean$k[k_metrics_clean$rank_sum <= rank_cut])

# Plot metrics — now annotated with the selected k (red) + "good range" band
k_long <- k_metrics %>%
  pivot_longer(c(CH, sil, DB), names_to = "metric", values_to = "value") %>%
  mutate(metric = dplyr::recode(metric,
                                CH  = "Calinski-Harabasz (higher=better)",
                                sil = "Silhouette (higher=better)",
                                DB  = "Davies-Bouldin (lower=better)"))

p_metrics <- ggplot(k_long, aes(x = k, y = value)) +
  annotate("rect", xmin = good_range[1] - 0.4, xmax = good_range[2] + 0.4,
           ymin = -Inf, ymax = Inf, fill = "#4E9AF1", alpha = 0.08) +
  geom_line(linewidth = 1, color = "#4E9AF1") +
  geom_point(size = 3, color = "#4E9AF1") +
  geom_point(data = k_long %>% filter(k == best_k),
             size = 5, shape = 21, fill = "#E15759", color = "black",
             stroke = 1) +
  geom_vline(xintercept = best_k, linetype = "dashed",
             color = "#E15759", linewidth = 0.6) +
  scale_x_continuous(breaks = k_range) +
  facet_wrap(~ metric, scales = "free_y", ncol = 1) +
  labs(title    = "Louvain Clustering — Internal Metrics by k",
       subtitle = paste0("Selected k = ", best_k,
                         " (red)  ·  shaded = top-quartile combined rank"),
       x = "k (nearest neighbors)", y = "Metric value") +
  theme_classic(base_size = 12) +
  theme(plot.title    = element_text(face = "bold"),
        plot.subtitle = element_text(color = "gray45", size = 9),
        strip.text    = element_text(face = "bold", size = 9))
ggsave(file.path(plot_dir, "Louvain_kMetrics.pdf"),
       p_metrics, width = 6, height = 9, dpi = 600)

# ---- Final clustering (graph + size enforcement) ---------------------------
clusters_final      <- cluster_pipeline(feat_scaled, best_k, min_cluster_size)
n_clusters          <- length(unique(clusters_final))
feat_matrix$cluster <- factor(clusters_final)
pca_df$cluster      <- factor(clusters_final)
cat(sprintf("Final clusters after size enforcement: %d\n", n_clusters))

# Recompute internal metrics on the FINAL (post-merge) partition,
# so reported metrics describe the partition actually used.
final_crit <- intCriteria(feat_scaled, as.integer(clusters_final),
                          c("Calinski_Harabasz", "Silhouette", "Davies_Bouldin"))
cat(sprintf("Final partition — CH=%.1f  sil=%.3f  DB=%.3f\n",
            final_crit$calinski_harabasz,
            final_crit$silhouette,
            final_crit$davies_bouldin))

# =========================================================
# CLUSTER COLOUR PALETTE  (coral / yellow / green / blue)
#   light = bars & filled areas (ribbons)
#   dark  = individual points, lines, borders & point-free cluster bars
# =========================================================
cluster_colors <- setNames(
  c("#FFE49C","#FFB59D","#A1D9A3","#A3B4FC"),   # lighter — bars / ribbons
  as.character(1:4)
)
cluster_colors_dark <- setNames(
  c("#EAC042","#CB5736","#378E3C", "#344CC3"),    # darker — points / lines
  as.character(1:4)
)

# =========================================================
# 4. BOOTSTRAP CLUSTER STABILITY (Jaccard)
#   Subsample (without replacement) B times, re-run the FULL pipeline,
#   and for each original cluster record the maximum Jaccard overlap with
#   any bootstrap cluster (restricted to the sampled animals).
#   Convention (Hennig 2007): mean Jaccard > 0.75 = stable,
#   0.6-0.75 = borderline, < 0.6 = unstable / dissolved.
# =========================================================
set.seed(14)
B          <- 200
subsample  <- 0.80               # fraction kept each resample
jac_mat    <- matrix(NA_real_, n_clusters, B)

for (b in seq_len(B)) {
  idx        <- sort(sample(n_fish, size = floor(subsample * n_fish),
                            replace = FALSE))
  min_b      <- ceiling(0.15 * length(idx))
  cl_b       <- cluster_pipeline(feat_scaled[idx, , drop = FALSE],
                                 best_k, min_b)
  boot_sets  <- split(idx, cl_b)          # bootstrap clusters as original IDs
  
  for (cc in seq_len(n_clusters)) {
    orig_set <- intersect(which(clusters_final == cc), idx)
    if (length(orig_set) == 0) { jac_mat[cc, b] <- NA; next }
    jac_mat[cc, b] <- max(sapply(boot_sets, function(bs) {
      length(intersect(orig_set, bs)) / length(union(orig_set, bs))
    }))
  }
}

stability_df <- data.frame(
  cluster        = factor(1:n_clusters),
  n              = as.integer(table(clusters_final)),
  mean_jaccard   = round(rowMeans(jac_mat, na.rm = TRUE), 3),
  sd_jaccard     = round(apply(jac_mat, 1, sd, na.rm = TRUE), 3)
) %>%
  mutate(stability = cut(mean_jaccard,
                         breaks = c(-Inf, 0.6, 0.75, Inf),
                         labels = c("unstable", "borderline", "stable")))
print(stability_df)
write_csv(stability_df, file.path(out_dir, "Cluster_Stability_Jaccard.csv"))

# Bars only (no individual points) -> DARK palette
p_stab <- ggplot(stability_df,
                 aes(x = cluster, y = mean_jaccard, fill = cluster)) +
  geom_col(width = 0.6) +
  geom_errorbar(aes(ymin = pmax(0, mean_jaccard - sd_jaccard),
                    ymax = pmin(1, mean_jaccard + sd_jaccard)),
                width = 0.2) +
  geom_hline(yintercept = c(0.6, 0.75), linetype = "dashed",
             color = c("#E15759", "#59A14F")) +
  scale_fill_manual(values = cluster_colors_dark, guide = "none") +
  coord_cartesian(ylim = c(0, 1)) +
  labs(title    = "Cluster Stability",
       subtitle = paste0("Mean Jaccard over ", B,
                         " subsamples (", subsample * 100, "%)  ·  ",
                         "0.6 / 0.75 = stability thresholds"),
       x = "Cluster", y = "Mean Jaccard") +
  theme_classic(base_size = 13) +
  theme(plot.title    = element_text(face = "bold"),
        plot.subtitle = element_text(color = "gray45", size = 9))
ggsave(file.path(plot_dir, "Cluster_Stability.pdf"),
       p_stab, width = 6, height = 4, dpi = 600)

# =========================================================
# 5. PCA + UMAP COLOURED BY CLUSTER
# =========================================================
library(umap)

# PCA with clusters — points only -> DARK palette
p_pca_clust <- ggplot(pca_df,
                      aes(x = PC1, y = PC2, color = cluster, shape = Sex)) +
  geom_point(size = 3.5, alpha = 0.85) +
  geom_text_repel(aes(label = ID), size = 2.8, max.overlaps = 20) +
  scale_color_manual(values = cluster_colors_dark) +
  scale_shape_manual(values = c(F = 16, M = 17)) +
  labs(title = "PCA — Behavioral Clusters",
       x = paste0("PC1 (", var_exp[1], "%)"),
       y = paste0("PC2 (", var_exp[2], "%)"),
       color = "Cluster", shape = "Sex") +
  theme_classic(base_size = 13) +
  theme(plot.title = element_text(face = "bold"))
ggsave(file.path(plot_dir, "PCA_Clusters.pdf"),
       p_pca_clust, width = 9, height = 7, dpi = 600)

# UMAP (visualisation only — plays no role in defining clusters)
set.seed(42)
umap_cfg             <- umap.defaults
umap_cfg$n_neighbors <- min(best_k, n_fish - 1)
umap_cfg$min_dist    <- 0.3
umap_res <- umap(feat_scaled, config = umap_cfg)

umap_df <- data.frame(
  UMAP1   = umap_res$layout[, 1],
  UMAP2   = umap_res$layout[, 2],
  Sex     = feat_matrix$Sex,
  cluster = feat_matrix$cluster
)

# Points + ellipses -> DARK palette
p_umap <- ggplot(umap_df,
                 aes(x = UMAP1, y = UMAP2, color = cluster, shape = Sex)) +
  geom_point(size = 4, alpha = 0.9, stroke = 0.6) +
  stat_ellipse(aes(group = cluster, color = cluster),
               type = "norm", level = 0.75,
               linewidth = 0.5, linetype = "dashed", alpha = 0.5) +
  scale_color_manual(values = cluster_colors_dark) +
  scale_shape_manual(values = c(F = 16, M = 17),
                     labels = c(F = "Female", M = "Male")) +
  guides(color = guide_legend(override.aes = list(size = 4)),
         shape = guide_legend(override.aes = list(size = 4))) +
  labs(title    = "UMAP — Behavioral Phenotype Space",
       subtitle = paste0("k = ", best_k, "  ·  ", n_clusters,
                         " clusters  ·  n = ", nrow(umap_df)),
       x = "UMAP 1", y = "UMAP 2", color = "Cluster", shape = "Sex") +
  theme_classic(base_size = 13) +
  theme(plot.title    = element_text(face = "bold", size = 15),
        plot.subtitle = element_text(color = "gray45", size = 10,
                                     margin = margin(b = 10)),
        panel.border  = element_rect(color = "gray85", fill = NA,
                                     linewidth = 0.5),
        plot.margin   = margin(15, 20, 15, 15))
ggsave(file.path(plot_dir, "UMAP.pdf"),
       p_umap, width = 9, height = 7, dpi = 600)

# =========================================================
# 6. CLUSTER x SEX ENRICHMENT
#   Global test, then per-cluster permutation with BH correction.
#   Sex is NOT a clustering variable, so this is an independent test.
# =========================================================
clust_sex_table <- feat_matrix %>%
  count(cluster, Sex) %>%
  pivot_wider(names_from = Sex, values_from = n, values_fill = 0)

# Global association test (Fisher is robust to small expected counts)
global_tab  <- table(feat_matrix$cluster, feat_matrix$Sex)
global_test <- tryCatch(fisher.test(global_tab),
                        error = function(e) chisq.test(global_tab))
cat(sprintf("\nGlobal cluster x sex test (%s): p = %.4f\n",
            global_test$method, global_test$p.value))

# Per-cluster permutation test
set.seed(42)
n_perm <- 10000
N_all  <- nrow(feat_matrix)
n_f    <- sum(feat_matrix$Sex == "F")

perm_results <- bind_rows(lapply(levels(feat_matrix$cluster), function(cl) {
  obs_f  <- sum(feat_matrix$cluster == cl & feat_matrix$Sex == "F")
  obs_m  <- sum(feat_matrix$cluster == cl & feat_matrix$Sex == "M")
  n_cl   <- obs_f + obs_m
  expect <- n_f * n_cl / N_all
  perm_f <- replicate(n_perm, sum(sample(feat_matrix$Sex, n_cl) == "F"))
  p_val  <- mean(abs(perm_f - expect) >= abs(obs_f - expect))
  data.frame(cluster = cl, n_F = obs_f, n_M = obs_m,
             p_permutation = p_val)
})) %>%
  mutate(p_BH = p.adjust(p_permutation, method = "BH"),
         p_permutation = round(p_permutation, 4),
         p_BH          = round(p_BH, 4))
print(perm_results)
write_csv(perm_results, file.path(out_dir, "Cluster_Sex_Permutation.csv"))

# Stacked bar (significance by BH-adjusted p) — bars only -> DARK palette
clust_sex_pct <- feat_matrix %>%
  count(Sex, cluster) %>%
  group_by(Sex) %>%
  mutate(pct = n / sum(n) * 100) %>%
  ungroup() %>%
  left_join(perm_results %>% select(cluster, p_BH), by = "cluster") %>%
  mutate(sig = p_BH < 0.05)

library(ggpattern)
p_clust_sex <- ggplot(clust_sex_pct,
                      aes(x = Sex, y = pct, fill = cluster, pattern = sig)) +
  geom_col_pattern(color = "black", width = 0.6,
                   pattern_fill = "black", pattern_color = "black",
                   pattern_density = 0.02, pattern_spacing = 0.05,
                   pattern_angle = 45) +
  scale_fill_manual(values = cluster_colors_dark) +
  scale_pattern_manual(values = c("TRUE" = "stripe", "FALSE" = "none"),
                       labels = c("TRUE" = "BH p < 0.05", "FALSE" = "ns"),
                       name   = "Enrichment") +
  labs(title = "Cluster Representation by Sex",
       x = "Sex", y = "% of animals", fill = "Cluster") +
  theme_classic(base_size = 13) +
  theme(plot.title = element_text(face = "bold"))
ggsave(file.path(plot_dir, "Cluster_Sex_Distribution.pdf"),
       p_clust_sex, width = 5, height = 5, dpi = 600)

# =========================================================
# 7. CLUSTER PROFILES — Z-SCORE BOXPLOTS
#   DESCRIPTIVE: these are the variables used to form the clusters, so
#   separation is expected by construction (not independent validation).
#   Independent validation = sex enrichment (sec 6) + stability (sec 4).
#   Boxes coloured by VARIABLE (Set2); faint cluster tint as panel background.
# =========================================================
profile_vars   <- feat_cols
profile_labels <- c("Distance (cm)", "Mean dist. bottom (cm)",
                    "Immobility (s)", "Normal Behavior (s)",
                    "Hyperactive State (s)", "Thrashing (s)")

profile_df <- feat_matrix %>%
  select(ID, cluster, all_of(profile_vars)) %>%
  mutate(across(all_of(profile_vars), ~ scale(.)[, 1], .names = "z_{.col}")) %>%
  pivot_longer(starts_with("z_"), names_to = "variable", values_to = "z_score") %>%
  mutate(variable = gsub("^z_", "", variable),
         variable = factor(variable, levels = profile_vars,
                           labels = profile_labels))

library(ggnewscale)

# panel background now tracks the DARK palette (faint)
bg_df <- data.frame(
  cluster  = factor(levels(profile_df$cluster)),
  bg_color = alpha(cluster_colors_dark[levels(profile_df$cluster)], 0.12)
)

p_profiles <- ggplot(profile_df, aes(x = variable, y = z_score)) +
  geom_rect(data = bg_df, aes(fill = bg_color),
            xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf,
            inherit.aes = FALSE) +
  scale_fill_identity() +
  new_scale_fill() +
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "grey30", linewidth = 0.5) +
  geom_boxplot(aes(fill = variable), alpha = 0.85, outlier.shape = NA,
               width = 0.55, color = "black", linewidth = 0.4) +
  geom_jitter(width = 0.12, size = 1.1, alpha = 0.5, color = "grey20") +
  scale_fill_brewer(palette = "Set2", guide = "none") +
  facet_wrap(~ cluster, nrow = 1,
             labeller = labeller(cluster = function(x) paste0("Cluster ", x))) +
  labs(title    = "Behavioral Cluster Profiles",
       subtitle = "Z-scores  ·  centre = median  ·  box = IQR  ·  descriptive",
       x = NULL, y = "Z-score") +
  theme_classic(base_size = 12) +
  theme(plot.title       = element_text(face = "bold", size = 14),
        plot.subtitle    = element_text(color = "grey45", size = 9),
        strip.text       = element_text(face = "bold", size = 11),
        strip.background  = element_blank(),
        axis.text.x      = element_text(angle = 40, hjust = 1, size = 8),
        axis.text.y      = element_text(size = 9),
        panel.border     = element_rect(color = "grey70", fill = NA,
                                        linewidth = 0.5),
        panel.spacing    = unit(0.8, "lines"))
ggsave(file.path(plot_dir, "Cluster_Profiles_Zscore.pdf"),
       p_profiles, width = 4 * n_clusters, height = 5, dpi = 600)

# =========================================================
# 8. BEHAVIOURAL TRANSITION MATRIX (frame-level, descriptive)
#   Standalone analysis from frame-level predictions — does NOT feed the
#   feature matrix or clustering. Bubble size/colour = P(Destination|Source).
# =========================================================
pred_list <- readRDS(file.path(base_path, "Predicted_Behaviors.rds"))
# Same exclusion as in 02_behavioral_metrics/01 (excluded_ids from config.R)
pred_list <- pred_list[!as.integer(gsub("^0*(\\d+).*", "\\1", names(pred_list))) %in% excluded_ids]

pred <- bind_rows(lapply(names(pred_list), function(nm) {
  df <- pred_list[[nm]]
  data.frame(
    ID       = as.integer(gsub("^0*(\\d+).*", "\\1", nm)),
    frame    = df$frame,
    behavior = toupper(trimws(df$behavior.smoothed)),
    stringsAsFactors = FALSE
  )
})) %>%
  filter(behavior %in% c("IM", "NB", "HS", "TR")) %>%
  left_join(feat_matrix %>% select(ID, cluster), by = "ID") %>%
  arrange(ID, frame) %>%
  # Cap analysis window: keep only the first trial_len_s seconds per animal.
  # Applies to BOTH the transition matrix and the behavioural time course.
  group_by(ID) %>%
  filter(frame - min(frame) < FPS * trial_len_s) %>%
  ungroup()

behaviors_ord <- c("IM", "NB", "HS", "TR")

# Per-cluster transition probabilities
trans_cluster <- pred %>%
  group_by(ID, cluster) %>%
  mutate(run_id = cumsum(
    behavior != lag(behavior, default = first(behavior)) |
      frame   != lag(frame,   default = first(frame) - 1) + 1)) %>%
  ungroup() %>%
  distinct(ID, cluster, run_id, behavior) %>%
  arrange(ID, run_id) %>%
  group_by(ID, cluster) %>%
  mutate(next_beh = lead(behavior)) %>%
  ungroup() %>%
  filter(!is.na(next_beh), behavior != next_beh) %>%   # drop gap self-loops
  count(cluster, behavior, next_beh) %>%
  group_by(cluster, behavior) %>%
  mutate(prob = n / sum(n)) %>%
  ungroup() %>%
  rename(Source = behavior, Destination = next_beh) %>%
  mutate(Source      = factor(Source,      levels = behaviors_ord),
         Destination = factor(Destination, levels = behaviors_ord))

# Pooled transition probabilities
trans_overall <- pred %>%
  group_by(ID) %>%
  mutate(run_id = cumsum(
    behavior != lag(behavior, default = first(behavior)) |
      frame   != lag(frame,   default = first(frame) - 1) + 1)) %>%
  ungroup() %>%
  distinct(ID, run_id, behavior) %>%
  arrange(ID, run_id) %>%
  group_by(ID) %>%
  mutate(next_beh = lead(behavior)) %>%
  ungroup() %>%
  filter(!is.na(next_beh), behavior != next_beh) %>%
  count(behavior, next_beh) %>%
  group_by(behavior) %>%
  mutate(prob = n / sum(n), cluster = "All") %>%
  ungroup() %>%
  rename(Source = behavior, Destination = next_beh) %>%
  mutate(Source      = factor(Source,      levels = behaviors_ord),
         Destination = factor(Destination, levels = behaviors_ord))

# =========================================================
# UPDATED SECTION 8 BUBBLE PLOTS
# Drop this in to replace the p_bubble_all / p_bubble_clust blocks
# in your pipeline (Section 8: BEHAVIOURAL TRANSITION MATRIX).
#
# Change: previously size AND fill were both mapped to `prob` (0-1).
# Now:
#   - fill  = prob * 100  -> "Transition (%)"  (0-100 scale)
#   - size  = n           -> "Frequency"       (raw transition count)
# This matches the reference figure's two separate legends.
# `n` (raw count) already exists in trans_overall/trans_cluster from
# the upstream count() calls, so no other code needs to change.
# =========================================================

# ---- Pooled (overall) transition bubble plot ----
p_bubble_all <- ggplot(trans_overall,
                       aes(x = Destination, y = Source,
                           size = n, fill = prob * 100)) +
  geom_point(shape = 21, color = "black") +
  scale_size_continuous(range  = c(1, 14),
                        breaks = c(1, 25, 50, 100),
                        labels = c("1", "25", "50", ">100"),
                        name   = "Frequency") +
  scale_fill_gradient(low = "#FEE090", high = "#D73027",
                      limits = c(0, 100), name = "Transition (%)") +
  labs(title    = "Behavioral Transition Matrix",
       subtitle = "Colour = P(D|S) as %  ·  Size = transition frequency (n)",
       x = "Destination (D)", y = "Source (S)") +
  theme_classic(base_size = 13) +
  theme(plot.title = element_text(face = "bold"),
        axis.text  = element_text(size = 11))
ggsave(file.path(plot_dir, "Transition_Bubble_Overall.pdf"),
       p_bubble_all, width = 6, height = 5, dpi = 600)

# ---- Per-cluster transition bubble plot ----
p_bubble_clust <- ggplot(trans_cluster,
                         aes(x = Destination, y = Source,
                             size = n, fill = prob * 100)) +
  geom_point(shape = 21, color = "black") +
  scale_size_continuous(range  = c(1, 10),
                        breaks = c(1, 25, 50, 100),
                        labels = c("1", "25", "50", ">100"),
                        name   = "Frequency") +
  scale_fill_gradient(low = "#FEE090", high = "#D73027",
                      limits = c(0, 100), name = "Transition (%)") +
  facet_wrap(~ cluster, nrow = 1, labeller = label_both) +
  labs(title    = "Transition Matrix by Cluster",
       subtitle = "Colour = P(D|S) as %  ·  Size = transition frequency (n)",
       x = "Destination (D)", y = "Source (S)") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold"),
        strip.text = element_text(face = "bold"),
        axis.text  = element_text(size = 9))
ggsave(file.path(plot_dir, "Transition_Bubble_ByCluster.pdf"),
       p_bubble_clust, width = 4 * n_clusters, height = 4, dpi = 600)

write_csv(trans_overall %>% select(-cluster),
          file.path(out_dir, "Transition_Probs_Overall.csv"))
write_csv(trans_cluster, file.path(out_dir, "Transition_Probs_ByCluster.csv"))

# =========================================================
# 8B. BEHAVIOUR ACROSS TIME, BY CLUSTER (frame-level classifier)
#   Time course of seconds-in-behaviour per 30-s bin, derived from the
#   classifier output. Descriptive only — does not feed the clustering.
#   Layout: one panel per behaviour, one line per cluster (mean +/- 95% CI).
#   Lines/points -> DARK palette; ribbon fill -> LIGHT palette.
#
#   NOTE on multi-day data: this bins frames within each ID using
#   min(frame) as the trial origin. If the RDS concatenates the three
#   testing days into one frame sequence per ID, add a day/session column
#   upstream and either facet by day or filter to a single day before this
#   step — otherwise bins will run past the 300-s trial length.
# =========================================================
bin_width_s <- 30
bin_frames  <- FPS * bin_width_s
n_bins      <- trial_len_s / bin_width_s  # 10 bins of 30 s (trial_len_s in SETTINGS)

beh_labels <- c(IM = "Immobility", NB = "Normal Behavior",
                HS = "Hyperactive State", TR = "Thrashing")

# Frames -> bins -> seconds in each behaviour, per animal x bin
tc_raw <- pred %>%
  group_by(ID) %>%
  mutate(bin = floor((frame - min(frame)) / bin_frames) + 1) %>%
  ungroup() %>%
  count(ID, cluster, bin, behavior, name = "n_frames")

time_course <- tc_raw %>%
  filter(bin >= 1, bin <= n_bins) %>%            # cap at trial_len_s (300 s)
  # fill behaviour x bin combinations that never occurred with 0 s
  complete(nesting(ID, cluster), bin = 1:n_bins,
           behavior = behaviors_ord,
           fill = list(n_frames = 0)) %>%
  mutate(seconds = n_frames / FPS,
         time_s  = bin * bin_width_s)

# Mean +/- 95% CI per cluster x behaviour x time bin
tc_summary <- time_course %>%
  group_by(cluster, behavior, time_s) %>%
  summarise(mean_s = mean(seconds, na.rm = TRUE),
            se     = sd(seconds, na.rm = TRUE) / sqrt(sum(!is.na(seconds))),
            ci_lo  = mean_s - 1.96 * se,
            ci_hi  = mean_s + 1.96 * se,
            .groups = "drop") %>%
  mutate(behavior = factor(behavior, levels = behaviors_ord,
                           labels = beh_labels[behaviors_ord]))

p_timecourse <- ggplot(tc_summary,
                       aes(x = time_s, y = mean_s,
                           color = cluster, fill = cluster)) +
  geom_ribbon(aes(ymin = pmax(0, ci_lo), ymax = ci_hi),
              alpha = 0.15, color = NA) +
  geom_line(linewidth = 1) +
  geom_point(size = 1.5) +
  scale_color_manual(values = cluster_colors_dark) +
  scale_fill_manual(values  = cluster_colors) +
  scale_x_continuous(breaks = seq(bin_width_s,
                                  max(tc_summary$time_s), by = 60)) +
  facet_wrap(~ behavior, scales = "free_y", nrow = 2) +
  labs(title    = "Behavioral Time Course by Cluster",
       subtitle = "Seconds per 30-s bin  ·  mean ± 95% CI  ·  classifier-derived",
       x = "Time (s)", y = "Time in behavior (s)",
       color = "Cluster", fill = "Cluster") +
  theme_classic(base_size = 12) +
  theme(plot.title  = element_text(face = "bold"),
        strip.text  = element_text(face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(plot_dir, "Behavior_TimeCourse_byCluster.pdf"),
       p_timecourse, width = 9, height = 6, dpi = 600)
write_csv(tc_summary,
          file.path(out_dir, "Behavior_TimeCourse_byCluster.csv"))

# ---- One standalone PDF per behavioural state (clusters as lines) ----------
for (bh in behaviors_ord) {
  lbl <- beh_labels[[bh]]
  d   <- tc_summary %>% filter(behavior == lbl)
  
  p_bh <- ggplot(d, aes(x = time_s, y = mean_s,
                        color = cluster, fill = cluster)) +
    geom_ribbon(aes(ymin = pmax(0, ci_lo), ymax = ci_hi),
                alpha = 0.15, color = NA) +
    geom_line(linewidth = 1.2) +
    geom_point(size = 2.5) +
    scale_color_manual(values = cluster_colors_dark) +
    scale_fill_manual(values  = cluster_colors) +
    scale_x_continuous(breaks = seq(bin_width_s, max(d$time_s),
                                    by = bin_width_s)) +
    labs(title    = lbl,
         subtitle = "Mean ± 95% CI per cluster",
         x = "Time (s)", y = lbl, color = "Cluster", fill = "Cluster") +
    theme_classic(base_size = 14) +
    theme(plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(color = "gray40"),
          axis.text.x   = element_text(angle = 45, hjust = 1))
  
  ggsave(file.path(plot_dir, paste0("TimeCourse_", bh, ".pdf")),
         p_bh, width = 9, height = 5, dpi = 600)
}

# =========================================================
# 8C. LOCOMOTOR TIME COURSE, BY CLUSTER (30-s tracking bins)
#   Distance travelled & mean distance from bottom were 2 of the 6
#   clustering features. The frame-level RDS has no tracking data, so
#   these come from the 30-s BINNED tracking file. Descriptive only.
#   Lines/points -> DARK palette; ribbon fill -> LIGHT palette.
# =========================================================
loco_30s <- read_csv(file.path(base_path, "NTT_30sec_with_behaviors.csv"),
                     show_col_types = FALSE) %>%
  mutate(ID                  = as.integer(ID),
         Distance_cm         = Distance_m * 100,
         Mean_dist_bottom_cm = Mean_dist_from_bottom_m * 100) %>%
  left_join(feat_matrix %>% select(ID, cluster), by = "ID") %>%
  filter(!is.na(cluster), bin >= 1, bin <= n_bins) %>%   # cap at trial_len_s
  mutate(time_s = bin * bin_width_s)

# long form for the two locomotor measures
loco_vars   <- c(Distance_cm = "Distance travelled (cm)",
                 Mean_dist_bottom_cm = "Mean dist. from bottom (cm)")

loco_long <- loco_30s %>%
  select(ID, cluster, time_s, all_of(names(loco_vars))) %>%
  pivot_longer(all_of(names(loco_vars)),
               names_to = "measure", values_to = "value") %>%
  mutate(measure = factor(measure, levels = names(loco_vars),
                          labels = loco_vars))

# mean +/- 95% CI per cluster x measure x time bin
loco_summary <- loco_long %>%
  group_by(cluster, measure, time_s) %>%
  summarise(mean_v = mean(value, na.rm = TRUE),
            se     = sd(value, na.rm = TRUE) / sqrt(sum(!is.na(value))),
            ci_lo  = mean_v - 1.96 * se,
            ci_hi  = mean_v + 1.96 * se,
            .groups = "drop")
write_csv(loco_summary,
          file.path(out_dir, "Locomotor_TimeCourse_byCluster.csv"))

# faceted (2 panels) — same style as behaviour time course
p_loco <- ggplot(loco_summary,
                 aes(x = time_s, y = mean_v, color = cluster, fill = cluster)) +
  geom_ribbon(aes(ymin = ci_lo, ymax = ci_hi), alpha = 0.15, color = NA) +
  geom_line(linewidth = 1) +
  geom_point(size = 1.5) +
  scale_color_manual(values = cluster_colors_dark) +
  scale_fill_manual(values  = cluster_colors) +
  scale_x_continuous(breaks = seq(bin_width_s, max(loco_summary$time_s),
                                  by = 60)) +
  facet_wrap(~ measure, scales = "free_y", nrow = 1) +
  labs(title    = "Locomotor Time Course by Cluster",
       subtitle = "Per 30-s bin  ·  mean ± 95% CI  ·  tracking-derived",
       x = "Time (s)", y = NULL, color = "Cluster", fill = "Cluster") +
  theme_classic(base_size = 12) +
  theme(plot.title  = element_text(face = "bold"),
        strip.text  = element_text(face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(plot_dir, "Locomotor_TimeCourse_byCluster.pdf"),
       p_loco, width = 9, height = 4.5, dpi = 600)

# standalone PDF per locomotor measure
for (mv in names(loco_vars)) {
  lbl <- loco_vars[[mv]]
  d   <- loco_summary %>% filter(measure == lbl)
  
  p_mv <- ggplot(d, aes(x = time_s, y = mean_v,
                        color = cluster, fill = cluster)) +
    geom_ribbon(aes(ymin = ci_lo, ymax = ci_hi), alpha = 0.15, color = NA) +
    geom_line(linewidth = 1.2) +
    geom_point(size = 2.5) +
    scale_color_manual(values = cluster_colors_dark) +
    scale_fill_manual(values  = cluster_colors) +
    scale_x_continuous(breaks = seq(bin_width_s, max(d$time_s),
                                    by = bin_width_s)) +
    labs(title    = lbl,
         subtitle = "Mean ± 95% CI per cluster",
         x = "Time (s)", y = lbl, color = "Cluster", fill = "Cluster") +
    theme_classic(base_size = 14) +
    theme(plot.title    = element_text(face = "bold"),
          plot.subtitle = element_text(color = "gray40"),
          axis.text.x   = element_text(angle = 45, hjust = 1))
  
  ggsave(file.path(plot_dir, paste0("TimeCourse_", mv, ".pdf")),
         p_mv, width = 9, height = 5, dpi = 600)
}

# =========================================================
# 9. CLUSTER SUMMARY TABLE + MEANS PLOT
#   Tukey letters are DESCRIPTIVE (clustering variables -> expected
#   separation). Reported for transparency, not as independent inference.
#   Bars -> LIGHT palette; individual points -> DARK palette (borderless).
# =========================================================
cluster_summary_fmt <- feat_matrix %>%
  select(cluster, all_of(profile_vars)) %>%
  group_by(cluster) %>%
  summarise(n = n(),
            across(all_of(profile_vars), ~ paste0(
              round(mean(.x, na.rm = TRUE), 2), " ± ",
              round(sd(.x,   na.rm = TRUE), 2))),
            .groups = "drop")
colnames(cluster_summary_fmt) <- c("Cluster", "N", profile_labels)
print(cluster_summary_fmt)
write_csv(cluster_summary_fmt, file.path(out_dir, "Cluster_Parameter_Means.csv"))

# Per-animal long frame for the means plot
cluster_plot_df_raw <- feat_matrix %>%
  select(cluster, all_of(profile_vars)) %>%
  pivot_longer(all_of(profile_vars), names_to = "variable", values_to = "value") %>%
  mutate(variable = factor(variable, levels = profile_vars,
                           labels = profile_labels))

library(emmeans)
library(multcomp)
library(multcompView)

# ANOVA + Tukey compact letter display per parameter
cld_all <- bind_rows(lapply(seq_along(profile_vars), function(i) {
  v   <- profile_vars[i]
  lbl <- profile_labels[i]
  tmp <- feat_matrix %>%
    filter(!is.na(.data[[v]])) %>%
    mutate(cluster = factor(cluster))
  if (nlevels(droplevels(tmp$cluster)) < 2) return(NULL)
  m   <- aov(reformulate("cluster", response = v), data = tmp)
  emm <- emmeans(m, ~ cluster)
  cld(emm, adjust = "tukey", Letters = letters, reversed = FALSE) %>%
    as.data.frame() %>%
    mutate(variable = factor(lbl, levels = profile_labels),
           .group   = trimws(.group))
}))

letter_pos <- cluster_plot_df_raw %>%
  group_by(variable, cluster) %>%
  summarise(y_max = max(value, na.rm = TRUE), .groups = "drop") %>%
  group_by(variable) %>%
  mutate(y_letter = max(y_max) * 1.08) %>%
  ungroup()

cld_all <- cld_all %>%
  mutate(cluster = factor(cluster)) %>%
  left_join(letter_pos, by = c("variable", "cluster"))

p_cluster_means <- ggplot(cluster_plot_df_raw,
                          aes(x = cluster, y = value, fill = cluster)) +
  stat_summary(fun = mean, geom = "bar", color = NA, width = 0.6) +
  stat_summary(fun.data = mean_se, geom = "errorbar",
               width = 0.15, linewidth = 0.5) +
  geom_jitter(aes(color = cluster), width = 0.1, alpha = 0.7, size = 1.8,
              shape = 16, show.legend = FALSE) +
  geom_text(data = cld_all,
            aes(x = cluster, y = y_letter, label = .group),
            inherit.aes = FALSE, size = 4, fontface = "bold") +
  scale_fill_manual(values = cluster_colors,      guide = "none") +
  scale_color_manual(values = cluster_colors_dark, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.15))) +
  coord_cartesian(ylim = c(0, NA)) +
  facet_wrap(~ variable, scales = "free_y", nrow = 2) +
  labs(title    = "Cluster Means per Parameter",
       subtitle = "Mean ± SE  ·  letters = Tukey HSD (p < 0.05, descriptive)",
       x = "Cluster", y = NULL) +
  theme_classic(base_size = 12) +
  theme(plot.title       = element_text(face = "bold"),
        plot.subtitle    = element_text(color = "grey45", size = 9),
        strip.text       = element_text(face = "bold", size = 9),
        strip.background  = element_blank(),
        panel.border     = element_rect(color = "grey70", fill = NA,
                                        linewidth = 0.4))
ggsave(file.path(plot_dir, "Cluster_Parameter_Means.pdf"),
       p_cluster_means, width = 14, height = 6, dpi = 600)

# Omnibus ANOVA per parameter (F, df1/df2, p)
anova_omnibus <- bind_rows(lapply(seq_along(profile_vars), function(i) {
  v   <- profile_vars[i]
  lbl <- profile_labels[i]
  tmp <- feat_matrix %>%
    filter(!is.na(.data[[v]])) %>%
    mutate(cluster = factor(cluster))
  if (nlevels(droplevels(tmp$cluster)) < 2) return(NULL)
  m <- aov(reformulate("cluster", response = v), data = tmp)
  s <- summary(m)[[1]]            # row 1 = cluster, row 2 = Residuals
  data.frame(
    variable = lbl,
    df1      = s[1, "Df"],
    df2      = s[2, "Df"],
    F        = round(s[1, "F value"], 3),
    p_value  = round(s[1, "Pr(>F)"], 4)
  )
}))
write_csv(anova_omnibus, file.path(out_dir, "Cluster_ANOVA_Omnibus.csv"))

# Pairwise Tukey comparisons with exact p-values, per parameter
pairwise_all <- bind_rows(lapply(seq_along(profile_vars), function(i) {
  v   <- profile_vars[i]
  lbl <- profile_labels[i]
  tmp <- feat_matrix %>%
    filter(!is.na(.data[[v]])) %>%
    mutate(cluster = factor(cluster))
  if (nlevels(droplevels(tmp$cluster)) < 2) return(NULL)
  m   <- aov(reformulate("cluster", response = v), data = tmp)
  emm <- emmeans(m, ~ cluster)
  as.data.frame(pairs(emm, adjust = "tukey")) %>%
    mutate(variable = lbl, .before = 1) %>%
    rename(p_value = p.value)
}))
write_csv(pairwise_all, file.path(out_dir, "Cluster_ANOVA_Pairwise.csv"))

# =========================================================
# 10. EXCEL REPORT
# =========================================================
write_xlsx(
  list(
    Feature_Matrix      = feat_matrix,
    Louvain_kMetrics    = k_metrics,
    Cluster_Stability   = stability_df,
    Cluster_Sex_Perm    = perm_results,
    Cluster_Sex_Table   = as.data.frame(clust_sex_table),
    Cluster_Means       = cluster_summary_fmt,
    Transition_Overall  = as.data.frame(trans_overall),
    Transition_Cluster  = as.data.frame(trans_cluster),
    Behavior_TimeCourse = as.data.frame(tc_summary),
    Locomotor_TimeCourse = as.data.frame(loco_summary),
    UMAP_coords         = umap_df,
    ANOVA_Omnibus   = anova_omnibus,
    ANOVA_Pairwise  = pairwise_all
  ),
  file.path(out_dir, "Behavioral_Phenotyping_Results.xlsx")
)

cat("\nBehavioral phenotyping (summary-only) completed.\n")
cat("  Outputs ->", out_dir, "\n")


# =========================================================
# 7B. INDEPENDENT (HELD-OUT) CLUSTER VALIDATION
#   Variables NOT used to build the clusters -> a significant
#   cluster effect here is non-circular evidence the phenotypes
#   are real. Avoid rescaled versions of inputs (mean speed~distance,
#   time_immobile~IM, top/bottom time~dist-from-bottom).
# =========================================================
holdout_vars   <- c("Max_speed_cm_s","Acceleration_time_s","Tortuosity_time_s",
                    "Absolute_turn_angle_deg","Meander_deg_per_m")
holdout_labels <- c("Max speed (cm/s)","Acceleration (s)","Tortuosity (s)",
                    "Absolute turn angle (deg)","Meander (deg/m)")

holdout_raw <- df_5min %>%
  mutate(ID = as.integer(ID), Max_speed_cm_s = Max_speed_m_s * 100) %>%
  select(ID, all_of(holdout_vars)) %>%
  left_join(feat_matrix %>% select(ID, cluster), by = "ID") %>%
  filter(!is.na(cluster))

# Omnibus ANOVA + FDR across the held-out set
holdout_anova <- bind_rows(lapply(seq_along(holdout_vars), function(i){
  v <- holdout_vars[i]
  tmp <- holdout_raw %>% filter(!is.na(.data[[v]]))
  s <- summary(aov(reformulate("cluster", response = v), data = tmp))[[1]]
  data.frame(variable = holdout_labels[i], df1 = s[1,"Df"], df2 = s[2,"Df"],
             F = round(s[1,"F value"],3), p_value = s[1,"Pr(>F)"])
})) %>% mutate(p_FDR = round(p.adjust(p_value,"BH"),4), p_value = round(p_value,4))
print(holdout_anova)
write_csv(holdout_anova, file.path(out_dir, "Cluster_Holdout_Validation.csv"))

# Tukey CLD + matching-style plot (light bars / dark points, like Sec 9)
holdout_cld <- bind_rows(lapply(seq_along(holdout_vars), function(i){
  v <- holdout_vars[i]
  tmp <- holdout_raw %>% filter(!is.na(.data[[v]]))
  emm <- emmeans(aov(reformulate("cluster", response = v), data = tmp), ~ cluster)
  cld(emm, adjust="tukey", Letters=letters) %>% as.data.frame() %>%
    mutate(variable = factor(holdout_labels[i], levels=holdout_labels),
           .group = trimws(.group))
}))
holdout_long <- holdout_raw %>%
  pivot_longer(all_of(holdout_vars), names_to="variable", values_to="value") %>%
  mutate(variable = factor(variable, levels=holdout_vars, labels=holdout_labels))
ho_pos <- holdout_long %>% group_by(variable) %>%
  mutate(y_letter = max(value, na.rm=TRUE) * 1.08) %>%
  group_by(variable, cluster) %>% slice(1) %>% ungroup()
holdout_cld <- holdout_cld %>% mutate(cluster=factor(cluster)) %>%
  left_join(ho_pos %>% select(variable, cluster, y_letter),
            by=c("variable","cluster"))

p_holdout <- ggplot(holdout_long, aes(cluster, value, fill=cluster)) +
  stat_summary(fun=mean, geom="bar", width=0.6) +
  stat_summary(fun.data=mean_se, geom="errorbar", width=0.15) +
  geom_jitter(aes(color=cluster), width=0.1, alpha=0.7, size=1.8, show.legend=FALSE) +
  geom_text(data=holdout_cld, aes(cluster, y_letter, label=.group),
            inherit.aes=FALSE, fontface="bold", size=4) +
  scale_fill_manual(values=cluster_colors, guide="none") +
  scale_color_manual(values=cluster_colors_dark, guide="none") +
  facet_wrap(~variable, scales="free_y", nrow=2) +
  labs(title="Independent (held-out) cluster validation",
       subtitle="Variables NOT used for clustering · Tukey HSD (valid inference)",
       x="Cluster", y=NULL) +
  theme_classic(base_size=12) +
  theme(plot.title=element_text(face="bold"), strip.background=element_blank())
ggsave(file.path(plot_dir, "Cluster_Holdout_Validation.pdf"), p_holdout,
       width=12, height=6, dpi=600)

# =========================================================
# 7B-TABLE — Supplementary table for the held-out validation
#   Per-cluster mean ± SEM with Tukey letter + omnibus F, p, FDR.
#   Run immediately after the Section 7B block.
# =========================================================
fmt_num <- function(x, sig = 3) formatC(signif(x, sig), format = "fg", big.mark = ",")

ho_cells <- holdout_long %>%
  group_by(variable, cluster) %>%
  summarise(mean = mean(value, na.rm = TRUE),
            sem  = sd(value, na.rm = TRUE) / sqrt(sum(!is.na(value))),
            .groups = "drop") %>%
  left_join(holdout_cld %>% select(variable, cluster, .group),
            by = c("variable", "cluster")) %>%
  mutate(cell = paste0(fmt_num(mean), " ± ", fmt_num(sem, 2), " ", .group)) %>%
  select(variable, cluster, cell) %>%
  pivot_wider(names_from = cluster, values_from = cell, names_prefix = "Cluster ")

ho_stats <- holdout_anova %>%
  transmute(variable,
            `F (df1, df2)` = sprintf("%.2f (%d, %d)", F, df1, df2),
            p       = ifelse(p_value < 0.001, "<0.001", sprintf("%.3f", p_value)),
            `p_FDR` = ifelse(p_FDR  < 0.001, "<0.001", sprintf("%.3f", p_FDR)))

holdout_table <- ho_cells %>%
  left_join(ho_stats, by = "variable") %>%
  rename(Measure = variable)

print(holdout_table)
write_csv(holdout_table, file.path(out_dir, "TableS_Holdout_Validation.csv"))
writexl::write_xlsx(holdout_table, file.path(out_dir, "TableS_Holdout_Validation.xlsx"))