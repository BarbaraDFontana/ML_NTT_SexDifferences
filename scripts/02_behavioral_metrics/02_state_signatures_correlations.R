# =====================================================================
# 02 - Behavioural signatures of the ML states
# Fontana et al. - Sex differences in zebrafish novel tank behaviour
# https://github.com/BarbaraDFontana/ML_NTT_SexDifferences
# ---------------------------------------------------------------------
# Purpose : state time budget and Pearson correlations between state occupancy and conventional metrics
# Inputs  : data/NTT_5min_with_behaviors.csv, data/ID.xlsx
# Outputs : results/NTT_Combined_Exploration/
# Paper   : Fig. 1A, Fig. 1C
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
# NTT — COMBINED (M + F) CORRELATIONS  +  ML-PARAMETER EXPLORATION
# ---------------------------------------------------------
# Part A : ONE pooled (Female + Male) Pearson correlation matrix
#          (replaces the old split upper=F / lower=M design).
#
# Part B : "What do the ML states mean?" — profiles the four
#          machine-learning behavioural states against the
#          measured kinematic / locomotor variables so the data
#          shows what each state corresponds to.
#
#          NB = Normal behaviour / baseline exploration
#          HS = Hyperactive state
#          TR = Thrashing
#          IM = Immobility
#
#   B1  State time budget (mean +/- SE, % of total state time)
#   B2  Behavioural SIGNATURE heatmap  (states x kinematics, Pearson r)
#   B3  PCA map — where each state sits in kinematic space
#   B4  Inter-state correlation matrix (do the states trade off?)
#   B5  Standardised multiple regression (defining features per state)
# =========================================================

library(dplyr)
library(readr)
library(readxl)
library(tidyr)
library(tibble)
library(ggplot2)
library(writexl)
library(broom)
# car is optional (used only for VIF in Part B5); script runs without it.
has_car <- requireNamespace("car", quietly = TRUE)

# =========================================================
# PATHS
# =========================================================
base_path  <- DATA_DIR
out_dir   <- file.path(RESULTS_DIR, "NTT_Combined_Exploration")
plot_dir  <- file.path(out_dir, "Plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# =========================================================
# LOAD & PREPARE DATA   (same pipeline as the sex-difference script)
# =========================================================
df <- read_csv(file.path(base_path, "NTT_5min_with_behaviors.csv"),
               show_col_types = FALSE) %>%
  mutate(ID = sprintf("%02d", as.integer(ID)))

id_df <- read_excel(file.path(base_path, "ID.xlsx")) %>%
  mutate(ID = sprintf("%02d", as.integer(ID)))

df <- df %>%
  left_join(id_df, by = "ID") %>%
  mutate(
    Sex                      = factor(Sex, levels = c("F", "M")),
    Distance_cm              = Distance_m * 100,
    Mean_speed_cm_s          = Mean_speed_m_s * 100,
    Mean_dist_from_bottom_cm = Mean_dist_from_bottom_m * 100,
    Max_speed_cm_s           = Max_speed_m_s * 100
  )
check_n_per_sex(df, "02_state_signatures")

# =========================================================
# VARIABLE SETS  (edit here to taste)
# =========================================================
# The 4 ML behavioural states (named vector: short code -> column)
ml_states <- c(NB = "NB_time_s", HS = "HS_time_s",
               TR = "TR_time_s", IM = "IM_time_s")

state_label <- c(
  NB = "NB — normal / baseline",
  HS = "HS — hyperactive",
  TR = "TR — thrashing",
  IM = "IM — immobility"
)
state_order <- c("NB", "HS", "TR", "IM")   # calm -> hyper -> thrash -> freeze

# Kinematic / locomotor variables the states are profiled against
kinematic_vars <- c(
  "Distance_cm", "Mean_speed_cm_s", "Max_speed_cm_s", "Time_immobile_s",
  "Acceleration_time_s", "Tortuosity_time_s", "Absolute_turn_angle_deg",
  "Meander_deg_per_m", "Mean_dist_from_bottom_cm"
)

# ALL parameters to correlate against the 4 ML states (Part B2 signature).
# This is the "every variable vs NB/HS/TR/IM" view. The 4 states are NOT
# listed here (state-vs-state lives in the inter-state matrix, Part B4) --
# add them to this vector if you want those rows too.
signature_vars <- c(
  "Distance_cm", "Mean_speed_cm_s", "Max_speed_cm_s", "Time_immobile_s",
  "Acceleration_time_s", "Tortuosity_time_s", "Absolute_turn_angle_deg",
  "Meander_deg_per_m", "Mean_dist_from_bottom_cm"
)

# Variables shown in the single COMBINED correlation matrix (Part A).
# Includes the 4 states + the main kinematics so the matrix itself
# already exposes the state <-> kinematics structure.
cor_variables <- c(
  "Distance_cm", "Mean_speed_cm_s", "Max_speed_cm_s", "Time_immobile_s",
  "Acceleration_time_s", "Tortuosity_time_s", "Absolute_turn_angle_deg",
  "Meander_deg_per_m", "Mean_dist_from_bottom_cm",
  "NB_time_s", "HS_time_s", "TR_time_s", "IM_time_s"
)

# Predictors for the standardised regression (Part B5).
# Kept deliberately small & low-redundancy to limit collinearity.
reg_predictors <- c(
  "Mean_speed_cm_s", "Max_speed_cm_s", "Time_immobile_s",
  "Absolute_turn_angle_deg", "Meander_deg_per_m", "Mean_dist_from_bottom_cm"
)

# Pretty labels for plots
var_labels <- c(
  Distance_cm = "Distance (cm)", Mean_speed_cm_s = "Mean speed (cm/s)",
  Max_speed_cm_s = "Max speed (cm/s)", Time_immobile_s = "Time immobile (s)",
  Acceleration_time_s = "Acceleration time (s)", Tortuosity_time_s = "Tortuosity time (s)",
  Absolute_turn_angle_deg = "Abs. turn angle (deg)", Meander_deg_per_m = "Meander (deg/m)",
  Mean_dist_from_bottom_cm = "Mean dist. from bottom (cm)",
  Top_time_s = "Top time (s)", Middle_time_s = "Middle time (s)",
  Bottom_time_s = "Bottom time (s)",
  Top_entries = "Top entries (n)", Middle_entries = "Middle entries (n)",
  Bottom_entries = "Bottom entries (n)",
  NB_time_s = "NB time (s)", HS_time_s = "HS time (s)",
  TR_time_s = "TR time (s)", IM_time_s = "IM time (s)"
)
lab <- function(v) ifelse(v %in% names(var_labels), unname(var_labels[v]), v)

# Keep only columns that actually exist (robust to minor schema diffs)
ml_states      <- ml_states[ml_states %in% names(df)]
state_order    <- intersect(state_order, names(ml_states))
kinematic_vars <- intersect(kinematic_vars, names(df))
cor_variables  <- intersect(cor_variables,  names(df))
reg_predictors <- intersect(reg_predictors, names(df))
signature_vars <- intersect(signature_vars, names(df))
if (length(signature_vars) < 2) signature_vars <- kinematic_vars  # safe fallback

stopifnot(length(ml_states) >= 2, length(kinematic_vars) >= 2,
          length(cor_variables) >= 2)

# =========================================================
# HELPERS
# =========================================================
stars_p <- function(p) {
  ifelse(is.na(p), "",
  ifelse(p < 0.001, "***",
  ifelse(p < 0.01,  "**",
  ifelse(p < 0.05,  "*", ""))))
}

# Safe pairwise Pearson correlation (returns r, p, n)
safe_cor <- function(x, y) {
  ok <- complete.cases(x, y)
  if (sum(ok) > 3 && sd(x[ok]) > 0 && sd(y[ok]) > 0) {
    ct <- cor.test(x[ok], y[ok], method = "pearson")
    list(r = unname(ct$estimate), p = ct$p.value, n = sum(ok))
  } else {
    list(r = NA_real_, p = NA_real_, n = sum(ok))
  }
}

# Square r & p matrices for a set of variables (pooled across all rows)
cor_matrix_with_p <- function(data, vars) {
  mat_r <- matrix(NA_real_, length(vars), length(vars), dimnames = list(vars, vars))
  mat_p <- mat_r
  for (i in seq_along(vars)) for (j in seq_along(vars)) {
    ct <- safe_cor(data[[vars[i]]], data[[vars[j]]])
    mat_r[i, j] <- ct$r
    mat_p[i, j] <- ct$p
  }
  list(r = mat_r, p = mat_p)
}

# Diverging palette (red = negative, blue = positive), matches old script
cor_palette <- c("#D73027", "#F46D43", "#FDAE61", "#FEE090", "white",
                 "#E0F3F8", "#ABD9E9", "#74ADD1", "#4575B4")

sex_colors <- c(F = "#B98FCB", M = "#5FCFD2")   # only used if you facet by Sex

# =========================================================
# PART A — ONE COMBINED (F + M) CORRELATION MATRIX
# =========================================================
res_all <- cor_matrix_with_p(df, cor_variables)   # <- pooled: ALL fish, both sexes
n_var   <- length(cor_variables)
n_fish  <- sum(complete.cases(df[, cor_variables]))

idx <- expand.grid(i = seq_len(n_var), j = seq_len(n_var))
mat_long <- idx %>%
  mutate(
    r     = res_all$r[cbind(i, j)],
    p     = res_all$p[cbind(i, j)],
    r     = ifelse(i == j, NA_real_, r),          # blank the diagonal
    star  = ifelse(i == j, "", stars_p(p)),
    label = ifelse(i == j, "", paste0(formatC(r, format = "f", digits = 2), star)),
    x     = j, y = i
  )

p_combined <- ggplot(mat_long, aes(x = x, y = y, fill = r)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = label), size = 2.8, color = "black") +
  scale_fill_gradientn(colours = cor_palette, limits = c(-1, 1),
                       name = "Pearson r", na.value = "grey95") +
  scale_x_continuous(breaks = seq_len(n_var), labels = lab(cor_variables),
                     expand = c(0.01, 0.01), position = "top") +
  scale_y_reverse(breaks = seq_len(n_var), labels = lab(cor_variables),
                  expand = c(0.01, 0.01)) +
  coord_fixed() +
  labs(title = sprintf("Correlation matrix — Female + Male combined (n = %d)", n_fish),
       subtitle = "Pearson r; * p<.05  ** p<.01  *** p<.001 (uncorrected)") +
  theme_minimal(base_size = 11) +
  theme(
    axis.text.x  = element_text(angle = 45, hjust = 0, size = 9),
    axis.text.y  = element_text(size = 9),
    axis.title   = element_blank(),
    panel.grid   = element_blank(),
    plot.title   = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey30"),
    legend.position = "right"
  )

ggsave(file.path(plot_dir, "CorrelationMatrix_Combined.pdf"),
       p_combined, width = 11, height = 10, dpi = 600)

# =========================================================
# PART B1 — STATE TIME BUDGET (how much time in each ML state)
# =========================================================
budget_long <- df %>%
  select(ID, all_of(unname(ml_states))) %>%
  pivot_longer(-ID, names_to = "col", values_to = "value") %>%
  mutate(State = factor(names(ml_states)[match(col, ml_states)],
                        levels = state_order)) %>%
  filter(!is.na(value))

# % of total *state* time per fish (NB+HS+TR+IM), then averaged
budget_pct <- df %>%
  select(ID, all_of(unname(ml_states))) %>%
  mutate(total = rowSums(across(all_of(unname(ml_states))), na.rm = TRUE)) %>%
  pivot_longer(c(-ID, -total), names_to = "col", values_to = "value") %>%
  mutate(State = factor(names(ml_states)[match(col, ml_states)], levels = state_order),
         pct   = ifelse(total > 0, 100 * value / total, NA_real_))

state_budget <- budget_long %>%
  group_by(State) %>%
  summarise(n = sum(!is.na(value)),
            mean_s = mean(value, na.rm = TRUE),
            sd_s   = sd(value,  na.rm = TRUE),
            se_s   = sd_s / sqrt(n),
            .groups = "drop") %>%
  left_join(budget_pct %>% group_by(State) %>%
              summarise(mean_pct = mean(pct, na.rm = TRUE), .groups = "drop"),
            by = "State")

p_budget <- ggplot(state_budget, aes(x = State, y = mean_s, fill = State)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = mean_s - se_s, ymax = mean_s + se_s), width = 0.18) +
  geom_jitter(data = budget_long, aes(x = State, y = value),
              inherit.aes = FALSE, width = 0.1, alpha = 0.5, size = 1.6, shape = 16) +
  geom_text(aes(label = sprintf("%.0f%%", mean_pct), y = mean_s + se_s),
            vjust = -0.6, size = 3.4) +
  scale_x_discrete(labels = state_label[state_order]) +
  labs(title = "Time budget across ML behavioural states",
       x = NULL, y = "Time in state (s)") +
  theme_classic(base_size = 13) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", hjust = 0.5),
        axis.text.x = element_text(angle = 15, hjust = 1))

ggsave(file.path(plot_dir, "State_TimeBudget.pdf"), p_budget,
       width = 6.5, height = 5, dpi = 600)

# =========================================================
# PART B2 — BEHAVIOURAL SIGNATURE  (ALL parameters x the 4 ML states, Pearson r)
#   THIS is the core "what does each state mean?" output:
#   every variable in `signature_vars` correlated against NB / HS / TR / IM.
# =========================================================
sig_rows <- list()
for (s in names(ml_states)) {
  for (f in signature_vars) {
    ct <- safe_cor(df[[ ml_states[s] ]], df[[f]])
    sig_rows[[length(sig_rows) + 1]] <-
      data.frame(State = s, Feature = f, r = ct$r, p = ct$p, n = ct$n)
  }
}
signature_long <- bind_rows(sig_rows) %>%
  mutate(State   = factor(State, levels = rev(state_order)),       # NB at top, IM at bottom
         Feature = factor(Feature, levels = signature_vars),       # first variable at left
         star    = stars_p(p),
         label   = ifelse(is.na(r), "", paste0(formatC(r, format = "f", digits = 2), star)))

# 4 ML states on rows, parameters across columns
p_signature <- ggplot(signature_long, aes(x = Feature, y = State, fill = r)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = label), size = 3.0, color = "black") +
  scale_fill_gradientn(colours = cor_palette, limits = c(-1, 1),
                       name = "Pearson r", na.value = "grey95") +
  scale_x_discrete(labels = lab(signature_vars)) +
  scale_y_discrete(labels = state_label[rev(state_order)]) +
  labs(title = "Correlation of every parameter with the 4 ML states",
       subtitle = "Pearson r, pooled F+M;  * p<.05  ** p<.01  *** p<.001 (uncorrected)",
       x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(size = 9, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 11, face = "bold"),
        panel.grid = element_blank(),
        plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey30"))

ggsave(file.path(plot_dir, "State_Signature_Heatmap.pdf"), p_signature,
       width = 10, height = 5, dpi = 600)

# =========================================================
# PART B3 — PCA MAP: where each state sits in kinematic space
#   Features positioned by their PC1/PC2 loadings; each state
#   positioned by the correlation of its time with PC1/PC2 scores.
#   States that point the same way as a feature co-vary with it.
# =========================================================
keep <- df %>%
  select(ID, all_of(unique(c(kinematic_vars, unname(ml_states))))) %>%
  drop_na()

# drop any zero-variance column (prcomp with scale.=TRUE would error)
kin_pca <- kinematic_vars[sapply(keep[kinematic_vars], function(z) sd(z) > 0)]
pca_map_ok <- nrow(keep) > (length(kin_pca) + 1) && length(kin_pca) >= 2
if (pca_map_ok) {
  pca <- prcomp(keep[, kin_pca], center = TRUE, scale. = TRUE)
  ve  <- 100 * (pca$sdev^2) / sum(pca$sdev^2)
  scores <- as.data.frame(pca$x[, 1:2]); names(scores) <- c("PC1", "PC2")

  load <- as.data.frame(pca$rotation[, 1:2])
  names(load) <- c("PC1", "PC2")
  load$Feature <- rownames(load)

  state_pos <- bind_rows(lapply(names(ml_states), function(s) {
    data.frame(State = s,
               PC1 = cor(keep[[ ml_states[s] ]], scores$PC1, use = "complete.obs"),
               PC2 = cor(keep[[ ml_states[s] ]], scores$PC2, use = "complete.obs"))
  }))

  # scale features & states into a shared display space
  sf <- 2.6
  load$PC1d <- load$PC1 * sf; load$PC2d <- load$PC2 * sf
  state_pos$PC1d <- state_pos$PC1 * sf; state_pos$PC2d <- state_pos$PC2 * sf

  p_pca <- ggplot() +
    geom_hline(yintercept = 0, color = "grey85") +
    geom_vline(xintercept = 0, color = "grey85") +
    geom_segment(data = load, aes(x = 0, y = 0, xend = PC1d, yend = PC2d),
                 arrow = arrow(length = unit(0.16, "cm")),
                 color = "grey55", linewidth = 0.4) +
    geom_text(data = load, aes(x = PC1d, y = PC2d, label = lab(Feature)),
              size = 2.9, color = "grey35", vjust = -0.4) +
    geom_point(data = state_pos, aes(x = PC1d, y = PC2d, color = State),
               size = 4, shape = 18) +
    geom_text(data = state_pos, aes(x = PC1d, y = PC2d, label = State, color = State),
              fontface = "bold", size = 4.2, vjust = -0.9, show.legend = FALSE) +
    coord_equal() +
    labs(title = "Kinematic PCA map of ML states",
         subtitle = "Grey = kinematic loadings; diamonds = states (corr. with PC scores)",
         x = sprintf("PC1 (%.0f%%)", ve[1]),
         y = sprintf("PC2 (%.0f%%)", ve[2])) +
    theme_classic(base_size = 12) +
    theme(legend.position = "none",
          plot.title = element_text(face = "bold", hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey30"))

  ggsave(file.path(plot_dir, "State_PCA_map.pdf"), p_pca,
         width = 7.5, height = 6.5, dpi = 600)

  pca_loadings_tbl <- load %>%
    transmute(Feature, PC1 = round(PC1, 3), PC2 = round(PC2, 3))
  pca_var_tbl <- tibble(PC = paste0("PC", seq_along(ve)),
                        Var_explained_pct = round(ve, 2))
  state_pca_tbl <- state_pos %>%
    transmute(State, PC1_corr = round(PC1, 3), PC2_corr = round(PC2, 3))
} else {
  warning("Not enough complete cases for PCA map; skipping Part B3.")
  pca_loadings_tbl <- tibble(); pca_var_tbl <- tibble(); state_pca_tbl <- tibble()
}

# =========================================================
# PART B4 — INTER-STATE CORRELATIONS (do states trade off?)
# =========================================================
res_states <- cor_matrix_with_p(df, unname(ml_states))
ns <- length(ml_states)
state_codes <- names(ml_states)

inter_long <- expand.grid(i = seq_len(ns), j = seq_len(ns)) %>%
  mutate(r     = res_states$r[cbind(i, j)],
         p     = res_states$p[cbind(i, j)],
         r     = ifelse(i == j, NA_real_, r),
         star  = ifelse(i == j, "", stars_p(p)),
         label = ifelse(i == j, "", paste0(formatC(r, format = "f", digits = 2), star)),
         x = j, y = i)

p_inter <- ggplot(inter_long, aes(x = x, y = y, fill = r)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = label), size = 3.4) +
  scale_fill_gradientn(colours = cor_palette, limits = c(-1, 1),
                       name = "Pearson r", na.value = "grey95") +
  scale_x_continuous(breaks = seq_len(ns), labels = state_codes,
                     expand = c(0.01, 0.01), position = "top") +
  scale_y_reverse(breaks = seq_len(ns), labels = state_codes, expand = c(0.01, 0.01)) +
  coord_fixed() +
  labs(title = "Inter-state correlations (NB / HS / TR / IM)", x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(panel.grid = element_blank(),
        plot.title = element_text(face = "bold", hjust = 0.5))

ggsave(file.path(plot_dir, "State_InterCorrelation.pdf"), p_inter,
       width = 5.5, height = 5, dpi = 600)

# =========================================================
# PART B5 — STANDARDISED MULTIPLE REGRESSION (defining features)
#   For each state:  z(state_time) ~ z(kinematic predictors)
#   Standardised betas => which variables most define the state,
#   holding the others constant. NOTE small-n / collinearity caveat.
# =========================================================
reg_tabs <- list()
vif_tabs <- list()
if (length(reg_predictors) >= 2) {
  for (s in names(ml_states)) {
    resp <- unname(ml_states[s])             # use the column NAME, not the renamed code
    dsc <- df %>%
      select(all_of(c(resp, reg_predictors))) %>%
      drop_na()
    if (nrow(dsc) > (length(reg_predictors) + 2) &&
        all(sapply(dsc, function(z) sd(z) > 0))) {
      dscz <- dsc %>% mutate(across(everything(), ~ as.numeric(scale(.))))
      fit  <- lm(reformulate(reg_predictors, response = resp), data = dscz)
      reg_tabs[[s]] <- broom::tidy(fit) %>%
        filter(term != "(Intercept)") %>%
        mutate(State = s, R2 = summary(fit)$r.squared, n = nrow(dsc)) %>%
        relocate(State) %>%
        mutate(across(where(is.numeric), ~ round(.x, 4)))
      if (has_car) {
        vif <- tryCatch(car::vif(fit), error = function(e) NULL)
        if (!is.null(vif))
          vif_tabs[[s]] <- tibble(State = s, term = names(vif),
                                  VIF = round(as.numeric(vif), 2))
      }
    }
  }
}
regression_tbl <- bind_rows(reg_tabs)
vif_tbl        <- bind_rows(vif_tabs)

if (nrow(regression_tbl) > 0) {
  reg_plot_df <- regression_tbl %>%
    mutate(State = factor(State, levels = state_order),
           sig   = stars_p(p.value),
           term  = factor(term, levels = rev(reg_predictors)))
  p_reg <- ggplot(reg_plot_df, aes(x = estimate, y = term, fill = estimate)) +
    geom_col() +
    geom_vline(xintercept = 0, color = "grey40") +
    geom_text(aes(label = sig, x = estimate + sign(estimate) * 0.03), size = 4) +
    facet_wrap(~ State, labeller = labeller(State = state_label)) +
    scale_fill_gradientn(colours = cor_palette, limits = c(-1, 1),
                         name = "Std. beta") +
    scale_y_discrete(labels = lab(rev(reg_predictors))) +
    labs(title = "Standardised regression: what defines each state",
         subtitle = "z(state time) ~ z(kinematics); bars = standardised beta",
         x = "Standardised beta", y = NULL) +
    theme_classic(base_size = 12) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5, size = 9, color = "grey30"),
          strip.text = element_text(face = "bold"))
  ggsave(file.path(plot_dir, "State_Regression_betas.pdf"), p_reg,
         width = 9, height = 6.5, dpi = 600)
}

# =========================================================
# SAVE ALL TABLES
# =========================================================
combined_r_tbl <- as.data.frame(round(res_all$r, 3)) %>% rownames_to_column("Variable")
combined_p_tbl <- as.data.frame(signif(res_all$p, 3)) %>% rownames_to_column("Variable")
signature_tbl  <- signature_long %>%
  transmute(State = as.character(State), Feature = as.character(Feature),
            r = round(r, 3), p = signif(p, 3), n, sig = star)
interstate_tbl <- as.data.frame(round(res_states$r, 3)) %>% rownames_to_column("State")

excel_out <- list(
  CombinedMatrix_r = combined_r_tbl,
  CombinedMatrix_p = combined_p_tbl,
  StateBudget      = state_budget %>% mutate(across(where(is.numeric), ~ round(.x, 3))),
  Signature        = signature_tbl,
  InterState_r     = interstate_tbl,
  PCA_loadings     = pca_loadings_tbl,
  PCA_variance     = pca_var_tbl,
  PCA_state_pos    = state_pca_tbl,
  Regression       = regression_tbl,
  Regression_VIF   = vif_tbl
)
# drop empty tabs (writexl errors on 0-col frames)
excel_out <- excel_out[sapply(excel_out, function(x) is.data.frame(x) && ncol(x) > 0)]
write_xlsx(excel_out, file.path(out_dir, "Combined_and_MLparam_Exploration.xlsx"))

write_csv(combined_r_tbl, file.path(out_dir, "CombinedMatrix_r.csv"))
write_csv(signature_tbl,  file.path(out_dir, "State_Signature.csv"))

# =========================================================
# DONE
# =========================================================
cat("\nDone.\n")
cat("  Combined matrix   -> NTT_Combined_Exploration/Plots/CorrelationMatrix_Combined.pdf\n")
cat("  State budget      -> NTT_Combined_Exploration/Plots/State_TimeBudget.pdf\n")
cat("  State signature   -> NTT_Combined_Exploration/Plots/State_Signature_Heatmap.pdf\n")
cat("  State PCA map     -> NTT_Combined_Exploration/Plots/State_PCA_map.pdf\n")
cat("  Inter-state corr  -> NTT_Combined_Exploration/Plots/State_InterCorrelation.pdf\n")
cat("  Regression betas  -> NTT_Combined_Exploration/Plots/State_Regression_betas.pdf\n")
cat("  All tables (xlsx) -> NTT_Combined_Exploration/Combined_and_MLparam_Exploration.xlsx\n")
