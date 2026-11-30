# =====================================================================
# 01 - Whole-session sex comparisons
# Fontana et al. - Sex differences in zebrafish novel tank behaviour
# https://github.com/BarbaraDFontana/ML_NTT_SexDifferences
# ---------------------------------------------------------------------
# Purpose : Welch t-tests, Wilcoxon sensitivity, Cohen's d, BH-FDR across 17 endpoints; zone RM-ANOVA
# Inputs  : data/NTT_5min_with_behaviors.csv, data/ID.xlsx
# Outputs : results/NTT_Sex_Comparison/
# Paper   : Fig. 2, Fig. S3 (left)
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
# NTT — SEX DIFFERENCES: STATS PIPELINE (updated)
# Adds: Shapiro-Wilk normality, Levene variance test,
#       Wilcoxon/Mann-Whitney sensitivity, Cohen's d,
#       Cliff's delta, FDR correction across variables,
#       and a proper repeated-measures ANOVA for zones.
# =========================================================
library(dplyr)
library(readr)
library(readxl)
library(ggplot2)
library(writexl)
library(tidyr)
library(broom)
library(tibble)
library(emmeans)
library(car)       # leveneTest
library(effsize)   # cohen.d, cliff.delta
library(afex)      # aov_ez (repeated-measures ANOVA)
library(rstatix)   # tidy wilcox / convenience helpers

# =========================================================
# PATHS
# =========================================================
base_path  <- DATA_DIR
out_dir   <- file.path(RESULTS_DIR, "NTT_Sex_Comparison")
plot_dir  <- file.path(out_dir, "Plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

# =========================================================
# LOAD & PREPARE DATA
# =========================================================
df <- read_csv(file.path(base_path, "NTT_5min_with_behaviors.csv"),
               show_col_types = FALSE) %>%
  mutate(ID = sprintf("%02d", as.integer(ID)))

id_df <- read_excel(file.path(base_path, "ID.xlsx")) %>%
  mutate(ID = sprintf("%02d", as.integer(ID)))

df <- df %>%
  left_join(id_df, by = "ID") %>%
  mutate(Sex = factor(Sex, levels = c("F", "M")),
         Distance_cm              = Distance_m * 100,
         Mean_speed_cm_s          = Mean_speed_m_s * 100,
         Mean_dist_from_bottom_cm = Mean_dist_from_bottom_m * 100,
         Max_speed_cm_s           = Max_speed_m_s * 100)
check_n_per_sex(df, "03_whole_session")

# =========================================================
# VARIABLES
# =========================================================
variables <- c(
  "Distance_cm", "Mean_speed_cm_s", "Time_immobile_s", "Top_time_s",
  "Middle_entries", "Middle_time_s", "Bottom_entries", "Bottom_time_s",
  "Mean_dist_from_bottom_cm", "NB_time_s", "TR_time_s", "HS_time_s",
  "IM_time_s", "Acceleration_time_s", "Tortuosity_time_s",
  "Absolute_turn_angle_deg", "Meander_deg_per_m"
)

cor_variables <- c(
  "Distance_cm", "Time_immobile_s", "Max_speed_cm_s", "Tortuosity_time_s",
  "Mean_dist_from_bottom_cm", "NB_time_s", "TR_time_s", "HS_time_s", "IM_time_s"
)

var_labels <- c(
  Distance_cm = "Distance (cm)", Mean_speed_cm_s = "Mean Speed (cm/s)",
  Time_immobile_s = "Time Immobile (s)", Top_time_s = "Top Time (s)",
  Middle_entries = "Middle Entries (n)", Middle_time_s = "Middle Time (s)",
  Bottom_entries = "Bottom Entries (n)", Bottom_time_s = "Bottom Time (s)",
  Mean_dist_from_bottom_cm = "Mean Dist. from Bottom (cm)",
  NB_time_s = "NB Time (s)", TR_time_s = "TR Time (s)", HS_time_s = "HS Time (s)",
  IM_time_s = "IM Time (s)", Acceleration_time_s = "Acceleration Time (s)",
  Tortuosity_time_s = "Tortuosity Time (s)",
  Absolute_turn_angle_deg = "Absolute Turn Angle (deg)",
  Meander_deg_per_m = "Meander (deg/m)"
)
lab <- function(v) ifelse(v %in% names(var_labels), var_labels[v], v)

missing_vars <- setdiff(variables, names(df))
if (length(missing_vars) > 0)
  stop("These variables are not in the data: ", paste(missing_vars, collapse = ", "))

sex_colors_light      <- c(F = "#6C3483", M = "#0E8C90")  # dots 
sex_colors <- c(F = "#B98FCB", M = "#5FCFD2")   # purple / teal
# =========================================================
# 1) ASSUMPTION CHECKS — per variable
#    Shapiro-Wilk within each sex + Levene's test for
#    homogeneity of variance between sexes.
# =========================================================
assumption_results <- lapply(variables, function(v) {
  tmp <- df %>% filter(!is.na(.data[[v]]), !is.na(Sex))
  if (n_distinct(tmp$Sex) < 2) return(NULL)
  
  # Shapiro-Wilk per group (needs >= 3 obs and non-zero variance)
  sw <- tmp %>%
    group_by(Sex) %>%
    summarise(
      n        = sum(!is.na(.data[[v]])),
      sw_W     = if (n >= 3 && sd(.data[[v]]) > 0) shapiro.test(.data[[v]])$statistic else NA_real_,
      sw_p     = if (n >= 3 && sd(.data[[v]]) > 0) shapiro.test(.data[[v]])$p.value   else NA_real_,
      .groups  = "drop"
    )
  
  # Levene's test (center = median = Brown-Forsythe variant; robust)
  lev <- tryCatch(
    car::leveneTest(reformulate("Sex", v), data = tmp, center = median),
    error = function(e) NULL
  )
  lev_p <- if (!is.null(lev)) lev$`Pr(>F)`[1] else NA_real_
  
  tibble(
    Variable   = v,
    sw_p_F     = sw$sw_p[sw$Sex == "F"],
    sw_p_M     = sw$sw_p[sw$Sex == "M"],
    levene_p   = lev_p,
    normal_F   = ifelse(is.na(sw$sw_p[sw$Sex == "F"]), NA, sw$sw_p[sw$Sex == "F"] > 0.05),
    normal_M   = ifelse(is.na(sw$sw_p[sw$Sex == "M"]), NA, sw$sw_p[sw$Sex == "M"] > 0.05),
    equal_var  = ifelse(is.na(lev_p), NA, lev_p > 0.05)
  )
}) %>% bind_rows()

# =========================================================
# 2) GROUP COMPARISONS — F vs M for each variable
#    - Welch t-test (R default var.equal = FALSE)
#    - Wilcoxon rank-sum (Mann-Whitney) sensitivity test
#    - Effect sizes: Cohen's d (param) + Cliff's delta (non-param)
#    - FDR (Benjamini-Hochberg) correction across variables
# =========================================================
comparison_results <- lapply(variables, function(v) {
  tmp <- df %>% filter(!is.na(.data[[v]]), !is.na(Sex))
  if (n_distinct(tmp$Sex) < 2) return(NULL)
  
  f <- reformulate("Sex", response = v)
  
  tt <- t.test(f, data = tmp)                       # Welch
  wt <- wilcox.test(f, data = tmp, exact = FALSE)   # Mann-Whitney
  
  d   <- tryCatch(effsize::cohen.d(f, data = tmp)$estimate,      error = function(e) NA_real_)
  cd  <- tryCatch(effsize::cliff.delta(f, data = tmp)$estimate,  error = function(e) NA_real_)
  
  tibble(
    Variable   = v,
    mean_F     = unname(tt$estimate[1]),
    mean_M     = unname(tt$estimate[2]),
    t          = unname(tt$statistic),
    df         = unname(tt$parameter),
    t_p        = tt$p.value,
    conf.low   = tt$conf.int[1],
    conf.high  = tt$conf.int[2],
    cohens_d   = d,
    W          = unname(wt$statistic),
    wilcox_p   = wt$p.value,
    cliffs_d   = cd
  )
}) %>%
  bind_rows() %>%
  mutate(
    t_p_FDR      = p.adjust(t_p,      method = "BH"),
    wilcox_p_FDR = p.adjust(wilcox_p, method = "BH"),
    sig_t        = case_when(t_p_FDR < 0.001 ~ "***", t_p_FDR < 0.01 ~ "**",
                             t_p_FDR < 0.05  ~ "*",   TRUE ~ "ns"),
    sig_w        = case_when(wilcox_p_FDR < 0.001 ~ "***", wilcox_p_FDR < 0.01 ~ "**",
                             wilcox_p_FDR < 0.05  ~ "*",   TRUE ~ "ns")
  )

# Save the combined per-variable stats
write_csv(comparison_results, file.path(out_dir, "GroupComparisons_by_Sex.csv"))
write_csv(assumption_results, file.path(out_dir, "AssumptionChecks_by_Sex.csv"))

excel_tabs <- list(
  Assumptions = assumption_results,
  Comparisons = comparison_results
)

# =========================================================
# 3) CORRELATIONS PER SEX  (unchanged logic)
# =========================================================
cor_matrix_with_p <- function(data, vars) {
  mat_r <- matrix(NA_real_, length(vars), length(vars), dimnames = list(vars, vars))
  mat_p <- mat_r
  for (i in seq_along(vars)) for (j in seq_along(vars)) {
    x <- data[[vars[i]]]; y <- data[[vars[j]]]; ok <- complete.cases(x, y)
    if (sum(ok) > 3 && sd(x[ok]) > 0 && sd(y[ok]) > 0) {
      test <- cor.test(x[ok], y[ok], method = "pearson")
      mat_r[i, j] <- test$estimate; mat_p[i, j] <- test$p.value
    }
  }
  list(r = mat_r, p = mat_p)
}

res_F <- cor_matrix_with_p(df %>% filter(Sex == "F"), cor_variables)
res_M <- cor_matrix_with_p(df %>% filter(Sex == "M"), cor_variables)
n     <- length(cor_variables)

grid <- expand.grid(i = seq_len(n), j = seq_len(n))
grid <- grid[grid$i != grid$j, ]
combined_long <- grid %>% rowwise() %>%
  mutate(r   = if (i < j) res_F$r[i, j] else res_M$r[i, j],
         p   = if (i < j) res_F$p[i, j] else res_M$p[i, j],
         sex = if (i < j) "F" else "M") %>% ungroup() %>%
  mutate(sig   = case_when(p < 0.001 ~ "***", p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ ""),
         label = paste0(round(r, 2), sig), x = j, y = i)

p_combined <- ggplot(combined_long, aes(x = x, y = y, fill = r)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = label), size = 2.8, color = "black") +
  annotate("text", x = n * 0.75, y = n * 0.05, label = "▲ Female",
           fontface = "italic", size = 4, color = "grey30") +
  annotate("text", x = n * 0.25, y = n * 0.95, label = "▼ Male",
           fontface = "italic", size = 4, color = "grey30") +
  scale_fill_gradientn(
    colours = c("#D73027","#F46D43","#FDAE61","#FEE090","white",
                "#E0F3F8","#ABD9E9","#74ADD1","#4575B4"),
    limits = c(-1, 1), name = "Pearson r") +
  scale_x_continuous(breaks = seq_len(n), labels = cor_variables, expand = c(0.01, 0.01)) +
  scale_y_continuous(breaks = seq_len(n), labels = cor_variables, expand = c(0.01, 0.01)) +
  coord_fixed() +
  labs(title = "Correlation Matrix — Female (upper) / Male (lower)") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
        axis.text.y = element_text(size = 9), axis.title = element_blank(),
        panel.grid = element_blank(),
        plot.title = element_text(face = "bold", hjust = 0.5), legend.position = "right")

ggsave(file.path(plot_dir, "CorrelationMatrix_Combined.pdf"),
       p_combined, width = 12, height = 11, dpi = 600)

write_xlsx(excel_tabs, file.path(out_dir, "Stats_by_Sex.xlsx"))

# =========================================================
# 4) BAR PLOTS — mean +/- SE, jitter, FDR-corrected sig bracket
#    (uses Welch-t FDR stars; swap sig_t -> sig_w for non-param)
# =========================================================
bracket_y <- function(data, var) {
  vals <- data[[var]]; rng <- diff(range(vals, na.rm = TRUE))
  if (!is.finite(rng) || rng == 0) rng <- abs(max(vals, na.rm = TRUE))
  if (!is.finite(rng) || rng == 0) rng <- 1
  max(vals, na.rm = TRUE) + 0.08 * rng
}

for (v in variables) {
  tmp     <- df %>% filter(!is.na(.data[[v]]), !is.na(Sex))
  sig_lbl <- comparison_results$sig_t[comparison_results$Variable == v]
  if (length(sig_lbl) == 0) sig_lbl <- "ns"
  b_y <- bracket_y(tmp, v)
  
  p <- ggplot(tmp, aes(x = Sex, y = .data[[v]], fill = Sex)) +
    stat_summary(fun = mean, geom = "bar", width = 0.6) +
    stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.15, linewidth = 0.4) +
    geom_jitter(aes(color = Sex), width = 0.1, alpha = 0.7,
                size = 1.8, shape = 16, show.legend = FALSE) +
    annotate("segment", x = 1, xend = 2, y = b_y, yend = b_y, linewidth = 0.3) +
    annotate("segment", x = 1, xend = 1, y = b_y, yend = b_y * 0.98, linewidth = 0.3) +
    annotate("segment", x = 2, xend = 2, y = b_y, yend = b_y * 0.98, linewidth = 0.3) +
    annotate("text", x = 1.5, y = b_y * 1.05, label = sig_lbl, size = 5) +
    scale_fill_manual(values = sex_colors) +
    scale_color_manual(values = sex_colors_light) +
    scale_y_continuous(expand = expansion(mult = c(0.01, 0.12))) +
    coord_cartesian(ylim = c(NA, b_y * 1.12)) +
    labs(title = lab(v), x = NULL, y = lab(v)) +
    theme_classic(base_size = 14) +
    theme(legend.position = "none",
          plot.title  = element_text(face = "bold", hjust = 0.5, size = 13),
          axis.line   = element_line(linewidth = 0.5),
          axis.ticks  = element_line(linewidth = 0.5))
  
  ggsave(file.path(plot_dir, paste0("BarPlot_", v, ".pdf")), p, width = 5.5, height = 5, dpi = 600)
}

# =========================================================
# 5) ZONE ANALYSIS — repeated-measures (Sex x Zone)
#    Zone is WITHIN-subject (each ID appears in every zone),
#    so we use afex::aov_ez with Sex between / Zone within.
#    Post-hoc: M vs F within each zone (Holm-adjusted).
# =========================================================
panels <- list(
  Time = list(cols = c(Bottom = "Bottom_time_s", Middle = "Middle_time_s", Top = "Top_time_s"),
              ylab = "Time (s)", title = "Time in zones", file = "Zone_Time_grouped.pdf"),
  Entries = list(cols = c(Bottom = "Bottom_entries", Middle = "Middle_entries", Top = "Top_entries"),
                 ylab = "Entries (n)", title = "Entries per zone", file = "Zone_Entries_grouped.pdf")
)
zone_levels <- c("Bottom", "Middle", "Top")

stars <- function(p) case_when(is.na(p) ~ "", p < 0.001 ~ "***",
                               p < 0.01 ~ "**", p < 0.05 ~ "*", TRUE ~ "ns")

anova_tabs <- list(); posthoc_tabs <- list()

for (nm in names(panels)) {
  cfg <- panels[[nm]]; cols <- cfg$cols
  have <- cols[cols %in% names(df)]
  if (length(have) < 2) { warning(nm, ": <2 zone columns, skipping."); next }
  if (length(have) < length(cols))
    warning(nm, ": missing column(s) -> ", paste(setdiff(cols, have), collapse = ", "))
  
  long <- df %>%
    select(ID, Sex, all_of(unname(have))) %>%
    pivot_longer(all_of(unname(have)), names_to = "col", values_to = "value") %>%
    mutate(Zone = factor(names(have)[match(col, have)],
                         levels = zone_levels[zone_levels %in% names(have)])) %>%
    filter(!is.na(value), !is.na(Sex)) %>%
    mutate(ID = factor(ID)) %>%
    select(ID, Sex, Zone, value)
  
  # ---- Repeated-measures ANOVA: Sex (between) x Zone (within) ----
  # type 3 SS, Greenhouse-Geisser correction reported by afex.
  m <- afex::aov_ez(id = "ID", dv = "value", data = long,
                    between = "Sex", within = "Zone")
  
  anova_tabs[[nm]] <- as.data.frame(m$anova_table) %>%
    rownames_to_column("Effect") %>%
    rename(p.value = `Pr(>F)`) %>%
    mutate(sig = stars(p.value), across(where(is.numeric), ~ round(.x, 4)))
  
  # ---- Post-hoc: M vs F within each zone ----
  # NOTE: with `~ Sex | Zone` each zone is its own 1-test family, so an
  # emmeans adjust= would do nothing across zones. We pull UNADJUSTED
  # p-values and Holm-correct across the 3 zone contrasts ourselves.
  emm <- emmeans(m, ~ Sex | Zone)
  ph  <- contrast(emm, method = "pairwise", adjust = "none") %>%
    as.data.frame() %>%
    mutate(p.holm = p.adjust(p.value, method = "holm"),
           sig    = stars(p.holm))
  posthoc_tabs[[nm]] <- ph %>% mutate(across(where(is.numeric), ~ round(.x, 4)))
  
  star_df <- ph %>%
    transmute(Zone = factor(Zone, levels = levels(long$Zone)), label = sig)
  y_by_zone <- long %>% group_by(Zone) %>%
    summarise(top = max(value, na.rm = TRUE), .groups = "drop")
  star_df <- left_join(star_df, y_by_zone, by = "Zone") %>% mutate(y = top * 1.06)
  y_max <- max(star_df$y, na.rm = TRUE)
  
  dodge <- position_dodge(width = 0.8)
  p <- ggplot(long, aes(x = Zone, y = value, fill = Sex)) +
    stat_summary(fun = mean, geom = "bar", position = dodge, width = 0.7) +
    stat_summary(fun.data = mean_se, geom = "errorbar", position = dodge,
                 width = 0.2, linewidth = 0.4) +
    geom_point(aes(color = Sex),
               position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
               shape = 16, size = 1.7, alpha = 0.7, show.legend = FALSE) +
    geom_text(data = star_df, aes(x = Zone, y = y, label = label),
              inherit.aes = FALSE, size = 5) +
    scale_fill_manual(values = sex_colors,       breaks = c("M", "F"), labels = c("Male", "Female")) +
    scale_color_manual(values = sex_colors_light, breaks = c("M", "F")) +
    scale_y_continuous(expand = expansion(mult = c(0.01, 0.10))) +
    coord_cartesian(ylim = c(0, y_max * 1.12)) +
    labs(title = cfg$title, x = NULL, y = cfg$ylab, fill = NULL) +
    theme_classic(base_size = 14) +
    theme(plot.title      = element_text(face = "bold", hjust = 0.5),
          legend.position = c(0.85, 0.95),
          legend.background = element_blank(),
          axis.line       = element_line(linewidth = 0.5),
          axis.ticks      = element_line(linewidth = 0.5))
  
  ggsave(file.path(plot_dir, cfg$file), p, width = 5.5, height = 5, dpi = 600)
}

out_xlsx <- c(
  setNames(anova_tabs,   paste0("rmANOVA_", names(anova_tabs))),
  setNames(posthoc_tabs, paste0("Posthoc_", names(posthoc_tabs)))
)
write_xlsx(out_xlsx, file.path(out_dir, "Zone_RM_ANOVA_Stats.xlsx"))

cat("\nDone.\n")
cat("  Assumptions   -> NTT_Sex_Comparison/AssumptionChecks_by_Sex.csv\n")
cat("  Comparisons   -> NTT_Sex_Comparison/GroupComparisons_by_Sex.csv\n")
cat("  Stats (xlsx)  -> NTT_Sex_Comparison/Stats_by_Sex.xlsx\n")
cat("  Zone RM-ANOVA -> NTT_Sex_Comparison/Zone_RM_ANOVA_Stats.xlsx\n")
cat("  Plots         -> NTT_Sex_Comparison/Plots/\n")