# =====================================================================
# 02 - Time-course (30-s bins) sex comparisons
# Fontana et al. - Sex differences in zebrafish novel tank behaviour
# https://github.com/BarbaraDFontana/ML_NTT_SexDifferences
# ---------------------------------------------------------------------
# Purpose : Sex x Time RM-ANOVA (GG-corrected); Wilcoxon post hoc between sexes per bin and within sex vs first bin (Holm)
# Inputs  : data/NTT_30sec_with_behaviors.csv, data/ID.xlsx
# Outputs : results/NTT_Sex_Comparison/
# Paper   : Fig. 3A-B, Fig. S3 (right)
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
# TIME COURSE ANALYSIS (30-SECOND BINS) — updated
# Logic order:
#   1. Structure / balance validation (before any test)
#   2. Residual normality check -> choose parametric vs
#      non-parametric route PER VARIABLE
#   3. Sex x Time model
#        - parametric : mixed rm-ANOVA (afex, GG-corrected)
#        - non-param  : Sex effect via per-bin Wilcoxon
#   4. Post hoc M vs F per bin, GATED on a significant
#      Sex:Time interaction (or Sex main effect)        -> "*"
#   4b. WITHIN-SEX time post hoc vs each sex's 30 s baseline,
#       GATED on a significant Time effect               -> "#"
#   5. Ribbon plots with "*" (sex diff) and "#" (within-sex
#      change over time) at significant bins
# All stats tables saved as .csv (and a combined .xlsx).
# =========================================================
library(dplyr)
library(readr)
library(readxl)
library(tidyr)
library(ggplot2)
library(afex)
library(emmeans)
library(writexl)
# =========================================================
# PATHS
# =========================================================
base_path  <- DATA_DIR
time_file <- file.path(base_path, "NTT_30sec_with_behaviors.csv")
id_file   <- file.path(base_path, "ID.xlsx")
out_dir   <- file.path(RESULTS_DIR, "NTT_Sex_Comparison")
plot_dir  <- file.path(out_dir, "30sec_Timecourse_Plots")
dir.create(out_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
# =========================================================
# LOAD & PREPARE
# =========================================================
time_df <- read_csv(time_file, show_col_types = FALSE) %>%
  mutate(ID = sprintf("%02d", as.integer(ID)))
id_df   <- read_excel(id_file) %>%
  mutate(ID = sprintf("%02d", as.integer(ID)))
time_df <- time_df %>%
  left_join(id_df, by = "ID") %>%
  mutate(
    Sex                      = factor(Sex, levels = c("F", "M")),
    Distance_cm              = Distance_m * 100,
    Mean_speed_cm_s          = Mean_speed_m_s * 100,
    Mean_dist_from_bottom_cm = Mean_dist_from_bottom_m * 100,
    Max_speed_cm_s           = Max_speed_m_s * 100,
    TimeBin = factor(bin, levels = 1:10,
                     labels = c("30","60","90","120","150","180",
                                "210","240","270","300"))
  )
check_n_per_sex(time_df, "03_time_course")
variables <- c(
  "Distance_cm", "Mean_speed_cm_s", "Time_immobile_s", "Tortuosity_time_s", "Max_speed_cm_s", "Absolute_turn_angle_deg",
  "Mean_dist_from_bottom_cm", "NB_time_s", "TR_time_s", "HS_time_s", "IM_time_s"
)
sex_colors <- c(F = "#8E44AD", M = "#00D2D7")
ALPHA <- 0.05   # significance threshold used throughout
# =========================================================
# 1) STRUCTURE / BALANCE VALIDATION  (run BEFORE any test)
# =========================================================
n_bins <- nlevels(time_df$TimeBin)
balance_id <- time_df %>%
  distinct(ID, Sex, TimeBin) %>%
  count(ID, Sex, name = "bins_present") %>%
  mutate(complete = bins_present == n_bins)
write_csv(balance_id, file.path(out_dir, "30sec_BalanceCheck_byID.csv"))
incomplete <- balance_id %>% filter(!complete)
if (nrow(incomplete) > 0) {
  warning("Fish with incomplete bins (will be dropped by rm-ANOVA): ",
          paste(incomplete$ID, collapse = ", "))
}
balance_cell <- time_df %>%
  group_by(Sex, TimeBin) %>%
  summarise(n = n_distinct(ID), .groups = "drop")
write_csv(balance_cell, file.path(out_dir, "30sec_BalanceCheck_cells.csv"))
# =========================================================
# 2) SUMMARY BY SEX x TIME  (mean / sd / sem)
# =========================================================
time_summary <- bind_rows(lapply(variables, function(v) {
  time_df %>%
    group_by(Sex, TimeBin) %>%
    summarise(Variable = v,
              n = sum(!is.na(.data[[v]])),
              mean = mean(.data[[v]], na.rm = TRUE),
              sd   = sd(.data[[v]],   na.rm = TRUE),
              sem  = sd / sqrt(n), .groups = "drop")
}))
write_csv(time_summary, file.path(out_dir, "30sec_Timecourse_Summary.csv"))
# =========================================================
# 3) NORMALITY CHECK -> TEST CHOICE  (per variable)
# =========================================================
normality_rows  <- list()
test_choice     <- list()
fitted_models   <- list()
for (v in variables) {
  tmp <- time_df %>% select(ID, Sex, TimeBin, all_of(v)) %>% na.omit() %>%
    mutate(ID = factor(ID))
  complete_ids <- tmp %>% count(ID) %>% filter(n == n_bins) %>% pull(ID)
  tmp <- tmp %>% filter(ID %in% complete_ids)
  m <- tryCatch(
    afex::aov_ez(id = "ID", dv = v, data = tmp,
                 within = "TimeBin", between = "Sex", type = 3),
    error = function(e) NULL
  )
  fitted_models[[v]] <- m
  if (is.null(m)) {
    normality_rows[[v]] <- tibble(Variable = v, shapiro_W = NA_real_,
                                  shapiro_p = NA_real_, residuals_normal = NA,
                                  chosen_test = "skipped")
    test_choice[[v]] <- "skipped"
    next
  }
  res <- residuals(m$lm)
  sw  <- shapiro.test(as.numeric(res))
  is_normal <- sw$p.value > 0.05
  choice <- if (is_normal) "parametric" else "nonparametric"
  test_choice[[v]] <- choice
  normality_rows[[v]] <- tibble(
    Variable        = v,
    shapiro_W       = unname(sw$statistic),
    shapiro_p       = sw$p.value,
    residuals_normal = is_normal,
    chosen_test     = choice
  )
}
normality_table <- bind_rows(normality_rows)
write_csv(normality_table, file.path(out_dir, "30sec_NormalityCheck.csv"))
# =========================================================
# 4) OMNIBUS TEST  (route depends on normality)
# =========================================================
anova_results    <- list()
np_omnibus_rows  <- list()
for (v in variables) {
  m <- fitted_models[[v]]
  if (is.null(m)) next
  tab <- as.data.frame(m$anova_table)
  tab$Effect      <- rownames(tab)
  tab$Variable    <- v
  tab$chosen_test <- test_choice[[v]]
  anova_results[[v]] <- tab
  if (identical(test_choice[[v]], "nonparametric")) {
    tmp <- time_df %>% select(Sex, TimeBin, all_of(v)) %>% na.omit()
    np <- tmp %>%
      group_by(TimeBin) %>%
      group_modify(~{
        if (n_distinct(.x$Sex) < 2) return(tibble(W = NA, p = NA))
        wt <- wilcox.test(reformulate("Sex", v), data = .x, exact = FALSE)
        tibble(W = unname(wt$statistic), p = wt$p.value)
      }) %>% ungroup() %>%
      mutate(Variable = v, p_holm = p.adjust(p, method = "holm"))
    np_omnibus_rows[[v]] <- np
  }
}
anova_table <- bind_rows(anova_results)
write_csv(anova_table, file.path(out_dir, "30sec_Sex_Time_ANOVA.csv"))
if (length(np_omnibus_rows) > 0) {
  np_table <- bind_rows(np_omnibus_rows)
  write_csv(np_table, file.path(out_dir, "30sec_Nonparametric_Wilcoxon_byBin.csv"))
}
# =========================================================
# 5) POST HOC — M vs F at each bin (GATED on Sex:Time or Sex)   -> "*"
# =========================================================
get_effect_p <- function(v, effect) {
  r <- anova_table %>% filter(Variable == v, Effect == effect)
  if (nrow(r) == 0) return(NA_real_)
  r$`Pr(>F)`[1]
}
posthoc_results <- list()
gating_rows     <- list()
for (v in variables) {
  m <- fitted_models[[v]]
  if (is.null(m)) next
  p_int  <- get_effect_p(v, "Sex:TimeBin")
  p_sex  <- get_effect_p(v, "Sex")
  gated_open <- (!is.na(p_int) && p_int < ALPHA) ||
    (!is.na(p_sex) && p_sex < ALPHA)
  gating_rows[[v]] <- tibble(Variable = v, p_interaction = p_int,
                             p_sex = p_sex, posthoc_run = gated_open)
  if (!gated_open) next
  if (identical(test_choice[[v]], "parametric")) {
    emm  <- emmeans(m, ~ Sex | TimeBin)
    post <- pairs(emm, adjust = "none") %>% as.data.frame()
    if (!"p.value" %in% names(post) && "p" %in% names(post))
      post$p.value <- post$p
    post$p.value  <- p.adjust(post$p.value, method = "holm")
    post$Variable <- v
    post$method   <- "emmeans_holm"
    posthoc_results[[v]] <- post
  } else {
    tmp <- time_df %>% select(Sex, TimeBin, all_of(v)) %>% na.omit()
    post <- tmp %>%
      group_by(TimeBin) %>%
      group_modify(~{
        if (n_distinct(.x$Sex) < 2) return(tibble(W = NA, p.value = NA))
        wt <- wilcox.test(reformulate("Sex", v), data = .x, exact = FALSE)
        tibble(W = unname(wt$statistic), p.value = wt$p.value)
      }) %>% ungroup() %>%
      mutate(Variable = v, method = "wilcox_holm",
             p.value = p.adjust(p.value, method = "holm"))
    posthoc_results[[v]] <- post
  }
}
posthoc_table <- bind_rows(posthoc_results)
gating_table  <- bind_rows(gating_rows)
write_csv(posthoc_table, file.path(out_dir, "30sec_PostHoc_Sex_By_Time.csv"))
write_csv(gating_table,  file.path(out_dir, "30sec_PostHoc_Gating.csv"))
# =========================================================
# 4b) WITHIN-SEX TIME POST HOC vs each sex's 30 s baseline    -> "#"
#     GATED on a significant TimeBin main effect; Holm WITHIN sex.
#     parametric : emmeans trt.vs.ctrl (ref = bin 1)
#     non-param  : paired Wilcoxon vs bin 1 (paired by fish)
#     (swap to consecutive-bin change: method = "consec", drop ref=)
# =========================================================
time_posthoc_results <- list()
for (v in variables) {
  m <- fitted_models[[v]]
  if (is.null(m)) next
  p_time <- get_effect_p(v, "TimeBin")
  if (is.na(p_time) || p_time >= ALPHA) next
  if (identical(test_choice[[v]], "parametric")) {
    emm <- emmeans(m, ~ TimeBin | Sex)
    ct  <- as.data.frame(contrast(emm, method = "trt.vs.ctrl", ref = 1, adjust = "none"))
    if (!"p.value" %in% names(ct) && "p" %in% names(ct)) ct$p.value <- ct$p
    ct <- ct %>% group_by(Sex) %>%
      mutate(p.value = p.adjust(p.value, method = "holm")) %>% ungroup()
    ct$TimeBin_num <- as.numeric(gsub("\\D", "", sub(" -.*$", "", ct$contrast)))
    time_posthoc_results[[v]] <- ct %>%
      transmute(Variable = v, Sex, TimeBin_num, p.value, method = "emmeans_vs_baseline_holm")
  } else {
    tmp <- time_df %>% select(ID, Sex, TimeBin, all_of(v)) %>% na.omit()
    base_lvl <- levels(time_df$TimeBin)[1]
    res <- tmp %>% group_by(Sex) %>% group_modify(~{
      wide <- .x %>% select(ID, TimeBin, all_of(v)) %>%
        pivot_wider(names_from = TimeBin, values_from = all_of(v))
      base <- wide[[base_lvl]]
      bind_rows(lapply(setdiff(levels(.x$TimeBin), base_lvl), function(b) {
        y <- wide[[b]]; ok <- complete.cases(base, y)
        if (sum(ok) < 3) return(tibble(TimeBin_num = as.numeric(b), p.value = NA_real_))
        wt <- wilcox.test(y[ok], base[ok], paired = TRUE, exact = FALSE)
        tibble(TimeBin_num = as.numeric(b), p.value = wt$p.value)
      }))
    }) %>% ungroup() %>%
      group_by(Sex) %>% mutate(p.value = p.adjust(p.value, method = "holm")) %>% ungroup()
    time_posthoc_results[[v]] <- res %>%
      transmute(Variable = v, Sex, TimeBin_num, p.value, method = "wilcox_vs_baseline_holm")
  }
}
time_posthoc_table <- bind_rows(time_posthoc_results)
write_csv(time_posthoc_table, file.path(out_dir, "30sec_PostHoc_Time_WithinSex.csv"))
# =========================================================
# 6) PLOTS — ribbon (mean +/- SEM) with "*" (M vs F) and
#    "#" (within-sex vs that sex's 30 s baseline). "#" is coloured
#    by sex and sits above that sex's own ribbon; "*" sits on top.
# =========================================================
star_lab <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "")))
hash_lab <- function(p) ifelse(p < 0.001, "###", ifelse(p < 0.01, "##", ifelse(p < 0.05, "#", "")))
for (v in variables) {
  plot_data <- time_df %>%
    group_by(Sex, TimeBin) %>%
    summarise(mean = mean(.data[[v]], na.rm = TRUE),
              sem  = sd(.data[[v]], na.rm = TRUE) / sqrt(sum(!is.na(.data[[v]]))),
              .groups = "drop") %>%
    mutate(ymin = mean - sem, ymax = mean + sem,
           TimeBin_num = as.numeric(as.character(TimeBin)))
  span <- max(plot_data$ymax) - min(plot_data$ymin)
  # between-sex "*"
  star_df <- NULL
  if (v %in% posthoc_table$Variable) {
    star_df <- posthoc_table %>%
      filter(Variable == v, !is.na(p.value), p.value < ALPHA) %>%
      mutate(TimeBin_num = as.numeric(as.character(TimeBin)), label = star_lab(p.value)) %>%
      left_join(plot_data %>% group_by(TimeBin_num) %>%
                  summarise(ytop = max(ymax), .groups = "drop"), by = "TimeBin_num") %>%
      mutate(y = ytop + 0.13 * span)
  }
  # within-sex "#"
  hash_df <- NULL
  if (v %in% time_posthoc_table$Variable) {
    hash_df <- time_posthoc_table %>%
      filter(Variable == v, !is.na(p.value), p.value < ALPHA) %>%
      mutate(label = hash_lab(p.value)) %>%
      left_join(plot_data %>% select(Sex, TimeBin_num, ymax), by = c("Sex", "TimeBin_num")) %>%
      mutate(y = ymax + 0.04 * span)
  }
  p <- ggplot(plot_data,
              aes(x = TimeBin_num, y = mean, color = Sex, fill = Sex, group = Sex)) +
    geom_ribbon(aes(ymin = ymin, ymax = ymax), alpha = 0.2, color = NA) +
    geom_line(linewidth = 1.2) +
    geom_point(size = 3) +
    scale_color_manual(values = sex_colors) +
    scale_fill_manual(values = sex_colors) +
    scale_x_continuous(breaks = seq(30, 300, 30), labels = seq(30, 300, 30)) +
    labs(title = paste(v, "- 30 sec bins"), x = "Time (sec)", y = v) +
    theme_classic(base_size = 14) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          plot.title  = element_text(face = "bold"))
  if (!is.null(hash_df) && nrow(hash_df) > 0)
    p <- p + geom_text(data = hash_df,
                       aes(x = TimeBin_num, y = y, label = label, color = Sex),
                       inherit.aes = FALSE, size = 4, fontface = "bold", show.legend = FALSE)
  if (!is.null(star_df) && nrow(star_df) > 0)
    p <- p + geom_text(data = star_df,
                       aes(x = TimeBin_num, y = y, label = label),
                       inherit.aes = FALSE, size = 5)
  ggsave(file.path(plot_dir, paste0(v, "_30sec.pdf")), p,
         width = 8, height = 5, dpi = 600)
}
# =========================================================
# 7) COMBINED EXCEL REPORT (CSVs already saved above)
# =========================================================
report_tabs <- list(
  Balance_byID           = balance_id,
  Balance_cells          = balance_cell,
  Summary_30sec          = time_summary,
  Normality              = normality_table,
  ANOVA_30sec            = anova_table,
  Gating                 = gating_table,
  PostHoc_30sec          = posthoc_table,
  PostHoc_Time_WithinSex = time_posthoc_table
)
if (length(np_omnibus_rows) > 0)
  report_tabs$Wilcoxon_byBin <- bind_rows(np_omnibus_rows)
write_xlsx(report_tabs, file.path(out_dir, "NTT_Timecourse_Statistics.xlsx"))
cat("\nTime course analysis completed.\n")
cat("  Balance check -> 30sec_BalanceCheck_byID.csv / _cells.csv\n")
cat("  Normality     -> 30sec_NormalityCheck.csv\n")
cat("  ANOVA         -> 30sec_Sex_Time_ANOVA.csv\n")
cat("  Post hoc Sex  -> 30sec_PostHoc_Sex_By_Time.csv (gated: 30sec_PostHoc_Gating.csv)\n")
cat("  Post hoc Time -> 30sec_PostHoc_Time_WithinSex.csv  (the # markers)\n")
cat("  Plots         ->", plot_dir, "\n")
cat("  Combined xlsx ->", file.path(out_dir, "NTT_Timecourse_Statistics.xlsx"), "\n")