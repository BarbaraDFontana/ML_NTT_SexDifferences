# =====================================================================
# 04 - Robustness of sex differences to testing batch
# Fontana et al. - Sex differences in zebrafish novel tank behaviour
# https://github.com/BarbaraDFontana/ML_NTT_SexDifferences
# ---------------------------------------------------------------------
# Purpose : batch x sex counts, Fisher test, batch-adjusted models (Type II), Sex x Batch interaction, largest batch alone
# Inputs  : data/NTT_5min_with_behaviors.csv, data/ID.xlsx
# Outputs : results/batch/
# Paper   : Table S1 (Reviewer 2, major 3)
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
# NTT sex differences in adult zebrafish: batch robustness
# Fontana et al. - https://github.com/BarbaraDFontana/ML_NTT_SexDifferences
#
# Question: do the sex differences survive once testing batch
# is accounted for?
#
# Outputs (written to results/batch/):
#   Table_S3_Batch_by_Sex.csv / .xlsx   counts + Fisher's exact test
#   Table_S4_Batch_Robustness.csv / .xlsx
#       - unadjusted vs batch-adjusted sex difference (F - M) with 95% CI
#       - BH-FDR across all 17 whole-session endpoints (one family,
#         matching Script_5_Graphs_Standard.R)
#       - Sex x Batch interaction tests (Type II)
#       - largest batch alone (Batch 1, n = 40): Welch t, Cohen's d [95% CI]
#   Batch_Robustness_full.xlsx          all tabs, incl. optional analyses
#   data/NTT_5min_with_behaviors_batch.csv   shared data with Batch column
#   sessionInfo.txt
#
# Sign convention throughout: differences and Cohen's d are F - M
# (negative = lower in females), matching the manuscript.
#
# Usage: set the working directory to the repository root, then
#   source("NTT_batch_robustness.R")
# =========================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(readxl)
  library(tidyr)
  library(tibble)
  library(writexl)
  library(car)      # Anova(type = 2)
  library(effsize)  # cohen.d with CI
})

# =========================================================
# PATHS (repo root; data either in data/ or in the root)
# =========================================================
data_dir <- DATA_DIR
out_dir  <- file.path(RESULTS_DIR, "batch")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

behav_file <- file.path(data_dir, "NTT_5min_with_behaviors.csv")
id_file    <- file.path(data_dir, "ID.xlsx")
stopifnot(file.exists(behav_file), file.exists(id_file))

# =========================================================
# LOAD & PREPARE DATA
# =========================================================
df <- read_csv(behav_file, show_col_types = FALSE) %>%
  mutate(ID = sprintf("%02d", as.integer(ID)))

id_df <- read_excel(id_file) %>%
  mutate(ID = sprintf("%02d", as.integer(ID)))

df <- df %>%
  left_join(id_df, by = "ID") %>%
  mutate(Sex                      = factor(Sex, levels = c("F", "M")),
         Distance_cm              = Distance_m * 100,
         Mean_speed_cm_s          = Mean_speed_m_s * 100,
         Mean_dist_from_bottom_cm = Mean_dist_from_bottom_m * 100,
         Max_speed_cm_s           = Max_speed_m_s * 100)
check_n_per_sex(df, "03_batch_robustness")

if (any(is.na(df$Sex)))
  warning(sum(is.na(df$Sex)), " animal(s) have no Sex after joining id.xlsx")

# =========================================================
# VARIABLES, LABELS AND FDR FAMILIES
#   Family "Conventional" and family "ML state" are corrected
#   separately (Benjamini-Hochberg), as described in the Methods.
#   Acceleration_time_s is reported as "Fast-swimming time".
#   NB_time_s = Baseline Exploration (BE).
# =========================================================
var_info <- tribble(
  ~Variable,                  ~Label,                           ~Family,
  "Distance_cm",              "Distance traveled (cm)",         "Conventional",
  "Mean_speed_cm_s",          "Mean speed (cm/s)",              "Conventional",
  "Mean_dist_from_bottom_cm", "Distance from bottom (cm)",      "Conventional",
  "Bottom_time_s",            "Time in bottom zone (s)",        "Conventional",
  "Middle_time_s",            "Time in middle zone (s)",        "Conventional",
  "Top_time_s",               "Time in top zone (s)",           "Conventional",
  "Bottom_entries",           "Bottom zone entries (n)",        "Conventional",
  "Middle_entries",           "Middle zone entries (n)",        "Conventional",
  "Time_immobile_s",          "Calculated immobility (s)",      "Conventional",
  "Acceleration_time_s",      "Fast-swimming time (s)",         "Conventional",
  "Tortuosity_time_s",        "Tortuosity time (s)",            "Conventional",
  "Absolute_turn_angle_deg",  "Absolute turn angle (deg)",      "Conventional",
  "Meander_deg_per_m",        "Meander (deg/m)",                "Conventional",
  "NB_time_s",                "Baseline Exploration, BE (s)",   "ML state",
  "HS_time_s",                "Hyperactive State, HS (s)",      "ML state",
  "TR_time_s",                "Thrashing, TR (s)",              "ML state",
  "IM_time_s",                "Immobility, IM (s)",             "ML state"
)

# Key endpoints for the largest-batch sensitivity analysis
key_vars <- c("Mean_dist_from_bottom_cm", "IM_time_s", "Time_immobile_s",
              "Distance_cm", "Bottom_time_s", "Middle_time_s", "Top_time_s")

missing_vars <- setdiff(var_info$Variable, names(df))
if (length(missing_vars) > 0)
  warning("Dropping variables not found in data: ", paste(missing_vars, collapse = ", "))
var_info <- filter(var_info, Variable %in% names(df))
key_vars <- intersect(key_vars, names(df))

# =========================================================
# BATCHES (from ID ranges; check against lab records)
#   Batch1: 1-40 | Batch2: 41-48 | Batch3: 49-56
#   Batch4: 57-62 | Batch5: 63-68 | Batch6: 69-80
# =========================================================
df <- df %>%
  mutate(ID_int = as.integer(ID),
         Batch = case_when(
           ID_int >= 1  & ID_int <= 40 ~ "Batch1",
           ID_int >= 41 & ID_int <= 48 ~ "Batch2",
           ID_int >= 49 & ID_int <= 56 ~ "Batch3",
           ID_int >= 57 & ID_int <= 62 ~ "Batch4",
           ID_int >= 63 & ID_int <= 68 ~ "Batch5",
           ID_int >= 69 & ID_int <= 80 ~ "Batch6",
           TRUE ~ NA_character_),
         Batch = factor(Batch, levels = paste0("Batch", 1:6)))

if (any(is.na(df$Batch)))
  warning(sum(is.na(df$Batch)), " animal(s) fell outside the ID ranges -> Batch = NA")

# Shared dataset for GitHub, now including the batch identifier
write_csv(df %>% select(ID, Sex, Batch, everything(), -ID_int),
          file.path(data_dir, "NTT_5min_with_behaviors_batch.csv"))

# Helpers
fmt_p <- function(p) ifelse(is.na(p), NA_character_,
                            ifelse(p < 0.001, "< 0.001", sprintf("%.3f", p)))
fmt_ci <- function(est, lo, hi, digits = 2)
  sprintf(paste0("%.", digits, "f [%.", digits, "f, %.", digits, "f]"), est, lo, hi)

# =========================================================
# TABLE S3: IS SEX CONFOUNDED WITH BATCH?
# =========================================================
print(table(df$Batch, df$Sex, useNA = "ifany"))   # flags missing Sex/Batch

tab <- table(df$Batch, df$Sex)
fisher_res <- tryCatch(fisher.test(tab),
                       error = function(e) fisher.test(tab, simulate.p.value = TRUE, B = 1e5))

table_s3 <- as.data.frame.matrix(tab) %>%
  rownames_to_column("Batch") %>%
  rename(Females = `F`, Males = `M`) %>%
  mutate(Batch = sub("Batch", "", Batch),
         Total = Females + Males) %>%
  bind_rows(tibble(Batch = "Total",
                   Females = sum(.$Females), Males = sum(.$Males),
                   Total = sum(.$Total)))

s3_note <- sprintf(
  "All batches included both sexes; sex ratio did not differ between batches (Fisher's exact test, p = %s).",
  fmt_p(fisher_res$p.value))

cat("\n--- Table S3 ---\n"); print(table_s3); cat(s3_note, "\n")

write_csv(table_s3, file.path(out_dir, "Table_S3_Batch_by_Sex.csv"))
write_xlsx(list(Table_S3 = table_s3, Note = tibble(Note = s3_note)),
           file.path(out_dir, "Table_S3_Batch_by_Sex.xlsx"))

# =========================================================
# SECTION 1: SEX EFFECT, UNADJUSTED vs BATCH-ADJUSTED
#   lm with Type II SS (car::Anova), appropriate for the
#   unbalanced batch sizes. Difference reported as F - M.
# =========================================================
sex_diff <- function(model) {
  est <- -unname(coef(model)["SexM"])          # F - M
  ci  <- -rev(unname(confint(model)["SexM", ]))
  c(est = est, lo = ci[1], hi = ci[2])
}

batch_check <- lapply(var_info$Variable, function(v) {
  tmp <- df %>% filter(!is.na(.data[[v]]), !is.na(Sex), !is.na(Batch))
  if (n_distinct(tmp$Sex) < 2 || n_distinct(tmp$Batch) < 2) return(NULL)
  
  m0 <- lm(as.formula(paste0("`", v, "` ~ Sex")),         data = tmp)
  m1 <- lm(as.formula(paste0("`", v, "` ~ Sex + Batch")), data = tmp)
  a0 <- car::Anova(m0, type = 2)
  a1 <- car::Anova(m1, type = 2)
  d0 <- sex_diff(m0); d1 <- sex_diff(m1)
  
  tibble(
    Variable       = v,
    n              = nrow(tmp),
    diff_unadj     = d0["est"], diff_unadj_lo = d0["lo"], diff_unadj_hi = d0["hi"],
    diff_adj       = d1["est"], diff_adj_lo   = d1["lo"], diff_adj_hi   = d1["hi"],
    F_sex_adj      = a1["Sex", "F value"],
    df_resid_adj   = a1["Residuals", "Df"],
    p_sex_unadj    = a0["Sex",   "Pr(>F)"],
    p_sex_adjBatch = a1["Sex",   "Pr(>F)"],
    p_batch        = a1["Batch", "Pr(>F)"]
  )
}) %>%
  bind_rows() %>%
  left_join(var_info, by = "Variable") %>%
  mutate(p_sex_unadj_FDR    = p.adjust(p_sex_unadj,    method = "BH"),
         p_sex_adjBatch_FDR = p.adjust(p_sex_adjBatch, method = "BH"),
         p_batch_FDR        = p.adjust(p_batch,        method = "BH")) %>%
  ungroup() %>%
  mutate(sex_call_unchanged = (p_sex_unadj_FDR < 0.05) == (p_sex_adjBatch_FDR < 0.05),
         pct_change_est     = 100 * (diff_adj - diff_unadj) / abs(diff_unadj))

cat("\n--- Sex effect, unadjusted vs batch-adjusted (Type II) ---\n")
print(as.data.frame(batch_check %>%
                      select(Label, diff_unadj, diff_adj, p_sex_unadj_FDR, p_sex_adjBatch_FDR,
                             p_batch, sex_call_unchanged)), digits = 3)

# =========================================================
# SECTION 2: LARGEST BATCH ALONE (Batch1, n = 40)
#   Lower power than the pooled sample: judge by direction and
#   effect size, not only p < 0.05.
# =========================================================
b1 <- df %>% filter(Batch == "Batch1")
cat("\n--- Sex counts in Batch1 ---\n"); print(table(b1$Sex))

sens_b1 <- lapply(key_vars, function(v) {
  tmp <- b1 %>% filter(!is.na(.data[[v]]), !is.na(Sex))
  if (n_distinct(tmp$Sex) < 2) return(NULL)
  f  <- as.formula(paste0("`", v, "` ~ Sex"))
  tt <- t.test(f, data = tmp)                       # Welch
  cd <- tryCatch(effsize::cohen.d(f, data = tmp),   # first level (F) - second (M)
                 error = function(e) NULL)
  tibble(Variable = v,
         n_F = sum(tmp$Sex == "F"), n_M = sum(tmp$Sex == "M"),
         mean_F = unname(tt$estimate[1]), mean_M = unname(tt$estimate[2]),
         t = unname(tt$statistic), df = unname(tt$parameter), p = tt$p.value,
         d    = if (is.null(cd)) NA_real_ else unname(cd$estimate),
         d_lo = if (is.null(cd)) NA_real_ else unname(cd$conf.int[1]),
         d_hi = if (is.null(cd)) NA_real_ else unname(cd$conf.int[2]))
}) %>% bind_rows()

# Pooled-sample d for comparison with Batch 1
d_all <- lapply(key_vars, function(v) {
  tmp <- df %>% filter(!is.na(.data[[v]]), !is.na(Sex))
  cd  <- effsize::cohen.d(as.formula(paste0("`", v, "` ~ Sex")), data = tmp)
  tibble(Variable = v, d_all = unname(cd$estimate),
         d_all_lo = unname(cd$conf.int[1]), d_all_hi = unname(cd$conf.int[2]))
}) %>% bind_rows()

sens_b1 <- sens_b1 %>%
  left_join(d_all, by = "Variable") %>%
  mutate(same_direction = sign(d) == sign(d_all))

cat("\n--- Batch1-only sensitivity (key endpoints) ---\n")
print(as.data.frame(sens_b1), digits = 3)

# =========================================================
# SECTION 2B: DOES THE SEX EFFECT DIFFER BETWEEN BATCHES?
#   Sex x Batch interaction, Type II SS.
# =========================================================
batch_interaction <- lapply(var_info$Variable, function(v) {
  tmp <- df %>% filter(!is.na(.data[[v]]), !is.na(Sex), !is.na(Batch))
  m <- lm(as.formula(paste0("`", v, "` ~ Sex * Batch")), data = tmp)
  a <- car::Anova(m, type = 2)
  tibble(Variable = v,
         F_SexxBatch  = a["Sex:Batch", "F value"],
         df1          = a["Sex:Batch", "Df"],
         df2          = a["Residuals", "Df"],
         p_SexxBatch  = a["Sex:Batch", "Pr(>F)"])
}) %>% bind_rows() %>% left_join(var_info, by = "Variable")
cat("\n--- Sex x Batch interaction ---\n")
print(as.data.frame(batch_interaction %>% select(Label, F_SexxBatch, df1, df2, p_SexxBatch)), digits = 3)

# =========================================================
# TABLE S4: formatted for the supplement
# =========================================================
table_s4 <- batch_check %>%
  left_join(sens_b1 %>% select(Variable, n_F, n_M, t, df, p, d, d_lo, d_hi),
            by = "Variable") %>%
  transmute(
    Family,
    Endpoint                            = Label,
    `Pooled: F - M [95% CI]`            = fmt_ci(diff_unadj, diff_unadj_lo, diff_unadj_hi),
    `Pooled: FDR p`                     = fmt_p(p_sex_unadj_FDR),
    `Batch-adjusted: F - M [95% CI]`    = fmt_ci(diff_adj, diff_adj_lo, diff_adj_hi),
    `Batch-adjusted: F (df)`            = sprintf("%.2f (1, %d)", F_sex_adj, as.integer(df_resid_adj)),
    `Batch-adjusted: FDR p`             = fmt_p(p_sex_adjBatch_FDR),
    `Batch effect: FDR p`               = fmt_p(p_batch_FDR),
    `Batch 1 only: t (df)`              = ifelse(is.na(t), "", sprintf("%.2f (%.1f)", t, df)),
    `Batch 1 only: p`                   = ifelse(is.na(p), "", fmt_p(p)),
    `Batch 1 only: d [95% CI]`          = ifelse(is.na(d), "", fmt_ci(d, d_lo, d_hi))
  ) %>%
  arrange(desc(Family == "Conventional"))

s4_note <- paste(
  "Sex differences (F - M) from linear models without (pooled) and with batch as a fixed covariate;",
  "p values from Type II ANOVA, Benjamini-Hochberg FDR-corrected across the 17 whole-session endpoints.",
  "Batch 1 only: Welch's t-test and Cohen's d (F - M) within the largest batch (20 females, 20 males), shown for key endpoints.")

write_csv(table_s4, file.path(out_dir, "Table_S4_Batch_Robustness.csv"))
write_xlsx(list(Table_S4 = table_s4, Note = tibble(Note = s4_note)),
           file.path(out_dir, "Table_S4_Batch_Robustness.xlsx"))

# =========================================================
# SECTION 3 (OPTIONAL): BATCH AS A RANDOM EFFECT
#   Only 6 batches, so the variance estimate is imprecise.
#   Singular fit = batch variance ~ 0 (reassuring).
#   Warnings are recorded, not used to discard the model.
# =========================================================
if (requireNamespace("lmerTest", quietly = TRUE)) {
  batch_mixed <- lapply(var_info$Variable, function(v) {
    tmp  <- df %>% filter(!is.na(.data[[v]]), !is.na(Sex), !is.na(Batch))
    warn <- character(0)
    mm <- withCallingHandlers(
      tryCatch(lmerTest::lmer(as.formula(paste0("`", v, "` ~ Sex + (1|Batch)")),
                              data = tmp, REML = TRUE),
               error = function(e) NULL),
      warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") },
      message = function(m) invokeRestart("muffleMessage"))
    if (is.null(mm))
      return(tibble(Variable = v, ICC_batch = NA_real_, p_sex_mixed = NA_real_,
                    singular_fit = NA, warnings = "model failed"))
    vc <- as.data.frame(lme4::VarCorr(mm))
    tibble(Variable     = v,
           ICC_batch    = vc$vcov[vc$grp == "Batch"] / sum(vc$vcov),
           p_sex_mixed  = summary(mm)$coefficients["SexM", "Pr(>|t|)"],
           singular_fit = lme4::isSingular(mm),
           warnings     = paste(unique(warn), collapse = "; "))
  }) %>%
    bind_rows() %>%
    left_join(var_info, by = "Variable") %>%
    mutate(p_sex_mixed_FDR = p.adjust(p_sex_mixed, method = "BH")) %>%
    ungroup()
  cat("\n--- Mixed model: Sex + (1|Batch) ---\n")
  print(as.data.frame(batch_mixed %>% select(Label, ICC_batch, p_sex_mixed_FDR, singular_fit)),
        digits = 3)
} else {
  batch_mixed <- tibble(Note = "lmerTest not installed; skipped. install.packages('lmerTest')")
  message("Section 3 skipped: install lmerTest to run the mixed model.")
}

# =========================================================
# SECTION 4 (OPTIONAL): DO BATCHES DIFFER? (descriptive)
# =========================================================
batch_kw <- lapply(var_info$Variable, function(v) {
  tmp <- df %>% filter(!is.na(.data[[v]]), !is.na(Batch))
  if (n_distinct(tmp$Batch) < 2) return(NULL)
  k <- kruskal.test(as.formula(paste0("`", v, "` ~ Batch")), data = tmp)
  tibble(Variable = v, KW_chisq = unname(k$statistic),
         KW_df = unname(k$parameter), KW_p = k$p.value)
}) %>%
  bind_rows() %>%
  left_join(var_info, by = "Variable") %>%
  mutate(KW_p_FDR = p.adjust(KW_p, method = "BH")) %>%
  ungroup()

# =========================================================
# SAVE FULL OUTPUT + SESSION INFO
# =========================================================
write_xlsx(
  list(Table_S3         = table_s3,
       Table_S4         = table_s4,
       Covariate_TypeII = batch_check,
       Sensitivity_B1   = sens_b1,
       SexxBatch        = batch_interaction,
       Mixed_Model      = batch_mixed,
       KruskalWallis    = batch_kw),
  file.path(out_dir, "Batch_Robustness_full.xlsx"))

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))

cat("\nDone. Outputs in", normalizePath(out_dir), "\n")

# ---------------------------------------------------------
# HOW TO READ IT
#   Table S3: both sexes in every batch + Fisher p > 0.05
#             => sex not confounded with batch.
#   Table S4: batch-adjusted F - M close to pooled F - M and still
#             FDR-significant for distance from bottom, IM, calculated
#             immobility and zones => batch does not drive the result.
#             Batch 1 only: same sign and similar d as pooled (see
#             sens_b1$same_direction, d vs d_all) is what matters.
#   Mixed model: small ICC_batch (< 0.10) => batch explains little variance.
#   Kruskal-Wallis: describes batch differences only; secondary.
# ---------------------------------------------------------