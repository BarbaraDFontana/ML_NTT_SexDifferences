# =====================================================================
# 03 - First vs last 30-s bin (standardised values)
# Fontana et al. - Sex differences in zebrafish novel tank behaviour
# https://github.com/BarbaraDFontana/ML_NTT_SexDifferences
# ---------------------------------------------------------------------
# Purpose : z-scores across all animals and bins; mean per sex in first and last bin
# Inputs  : data/NTT_30sec_with_behaviors.csv, data/ID.xlsx
# Outputs : results/NTT_Sex_Comparison/30sec_Timecourse_Plots/
# Paper   : Fig. 3C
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
# NTT — HABITUATION INDEX  +  DUMBBELL   (two-panel synthesis)
#   TOP : habituation (exploration) index over time
#         = mean z( distance from bottom ) + z( distance traveled )
#         both rise with habituation -> no sign flips. Ribbon +/- SEM,
#         stars from your gated rm-ANOVA + Holm post-hoc.
#   BOT : dumbbell - each of the 5 params, 30 s -> 300 s shift, F vs M.
# Drops in AFTER your time-course script (reuses time_df,
# sex_colors, out_dir, plot_dir) or runs standalone.
# =========================================================
library(dplyr); library(tidyr); library(ggplot2)
library(afex);  library(emmeans)
if (!requireNamespace("patchwork", quietly = TRUE))
  stop("Install patchwork first:  install.packages('patchwork')")
library(patchwork)
ALPHA <- 0.05

# ---- fallback loader if run standalone ----------------------------
if (!exists("time_df")) {
  library(readr); library(readxl)
  base_path  <- DATA_DIR
  out_dir   <- file.path(RESULTS_DIR, "NTT_Sex_Comparison")
  plot_dir  <- file.path(out_dir, "30sec_Timecourse_Plots")
  dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
  sex_colors <- c(F = "#8E44AD", M = "#00D2D7")
  time_df <- read_csv(file.path(base_path, "NTT_30sec_with_behaviors.csv"),
                      show_col_types = FALSE) %>% mutate(ID = sprintf("%02d", as.integer(ID)))
  id_df <- read_excel(file.path(base_path, "ID.xlsx")) %>%
    mutate(ID = sprintf("%02d", as.integer(ID)))
  time_df <- time_df %>% left_join(id_df, by = "ID") %>%
    mutate(Sex = factor(Sex, levels = c("F","M")),
           Distance_cm = Distance_m * 100,
           Mean_dist_from_bottom_cm = Mean_dist_from_bottom_m * 100,
           TimeBin = factor(bin, levels = 1:10,
             labels = c("30","60","90","120","150","180","210","240","270","300")))
}
check_n_per_sex(time_df, "03_first_vs_last_bin")

# =========================================================
# TOP PANEL — HABITUATION (EXPLORATION) INDEX
#   Edit INDEX_VARS to combine other metrics (all assumed to
#   INCREASE with habituation; flip a var's sign by negating its z).
# =========================================================
INDEX_VARS <- c("Mean_dist_from_bottom_cm", "Distance_cm")
INDEX_VARS <- INDEX_VARS[INDEX_VARS %in% names(time_df)]

zi <- time_df %>% select(ID, Sex, TimeBin, bin, all_of(INDEX_VARS))
for (v in INDEX_VARS) { x <- zi[[v]]; zi[[paste0(v, "_z")]] <- (x - mean(x, na.rm = TRUE)) / sd(x, na.rm = TRUE) }
zi$Hab <- rowMeans(zi[paste0(INDEX_VARS, "_z")], na.rm = TRUE)

write.csv(zi %>% select(ID, Sex, TimeBin, bin, Hab),
          file.path(out_dir, "30sec_HabIndex_perfish.csv"), row.names = FALSE)

idx_sum <- zi %>% group_by(Sex, TimeBin) %>%
  summarise(n = sum(!is.na(Hab)), mean = mean(Hab, na.rm = TRUE),
            sem = sd(Hab, na.rm = TRUE) / sqrt(n), .groups = "drop") %>%
  mutate(ymin = mean - sem, ymax = mean + sem,
         TimeBin_num = as.numeric(as.character(TimeBin)))
write.csv(idx_sum, file.path(out_dir, "30sec_HabIndex_summary.csv"), row.names = FALSE)

# ---- gated rm-ANOVA + Holm post-hoc (your framework) -> stars ----
n_bins <- nlevels(time_df$TimeBin)
itmp <- zi %>% select(ID, Sex, TimeBin, Hab) %>% na.omit() %>% mutate(ID = factor(ID))
cids <- itmp %>% count(ID) %>% filter(n == n_bins) %>% pull(ID)
itmp <- itmp %>% filter(ID %in% cids)
star_lab <- function(p) ifelse(p < .001,"***", ifelse(p < .01,"**", ifelse(p < .05,"*","")))
idx_star <- NULL
mi <- tryCatch(afex::aov_ez("ID","Hab",itmp,within="TimeBin",between="Sex",type=3), error=function(e) NULL)
if (!is.null(mi)) {
  at <- as.data.frame(mi$anova_table); at$Effect <- rownames(at)
  write.csv(at, file.path(out_dir, "30sec_HabIndex_ANOVA.csv"), row.names = FALSE)
  pin <- at$`Pr(>F)`[at$Effect=="Sex:TimeBin"]; pin <- ifelse(length(pin)==0, NA, pin)
  psx <- at$`Pr(>F)`[at$Effect=="Sex"];         psx <- ifelse(length(psx)==0, NA, psx)
  if ((!is.na(pin) && pin < ALPHA) || (!is.na(psx) && psx < ALPHA)) {
    emm <- emmeans(mi, ~ Sex | TimeBin); ph <- as.data.frame(pairs(emm, adjust="none"))
    if (!"p.value" %in% names(ph) && "p" %in% names(ph)) ph$p.value <- ph$p
    ph$p.value <- p.adjust(ph$p.value, method="holm")
    write.csv(ph, file.path(out_dir, "30sec_HabIndex_PostHoc.csv"), row.names = FALSE)
    idx_star <- ph %>% filter(!is.na(p.value), p.value < ALPHA) %>%
      mutate(TimeBin_num = as.numeric(as.character(TimeBin)), label = star_lab(p.value)) %>%
      left_join(idx_sum %>% group_by(TimeBin_num) %>% summarise(ytop = max(ymax), .groups="drop"),
                by = "TimeBin_num") %>% mutate(y = ytop + 0.12)
  }
}

p_idx <- ggplot(idx_sum, aes(TimeBin_num, mean, color = Sex, fill = Sex, group = Sex)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60", linewidth = 0.5) +
  geom_ribbon(aes(ymin = ymin, ymax = ymax), alpha = 0.2, color = NA) +
  geom_line(linewidth = 1.2) + geom_point(size = 3) +
  scale_color_manual(values = sex_colors) + scale_fill_manual(values = sex_colors) +
  scale_x_continuous(breaks = seq(30, 300, 30)) +
  labs(title = "Habituation (exploration) index",
       x = "Time Bins (s)",
       y = "Index (z)  -  higher = more explorative\nz(distance from bottom) + z(distance traveled)") +
  theme_classic(base_size = 13) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), plot.title = element_text(face = "bold"))
if (!is.null(idx_star) && nrow(idx_star) > 0)
  p_idx <- p_idx + geom_text(data = idx_star, aes(TimeBin_num, y, label = label),
                             inherit.aes = FALSE, size = 5)

# =========================================================
# BOTTOM PANEL — DUMBBELL (5 params, 30 s -> 300 s)
# =========================================================
PMAP <- c(Distance="Distance_cm", DistBottom="Mean_dist_from_bottom_cm",
          Immobility="IM_time_s", Hyperactive="HS_time_s", Thrashing="TR_time_s")
DISP <- c(Distance="Distance traveled", DistBottom="Distance from bottom",
          Immobility="Immobility", Hyperactive="Hyperactive state", Thrashing="Thrashing")
PMAP <- PMAP[PMAP %in% names(time_df)]
dat <- time_df
for (k in names(PMAP)) { x <- dat[[PMAP[[k]]]]; dat[[paste0(k,"_z")]] <- (x - mean(x, na.rm=TRUE)) / sd(x, na.rm=TRUE) }

plev <- c("Immobility","Thrashing","Hyperactive state","Distance from bottom","Distance traveled")
db <- dat %>% filter(bin %in% c(1, 10)) %>%
  group_by(Sex, bin) %>%
  summarise(across(ends_with("_z"), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  pivot_longer(ends_with("_z"), names_to = "ParamRaw", values_to = "z") %>%
  mutate(key = sub("_z$", "", ParamRaw), Param = factor(DISP[key], levels = plev),
         tp = ifelse(bin == 1, "early", "late")) %>%
  select(Sex, Param, tp, z) %>% pivot_wider(names_from = tp, values_from = z) %>%
  mutate(y = as.numeric(Param) + ifelse(Sex == "F", 0.16, -0.16))

p_db <- ggplot(db) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey60", linewidth = 0.5) +
  geom_segment(aes(x = early, xend = late, y = y, yend = y, color = Sex),
               linewidth = 2.2, lineend = "round") +
  geom_point(aes(x = early, y = y, color = Sex), shape = 21, fill = "white", size = 3, stroke = 1.3) +
  geom_point(aes(x = late,  y = y, color = Sex), size = 3.4) +
  scale_color_manual(values = sex_colors) +
  scale_y_continuous(breaks = seq_along(plev), labels = plev) +
  labs(title = "Early -> late shift per parameter (30 s vs 300 s)",
       x = "Standardized value (z)   -   left = less, right = more", y = NULL,
       caption = "open dot = 30 s   |   filled dot = 300 s   |   line = change over session") +
  theme_classic(base_size = 13) +
  theme(plot.title = element_text(face = "bold"), plot.caption = element_text(color = "grey40"))

# =========================================================
# ASSEMBLE + SAVE
# =========================================================
final <- p_idx / p_db + plot_layout(heights = c(1, 1)) +
  plot_annotation(title = "NTT: habituation index + per-parameter shift",
                  theme = theme(plot.title = element_text(face = "bold", size = 15)))
ggsave(file.path(plot_dir, "HabIndex_Dumbbell_30sec.pdf"), final, width = 9, height = 10)
ggsave(file.path(plot_dir, "HabIndex_30sec.pdf"),  p_idx, width = 8,   height = 5)
ggsave(file.path(plot_dir, "Dumbbell_30sec.pdf"),  p_db,  width = 8.5, height = 5)

cat("\nDone. Index combines:", paste(INDEX_VARS, collapse = " + "), "\n",
    " combined -> HabIndex_Dumbbell_30sec.pdf\n",
    " panels   -> HabIndex_30sec.pdf / Dumbbell_30sec.pdf\n",
    " stats    -> 30sec_HabIndex_ANOVA.csv (+ _PostHoc.csv if gated), _summary/_perfish.csv\n")
