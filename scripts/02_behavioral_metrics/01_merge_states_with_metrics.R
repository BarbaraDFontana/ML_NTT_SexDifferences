# =====================================================================
# 01 - Merge classifier predictions with conventional NTT metrics
# Fontana et al. - Sex differences in zebrafish novel tank behaviour
# https://github.com/BarbaraDFontana/ML_NTT_SexDifferences
# ---------------------------------------------------------------------
# Purpose : seconds and episodes per state (IM, NB/BE, HS, TR) per animal for 5-min and 30-s bins
# Inputs  : data/NTT_5min.csv, data/NTT_30sec.csv, data/Predicted_Behaviors.rds
# Outputs : data/NTT_5min_with_behaviors.csv, data/NTT_30sec_with_behaviors.csv
# Paper   : input to all downstream analyses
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

# ============================================================
#  Merge Predicted Behaviors with NTT tables
#  Behaviors: IM, NB, HS, TR
#  Episode rule: >= 10 consecutive frames = 1 episode
# ============================================================

library(dplyr)
library(tidyr)

# ---- 0. Settings ----------------------------------------------
data_dir <- DATA_DIR
FPS      <- 30  # adjust if needed

# ---- 1. Load data ---------------------------------------------
ntt_5min  <- read.csv(file.path(data_dir, "NTT_5min.csv"))
ntt_30sec <- read.csv(file.path(data_dir, "NTT_30sec.csv"))
pred_list <- readRDS(file.path(data_dir, "Predicted_Behaviors.rds"))

# ---- 1b. Exclude animals listed in config.R (excluded_ids) --------
# Single exclusion point for all summary data: everything downstream reads
# the *_with_behaviors.csv files written by this script.
ntt_5min  <- ntt_5min  %>% filter(!as.integer(ID) %in% excluded_ids)
ntt_30sec <- ntt_30sec %>% filter(!as.integer(ID) %in% excluded_ids)
pred_list <- pred_list[!as.integer(gsub("^0*(\\d+).*", "\\1", names(pred_list))) %in% excluded_ids]
message("Excluded IDs: ", paste(excluded_ids, collapse = ", "),
        " | animals kept: ", n_distinct(ntt_5min$ID), " (5-min), ",
        n_distinct(ntt_30sec$ID), " (30-s), ", length(pred_list), " (predictions)")

# ---- 2. Flatten list → data frame ----------------------------
# Names like "01_NTTD1" → numeric ID 1
pred <- bind_rows(
  lapply(names(pred_list), function(animal_id) {
    df <- pred_list[[animal_id]]
    data.frame(
      ID       = as.integer(gsub("^0*(\\d+).*", "\\1", animal_id)),
      frame    = df$frame,
      behavior = toupper(trimws(df$behavior.smoothed)),
      stringsAsFactors = FALSE
    )
  })
)

# ---- 3. Assign bin from frame number -------------------------
# Frame range per bin comes from time_start/end_sec * FPS
assign_bin <- function(pred_data, bin_bounds) {
  pred_data %>%
    left_join(bin_bounds, by = "ID", relationship = "many-to-many") %>%
    filter(frame >= time_start_sec * FPS & frame < time_end_sec * FPS) %>%
    select(ID, bin, frame, behavior)
}

pred_5min  <- assign_bin(pred, ntt_5min  %>% select(ID, bin, time_start_sec, time_end_sec))
pred_30sec <- assign_bin(pred, ntt_30sec %>% select(ID, bin, time_start_sec, time_end_sec))

# ---- 4. Summarise behaviors ----------------------------------
behaviors <- c("IM", "NB", "HS", "TR")

summarise_behaviors <- function(pred_data) {
  
  # Time in seconds
  time_summary <- pred_data %>%
    filter(behavior %in% behaviors) %>%
    group_by(ID, bin, behavior) %>%
    summarise(time_s = n() / FPS, .groups = "drop")
  
  # Episodes: runs of >= 10 consecutive frames
  episode_summary <- pred_data %>%
    filter(behavior %in% behaviors) %>%
    arrange(ID, bin, frame) %>%
    group_by(ID, bin) %>%
    mutate(
      run_id = cumsum(
        behavior != lag(behavior, default = first(behavior)) |
          frame    != lag(frame,    default = first(frame) - 1) + 1
      )
    ) %>%
    ungroup() %>%
    group_by(ID, bin, behavior, run_id) %>%
    summarise(run_len = n(), .groups = "drop") %>%
    filter(run_len >= 10) %>%
    group_by(ID, bin, behavior) %>%
    summarise(episodes = n(), .groups = "drop")
  
  # All combos, fill zeros for missing behaviors
  pred_data %>%
    distinct(ID, bin) %>%
    tidyr::crossing(behavior = behaviors) %>%
    left_join(time_summary,    by = c("ID", "bin", "behavior")) %>%
    left_join(episode_summary, by = c("ID", "bin", "behavior")) %>%
    mutate(
      time_s   = replace_na(time_s,   0),
      episodes = replace_na(episodes, 0L)
    )
}

beh_5min  <- summarise_behaviors(pred_5min)
beh_30sec <- summarise_behaviors(pred_30sec)

# ---- 5. Pivot wide -------------------------------------------
pivot_wide <- function(df) {
  df %>%
    pivot_wider(
      names_from  = behavior,
      values_from = c(time_s, episodes),
      names_glue  = "{behavior}_{.value}"
    ) %>%
    select(ID, bin,
           IM_time_s, IM_episodes,
           NB_time_s, NB_episodes,
           HS_time_s, HS_episodes,
           TR_time_s, TR_episodes)
}

# ---- 6. Join with NTT tables & save --------------------------
result_5min  <- ntt_5min  %>% left_join(pivot_wide(beh_5min),  by = c("ID", "bin"))
result_30sec <- ntt_30sec %>% left_join(pivot_wide(beh_30sec), by = c("ID", "bin"))

write.csv(result_5min,
          file.path(data_dir, "NTT_5min_with_behaviors.csv"),
          row.names = FALSE)

write.csv(result_30sec,
          file.path(data_dir, "NTT_30sec_with_behaviors.csv"),
          row.names = FALSE)

cat("Done!\n")
cat("  NTT_5min_with_behaviors.csv  →", nrow(result_5min),  "rows x", ncol(result_5min),  "cols\n")
cat("  NTT_30sec_with_behaviors.csv →", nrow(result_30sec), "rows x", ncol(result_30sec), "cols\n")