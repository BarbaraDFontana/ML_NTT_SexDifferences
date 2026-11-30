# =====================================================================
# Project paths - every script sources this file.
# Open the project (ML_NTT_SexDifferences.Rproj) or setwd() to the repository root.
# =====================================================================
DATA_DIR       <- "data"                          # NTT metrics, predictions, metadata
CLASSIFIER_DIR <- file.path("data", "classifier") # annotated CSVs, consensus labels, models
RESULTS_DIR    <- "results"                       # all tables and figures are written here
for (d in c(DATA_DIR, CLASSIFIER_DIR, RESULTS_DIR)) dir.create(d, showWarnings = FALSE, recursive = TRUE)

# =====================================================================
# Animals excluded from ALL analyses (revision R1)
# IDs 63 (female) and 64 (male): the recordings ended at ~242 s instead of
# 300 s (see Recording_s in data/animal_metadata.csv). Final n = 39 per sex.
# This is the only place the IDs are listed. They are removed where the raw
# data are read:
#   - scripts/02_behavioral_metrics/01_merge_states_with_metrics.R
#     (NTT tables + predicted states -> every *_with_behaviors.csv file)
#   - scripts/04_clustering_transitions/01_clustering_phenotyping_transitions.R
#     (frame-level predictions re-read for the transition matrices)
# Set to integer(0) to reproduce the original n = 80 analysis.
# =====================================================================
excluded_ids <- c(63, 64)

# Sanity check called by every analysis script after the data are loaded:
# stops if an excluded animal is still present, and prints n per sex.
check_n_per_sex <- function(df, where = "") {
  ids <- as.integer(df$ID)
  if (any(ids %in% excluded_ids))
    stop(where, ": excluded animal(s) still present: ",
         paste(intersect(ids, excluded_ids), collapse = ", "))
  first <- !duplicated(ids)
  n <- table(Sex = df$Sex[first], useNA = "ifany")
  message(where, ": n per sex = ", paste(names(n), n, sep = " ", collapse = ", "))
  invisible(n)
}
