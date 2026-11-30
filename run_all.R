# =====================================================================
# Run the whole analysis pipeline and log what worked.
# Open ML_NTT_SexDifferences.Rproj (or setwd() to this folder), then:
#   source("run_all.R")
# Each script runs in its own environment; the two clustering scripts
# share one (the k-sensitivity script reuses the clustering objects).
# A log is written to results/run_log.txt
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

# The classifier steps retrain all four models (several hours). They are off by
# default; the trained XGBoost model is provided in data/classifier/.
RUN_CLASSIFIER <- FALSE

steps <- list(
  # classifier (only if RUN_CLASSIFIER is TRUE and the annotated files are present)
  list(files = "scripts/01_classifier/01_add_consensus_labels.R",
       needs = file.path(CLASSIFIER_DIR, "Consensus_Labels.csv")),
  list(files = "scripts/01_classifier/02_feature_extraction.R",
       needs = file.path(CLASSIFIER_DIR, "CSVs", "labeled_list.rds")),
  list(files = "scripts/01_classifier/03_train_compare_models.R",
       needs = file.path(CLASSIFIER_DIR, "df_training_15.rds")),
  # behavioural metrics
  list(files = "scripts/02_behavioral_metrics/01_merge_states_with_metrics.R",
       needs = file.path(DATA_DIR, "Predicted_Behaviors.rds")),
  list(files = "scripts/02_behavioral_metrics/02_state_signatures_correlations.R"),
  # sex comparisons
  list(files = "scripts/03_sex_comparisons/01_whole_session_sex_comparisons.R"),
  list(files = "scripts/03_sex_comparisons/02_time_course_sex_comparisons.R"),
  list(files = "scripts/03_sex_comparisons/03_first_vs_last_bin_dumbbell.R"),
  list(files = "scripts/03_sex_comparisons/04_batch_robustness.R"),
  # clustering + transitions (same environment for both)
  list(files = c("scripts/04_clustering_transitions/01_clustering_phenotyping_transitions.R",
                 "scripts/04_clustering_transitions/02_cluster_k_sensitivity.R"),
       needs = file.path(DATA_DIR, "Predicted_Behaviors.rds")),
  # PDF panels of the manuscript figures -> results/Manuscript_Figures
  list(files = "scripts/05_manuscript_figures/01_collect_manuscript_figures.R")
)

log <- data.frame(script = character(), status = character(), minutes = numeric(),
                  message = character(), stringsAsFactors = FALSE)

for (st in steps) {
  if (!RUN_CLASSIFIER && any(grepl("01_classifier", st$files))) {
    for (f in st$files) log[nrow(log) + 1, ] <- list(f, "SKIPPED", NA, "RUN_CLASSIFIER is FALSE")
    message("SKIP  ", paste(st$files, collapse = " + "), "  (RUN_CLASSIFIER is FALSE)")
    next
  }
  if (!is.null(st$needs) && !file.exists(st$needs)) {
    for (f in st$files)
      log[nrow(log) + 1, ] <- list(f, "SKIPPED", NA, paste("missing input:", st$needs))
    message("SKIP  ", paste(st$files, collapse = " + "), "  (missing ", st$needs, ")")
    next
  }
  env <- new.env(parent = globalenv())
  for (f in st$files) {
    message("RUN   ", f)
    t0 <- Sys.time()
    res <- tryCatch({ sys.source(f, envir = env, chdir = FALSE); "OK" },
                    error = function(e) paste("ERROR:", conditionMessage(e)))
    graphics.off()
    mins <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2)
    log[nrow(log) + 1, ] <- list(f, ifelse(res == "OK", "OK", "FAILED"), mins,
                                 ifelse(res == "OK", "", res))
    message(ifelse(res == "OK", "  OK  ", "  FAIL "), mins, " min  ", ifelse(res == "OK", "", res))
    if (res != "OK") break   # later script in the same step depends on this one
  }
}

dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)
write.csv(log, file.path(RESULTS_DIR, "run_log.csv"), row.names = FALSE)
writeLines(capture.output(print(log, right = FALSE), sessionInfo()),
           file.path(RESULTS_DIR, "run_log.txt"))
print(log[, c("script", "status", "minutes")], right = FALSE)
cat("\nLog written to", file.path(RESULTS_DIR, "run_log.txt"), "\n")
