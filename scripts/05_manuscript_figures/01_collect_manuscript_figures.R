# =====================================================================
# Collect the PDF panels used in the manuscript figures
# Copies the panels written by scripts 02-04 into results/Manuscript_Figures/
# (one folder per figure, files named by panel) for final assembly in Inkscape.
# Run after the analysis scripts (run_all.R does this as the last step).
# Fig. S1 (classifier) comes from scripts/01_classifier and is not collected here.
# =====================================================================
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

comb <- file.path(RESULTS_DIR, "NTT_Combined_Exploration", "Plots")
sexp <- file.path(RESULTS_DIR, "NTT_Sex_Comparison", "Plots")
tc   <- file.path(RESULTS_DIR, "NTT_Sex_Comparison", "30sec_Timecourse_Plots")
phen <- file.path(RESULTS_DIR, "Behavioral_Phenotyping", "Plots")

panels <- data.frame(rbind(
  # figure  panel                          source file
  c("Fig1",  "A_State_TimeBudget",            file.path(comb, "State_TimeBudget.pdf")),
  c("Fig1",  "B_Transition_Matrix",           file.path(phen, "Transition_Bubble_Overall.pdf")),
  c("Fig1",  "C_State_Signature_Heatmap",     file.path(comb, "State_Signature_Heatmap.pdf")),
  c("Fig2",  "A1_Distance",                   file.path(sexp, "BarPlot_Distance_cm.pdf")),
  c("Fig2",  "A2_Distance_from_bottom",       file.path(sexp, "BarPlot_Mean_dist_from_bottom_cm.pdf")),
  c("Fig2",  "A3_Time_in_zones",              file.path(sexp, "Zone_Time_grouped.pdf")),
  c("Fig2",  "B1_HS",                         file.path(sexp, "BarPlot_HS_time_s.pdf")),
  c("Fig2",  "B2_TR",                         file.path(sexp, "BarPlot_TR_time_s.pdf")),
  c("Fig2",  "B3_IM",                         file.path(sexp, "BarPlot_IM_time_s.pdf")),
  c("Fig3",  "A1_Distance_30s",               file.path(tc,   "Distance_cm_30sec.pdf")),
  c("Fig3",  "A2_Distance_from_bottom_30s",   file.path(tc,   "Mean_dist_from_bottom_cm_30sec.pdf")),
  c("Fig3",  "B1_HS_30s",                     file.path(tc,   "HS_time_s_30sec.pdf")),
  c("Fig3",  "B2_TR_30s",                     file.path(tc,   "TR_time_s_30sec.pdf")),
  c("Fig3",  "B3_IM_30s",                     file.path(tc,   "IM_time_s_30sec.pdf")),
  c("Fig3",  "C_Dumbbell",                    file.path(tc,   "Dumbbell_30sec.pdf")),
  c("Fig4",  "A_UMAP",                        file.path(phen, "UMAP.pdf")),
  c("Fig4",  "B_Cluster_Parameter_Means",     file.path(phen, "Cluster_Parameter_Means.pdf")),
  c("Fig4",  "C_Cluster_Sex_Distribution",    file.path(phen, "Cluster_Sex_Distribution.pdf")),
  c("FigS2", "Louvain_k_metrics",             file.path(phen, "Louvain_kMetrics.pdf")),
  c("FigS3", "A1_Turn_angle",                 file.path(sexp, "BarPlot_Absolute_turn_angle_deg.pdf")),
  c("FigS3", "A2_Turn_angle_30s",             file.path(tc,   "Absolute_turn_angle_deg_30sec.pdf")),
  c("FigS3", "B1_Calculated_immobility",      file.path(sexp, "BarPlot_Time_immobile_s.pdf")),
  c("FigS3", "B2_Calculated_immobility_30s",  file.path(tc,   "Time_immobile_s_30sec.pdf"))
), stringsAsFactors = FALSE)
names(panels) <- c("figure", "panel", "source")

out_root <- file.path(RESULTS_DIR, "Manuscript_Figures")
missing  <- panels$source[!file.exists(panels$source)]
if (length(missing) > 0)
  stop("Panel(s) not found - run the analysis scripts first:\n  ",
       paste(missing, collapse = "\n  "))

for (i in seq_len(nrow(panels))) {
  dir.create(file.path(out_root, panels$figure[i]), recursive = TRUE, showWarnings = FALSE)
  file.copy(panels$source[i],
            file.path(out_root, panels$figure[i],
                      paste0(panels$figure[i], "_", panels$panel[i], ".pdf")),
            overwrite = TRUE)
}
write.csv(panels, file.path(out_root, "panel_sources.csv"), row.names = FALSE)
cat(nrow(panels), "panels copied to", out_root, "\n")
