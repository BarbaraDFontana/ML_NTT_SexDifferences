# ML_NTT_SexDifferences

Data and analysis code for:

> Fontana B.D., Pretzel C.W., Fontoura K., Borba J.V., Resmim C.M., Parker M.O., Rosemberg D.B. *Beyond conventional endpoints: sex differences and individual behavioral profiles in zebrafish (Danio rerio) responses to novelty.*

Adult zebrafish (n = 80; 40 females, 40 males) were tested in the novel tank test (NTT). Two recordings (fish 63, female, and 64, male) ended at about 242 s instead of 300 s and are excluded from all analyses (final n = 39 per sex). The exclusion is set once, in `config.R` (`excluded_ids`). Pose was tracked with DeepLabCut, four behavioural states (Baseline Exploration, Hyperactive State, Thrashing, Immobility) were classified with a supervised model, and sex differences were analysed with conventional, time-resolved and individual-profile (clustering) analyses.

## Repository structure

```
config.R                          paths used by every script (run from the repository root)
R/Model_Functions.R               helper functions for pose-based feature extraction
data/
  NTT_5min.csv, NTT_30sec.csv     conventional NTT metrics per animal (5-min and 30-s bins)
  NTT_5min_with_behaviors.csv     + time/episodes in each ML state (output of 02_behavioral_metrics/01)
  NTT_30sec_with_behaviors.csv
  NTT_5min_with_behaviors_batch.csv  same as the 5-min file, with the testing batch
  Predicted_Behaviors.rds         frame-by-frame predicted state of every animal (classifier output)
  ID.xlsx                         animal ID and sex
  animal_metadata.csv             animal ID, sex, testing batch, recording length
  classifier/
    CSVs/                         DeepLabCut tracking of the 20 annotated training fish + labeled_list.rds
    Consensus_Labels.csv          consensus labels of the two raters
    model_xgbTree.rds             final XGBoost model; best_hyperparameters.csv, final_model_metrics.csv
scripts/
  01_classifier/                  labels -> features -> model comparison
  02_behavioral_metrics/          merge predicted states with NTT metrics; state signatures
  03_sex_comparisons/             whole-session, time-course, first-vs-last bin, batch robustness
  04_clustering_transitions/      behavioural profiles, transitions, sensitivity to k
  05_manuscript_figures/          copies the figure panels used in the paper to results/Manuscript_Figures
results/                          all tables and figures are written here (not stored on GitHub)
```

## How to run

1. Open `ML_NTT_SexDifferences.Rproj` in RStudio (or `setwd()` to the repository root).
2. Install the packages listed below.
3. Run everything with `source("run_all.R")` (log in `results/run_log.txt`), or run the scripts in numerical order within each folder. `04_clustering_transitions/02_cluster_k_sensitivity.R` must be run in the same R session, straight after `01_clustering_phenotyping_transitions.R`.

All analyses (`02`–`05`) run from the files in `data/` in about a minute. The classifier scripts (`01_classifier`) retrain all four models and take several hours; they are skipped unless you set `RUN_CLASSIFIER <- TRUE` in `run_all.R`. The trained XGBoost model used in the paper is provided in `data/classifier/`.

Louvain clustering uses random numbers; the bootstrap Jaccard values, Table S3B and the Fig. S2 metrics can differ slightly between computers. The values in the paper were obtained with R 4.4.0 on Windows.

## Scripts and where their results appear in the paper

| Script | What it does | Paper |
|---|---|---|
| `01_classifier/01_add_consensus_labels.R` | Assigns consensus labels to annotated frames (BS/TR merged into TR) | Methods |
| `01_classifier/02_feature_extraction.R` | Sliding-window postural/kinematic features (7–31 frames), modal label per window, class-stratified 80:20 split | Methods |
| `01_classifier/03_train_compare_models.R` | RF, XGBoost, k-NN and MLP with grid search and 10-fold CV; test metrics; feature importance | Table S2, Fig. S1 |
| `02_behavioral_metrics/01_merge_states_with_metrics.R` | Time and episodes in each state per animal (5-min, 30-s) | input to all analyses |
| `02_behavioral_metrics/02_state_signatures_correlations.R` | State time budget; Pearson correlations of states with conventional metrics | Fig. 1A, 1C |
| `03_sex_comparisons/01_whole_session_sex_comparisons.R` | Welch t-tests, Wilcoxon sensitivity, Cohen's d, BH-FDR across 17 endpoints; zone RM-ANOVA | Fig. 2, Fig. S3 |
| `03_sex_comparisons/02_time_course_sex_comparisons.R` | Sex × Time RM-ANOVA; Wilcoxon post hoc between sexes and within sex (Holm) | Fig. 3A–B, Fig. S3 |
| `03_sex_comparisons/03_first_vs_last_bin_dumbbell.R` | Standardised first vs last 30-s bin | Fig. 3C |
| `03_sex_comparisons/04_batch_robustness.R` | Batch × sex counts, batch-adjusted models, Sex × Batch interaction, largest batch alone | Table S1 |
| `04_clustering_transitions/01_clustering_phenotyping_transitions.R` | kNN-graph Louvain clustering, k selection, bootstrap stability, UMAP, cluster × sex enrichment, transition matrices, comparisons on variables not used for clustering | Fig. 1B, Fig. 4, Fig. S2, Table S3A/C |
| `04_clustering_transitions/02_cluster_k_sensitivity.R` | Sensitivity of the partition to k (ARI, per-cluster Jaccard) | Table S3B |
| `05_manuscript_figures/01_collect_manuscript_figures.R` | Copies the PDF panels of Figs 1–4, S2 and S3 into `results/Manuscript_Figures` | Figures |

## Data dictionary (main columns)

* `ID`: animal identifier (1–80), matching `ID.xlsx` and `animal_metadata.csv`.
* `Batch` (`animal_metadata.csv`): testing batch (Batch1–Batch6).
* `Recording_s`: recording length. Animals 63 and 64 were recorded for about 242 s (excluded from all analyses); all others for 300 s.
* `Predicted_Behaviors.rds`: list with one data frame per animal (`frame`, `behavior.smoothed` = predicted state after the 15-frame rolling mode; 30 frames/s).
* `Distance_m`, `Mean_speed_m_s`, `Max_speed_m_s`, `Mean_dist_from_bottom_m`: head-based locomotor and vertical measures.
* `Bottom/Middle/Top_time_s` and `_entries`: zone occupancy (water column divided into thirds).
* `Time_immobile_s`: calculated immobility (SD of horizontal head position < 1 mm over 1 s, sustained ≥ 2 s).
* `Acceleration_time_s`: **fast-swimming time** in the paper (speed > 6 cm/s for ≥ 0.5 s).
* `Tortuosity_time_s`: time with tortuosity > 2 for ≥ 0.5 s.
* `Absolute_turn_angle_deg`, `Meander_deg_per_m`: turning measures.
* `NB_time_s`, `HS_time_s`, `TR_time_s`, `IM_time_s`: time in Baseline Exploration (NB in the code = BE in the paper), Hyperactive State, Thrashing and Immobility.

Full definitions of the conventional metrics are given in the Methods.

## Files not stored on GitHub

The full frame-by-frame pose features of the 80 experimental animals (~350 MB) are available on request. `data/Predicted_Behaviors.rds` contains the predicted states needed by every analysis.

## R packages

afex, broom, car, caret, cluster, clusterCrit, doParallel, dplyr, effsize, emmeans, fields, ggnewscale, ggpattern, ggplot2, ggrepel, gridExtra, igraph, lme4, lmerTest, mclust, multcomp, multcompView, patchwork, pracma, pROC, purrr, randomForest, RColorBrewer, readr, readxl, rstatix, signal, slider, tibble, tidyr, umap, writexl, zoo (plus xgboost via caret).

Analyses were run in R 4.4.0.

## Contact

Barbara D. Fontana (fontana.bd@gmail.com) · Denis B. Rosemberg (dbrosemberg@gmail.com)
