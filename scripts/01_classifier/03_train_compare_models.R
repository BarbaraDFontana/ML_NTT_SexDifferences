# =====================================================================
# 03 - Train and compare RF, XGBoost, k-NN and MLP
# Fontana et al. - Sex differences in zebrafish novel tank behaviour
# https://github.com/BarbaraDFontana/ML_NTT_SexDifferences
# ---------------------------------------------------------------------
# Purpose : grid-search tuning with 10-fold CV; test-set metrics; feature importance
# Inputs  : df_training_15.rds, df_testing_15.rds
# Outputs : model_*.rds, final_model_metrics.csv, confusion matrices
# Paper   : Table S2, Fig. S1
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

# Load required libraries
library(caret)
library(pROC)
library(dplyr)
library(tidyr)
library(ggplot2)
library(gridExtra)
library(doParallel)
library(RColorBrewer)

# Enable parallel processing
cl <- makePSOCKcluster(parallel::detectCores() - 1)
registerDoParallel(cl)

set.seed(14)

# Load training and testing data
df.training.allB <- readRDS(file.path(CLASSIFIER_DIR, "df_training_15.rds"))
testing_data <- readRDS(file.path(CLASSIFIER_DIR, "df_testing_15.rds"))

# Preprocess
df.training.allB$behavior.label <- as.factor(df.training.allB$behavior.label)
testing_data$behavior.label <- as.factor(testing_data$behavior.label)
df.training.allB <- df.training.allB[-1]  # remove frame column
testing_data_x <- testing_data[, -1]     # features only
testing_data_y <- testing_data$behavior.label

# Define model list
model_list <- c("rf", "xgbTree", "knn", "mlpML")
model_labels <- c("Random Forest", "XGBoost", "k-NN", "MLP-ML")

# Define optimized tuning grids
custom_grids <- list(
  
  rf = expand.grid(
    mtry = floor(seq(2, sqrt(ncol(df.training.allB)-1)*2, length.out=10))
  ),
  
  xgbTree = expand.grid(
    nrounds = c(200, 400, 800),
    max_depth = c(4, 6, 8),
    eta = c(0.03, 0.05, 0.1),
    gamma = c(0, 1),
    colsample_bytree = 0.8,
    min_child_weight = c(1, 3),
    subsample = 0.8
  ),
  
  knn = expand.grid(
    k = seq(1,31,2)
  ),
  
  mlpML = expand.grid(
    layer1 = c(5, 10, 15, 20),
    layer2 = c(0, 5, 10),
    layer3 = c(0, 5)
  )
)

# Define train control
train_control <- trainControl(method = "cv", number = 10, classProbs = TRUE, savePredictions = "final")

# Create empty lists to store results
model_results <- list()
metrics_all <- list()
plots_list <- list()
training_times <- data.frame(Model = character(), Minutes = numeric(), stringsAsFactors = FALSE)

# Train and Save Models (only if missing)
for (i in seq_along(model_list)) {
  method <- model_list[i]
  label <- model_labels[i]
  model_path <- paste0(file.path(CLASSIFIER_DIR, "model_"), method, ".rds")
  
  if (!file.exists(model_path)) {
    cat("Training", label, "...\n")
    start_time <- Sys.time()
    
    model <- tryCatch({
      if (method == "rf") {
        train(
          preProcess = c("center", "scale"),
          behavior.label ~ .,
          data = df.training.allB,
          method = method,
          trControl = train_control,
          tuneGrid = custom_grids[[method]],
          ntree = 1000
        )
      } else {
        train(
          preProcess = c("center", "scale"),
          behavior.label ~ .,
          data = df.training.allB,
          method = method,
          trControl = train_control,
          tuneGrid = custom_grids[[method]]
        )
      }
    }, error = function(e) {
      cat("Error training", label, ":", conditionMessage(e), "\n")
      return(NULL)
    })
    
    end_time <- Sys.time()
    duration <- round(difftime(end_time, start_time, units = "mins"), 2)
    cat("Training completed for", label, "in", duration, "minutes\n")
    training_times <- rbind(training_times, data.frame(Model = label, Minutes = duration))
    
    if (!is.null(model)) {
      saveRDS(model, model_path)
      model_results[[label]] <- model
    }
  } else {
    cat("Model already exists:", label, "— skipping training.\n")
    model_results[[label]] <- readRDS(model_path)
  }
}

# Save training durations
write.csv(training_times, file.path(CLASSIFIER_DIR, "model_training_times.csv"), row.names = FALSE)

# ---- Ensure All Models Are Loaded ----
for (i in seq_along(model_list)) {
  method <- model_list[i]
  label <- model_labels[i]
  if (is.null(model_results[[label]])) {
    model_path <- paste0(file.path(CLASSIFIER_DIR, "model_"), method, ".rds")
    if (file.exists(model_path)) {
      cat("Reloading model for analysis:", label, "\n")
      model_results[[label]] <- readRDS(model_path)
    } else {
      cat("Model missing for analysis:", label, "\n")
    }
  }
}


# ---- Analyze All Models ----
for (label in names(model_results)) {
  model <- model_results[[label]]
  pred <- predict(model, testing_data_x)
  prob <- predict(model, testing_data_x, type = "prob")
  cm <- confusionMatrix(pred, testing_data_y)
  
  cm_tab <- table(testing_data_y, pred)
  cm_prop <- cm_tab / rowSums(cm_tab)
  cm_df <- as.data.frame(cm_prop)
  colnames(cm_df) <- c("Actual", "Predicted", "Freq")
  
  p_cm <- ggplot(cm_df, aes(x = Actual, y = Predicted)) +
    geom_tile(aes(fill = Freq * 100), color = "black") +
    geom_text(aes(label = paste0(round(Freq * 100, 1), "%")), size = 5) +
    scale_fill_gradient(low = "white", high = "#1f77b4", limits = c(0, 100)) +
    labs(title = paste("Confusion Matrix:", label), x = "Actual", y = "Predicted") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  plots_list[[label]] <- p_cm
  
  class_levels <- levels(testing_data_y)
  metrics_df <- data.frame(
    Model = label,
    Class = class_levels,
    Sensitivity = cm$byClass[, "Sensitivity"],
    Specificity = cm$byClass[, "Specificity"],
    F1_Score = cm$byClass[, "F1"],
    MCC = NA,
    AUC = NA
  )
  
  for (class in class_levels) {
    binary_actual <- factor(ifelse(testing_data_y == class, "Positive", "Negative"), levels = c("Negative", "Positive"))
    roc_obj <- roc(binary_actual, prob[[class]])
    metrics_df[metrics_df$Class == class, "AUC"] <- auc(roc_obj)
    
    cm_bin <- table(binary_actual, prob[[class]] > 0.5)
    if (all(dim(cm_bin) == c(2, 2))) {
      tp <- cm_bin[2, 2]
      tn <- cm_bin[1, 1]
      fp <- cm_bin[1, 2]
      fn <- cm_bin[2, 1]
      
      numerator <- as.numeric(tp * tn - fp * fn)
      denominator <- sqrt(as.numeric(tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
      mcc <- ifelse(!is.na(denominator) && denominator > 0, numerator / denominator, 0)
      metrics_df[metrics_df$Class == class, "MCC"] <- mcc
    } else {
      metrics_df[metrics_df$Class == class, "MCC"] <- NA
    }
  }
  
  metrics_all[[label]] <- metrics_df
}

final_metrics <- do.call(rbind, metrics_all)
write.csv(final_metrics, file.path(CLASSIFIER_DIR, "final_model_metrics.csv"), row.names = FALSE)

# Reorder Model and Class factors for plotting
final_metrics$Model <- factor(
  final_metrics$Model,
  levels = c("Random Forest", "XGBoost", "k-NN", "MLP-ML")
)

final_metrics$Class <- factor(
  final_metrics$Class,
  levels = c("NB", "HS", "TR", "IM")
)

write.csv(final_metrics, file.path(CLASSIFIER_DIR, "final_model_metrics.csv"), row.names = FALSE)

f1_plot <- ggplot(final_metrics, aes(x = Model, y = F1_Score, fill = Class)) +
  geom_bar(stat = "identity", position = "dodge") +
  scale_fill_brewer(palette = "Purples") +
  theme_minimal() +
  labs(title = "F1 Score per Model and Class") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(file.path(CLASSIFIER_DIR, "F1_Score_Barplot.pdf"), plot = f1_plot)

pdf(file.path(CLASSIFIER_DIR, "Confusion_Matrices_All_Models.pdf"), width = 14, height = 10)
do.call("grid.arrange", c(plots_list, ncol = 2))
dev.off()

summary_df <- final_metrics %>%
  group_by(Model) %>%
  summarise(
    Avg_F1 = mean(F1_Score, na.rm = TRUE),
    Avg_AUC = mean(AUC, na.rm = TRUE),
    Avg_MCC = mean(MCC, na.rm = TRUE)
  )
write.csv(summary_df, file.path(CLASSIFIER_DIR, "model_summary_averages.csv"), row.names = FALSE)
print(summary_df)

# Stop parallel cluster
stopCluster(cl)


# ---- Extract and Save Best Hyperparameters ----
best_params <- lapply(model_results, function(model) model$bestTune)
best_params_df <- bind_rows(best_params, .id = "Model")

# Ensure consistent naming
best_params_df$Model <- factor(
  best_params_df$Model,
  levels = c("Random Forest", "XGBoost", "k-NN", "MLP-ML")
)

# Save to CSV
write.csv(best_params_df, file.path(CLASSIFIER_DIR, "best_hyperparameters.csv"), row.names = FALSE)

# Optional: print for quick view
print(best_params_df)

# =========================================================
# FEATURE IMPORTANCE
# =========================================================

importance_list <- list()

for (label in names(model_results)) {
  
  cat("Calculating importance for:", label, "\n")
  
  model <- model_results[[label]]
  
  imp <- tryCatch({
    
    varImp(model)
    
  }, error = function(e) {
    
    cat("No importance available for", label, "\n")
    return(NULL)
  })
  
  if (!is.null(imp)) {
    
    imp_df <- imp$importance
    imp_df$Feature <- rownames(imp_df)
    
    # Save
    write.csv(
      imp_df,
      paste0(
        file.path(CLASSIFIER_DIR, ""),
        gsub(" ", "_", label),
        "_feature_importance.csv"
      ),
      row.names = FALSE
    )
    
    importance_list[[label]] <- imp_df
  }
}
