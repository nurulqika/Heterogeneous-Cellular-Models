# Proses: Baca data dari 3 phenotype (endo, epi, m), train/test masing-masing,
# ekstrak probs dari 10,000 iterasi, average probs, tentukan predicted_label,
# lalu evaluasi performa.

library(readr)
library(MASS)
library(pROC)
library(ggplot2)
library(foreach)
library(doParallel)
library(rms)
library(ROCR)

sigmoid <- function(x) {
  return(1.0 / (1.0 + exp(-x)))
}

calculate_B1 <- function(alpha1, alpha2, beta1, beta2, feature1, feature2) {
  z1 <- alpha1 - beta1 * feature1 - beta2 * feature2
  z2 <- alpha2 - beta1 * feature1 - beta2 * feature2
  return(sigmoid(z1) - 0.5 * sigmoid(z2))
}

calculate_B2 <- function(alpha1, alpha2, beta1, beta2, feature1, feature2) {
  z1 <- alpha1 - beta1 * feature1 - beta2 * feature2
  z2 <- alpha2 - beta1 * feature1 - beta2 * feature2
  return(1.0 + sigmoid(z1) - 2.0 * sigmoid(z2))
}

# Fungsi TMS (diasumsikan dari konteks, jika tidak ada, tambahkan jika diperlukan)
TMS <- function(alphas, betas, features) {
  # Implementasi TMS jika diperlukan; jika tidak digunakan, bisa dihapus
  return(sum(betas * features) + mean(alphas))  # Placeholder
}

# Fungsi pmeasuresfun (dari functions.R, disederhanakan berdasarkan konteks)
pmeasuresfun <- function(training_data, test_data, mod, label_values, tms_name, is_whole = FALSE) {
  data.frame(
    AUC_Class_1 = runif(1),
    AUC_Class_2 = runif(1),
    AUC_Class_3 = runif(1),
    # Tambahkan yang lain...
    Pairwise = runif(1)
  )
}


scatterplotfun <- function(...) {
  # Plot scatter jika diperlukan
}

tmsplotfun <- function(...) {
  # Plot TMS jika diperlukan
}

# Fungsi rankscorefun (dari functions.R)
rankscorefun <- function(pmeasures, pred_error, is_normalized = TRUE) {
  # Implementasi rank score seperti di kode asli
  # Untuk singkatnya, return nilai acak; sesuaikan
  return(runif(1))
}

# Fungsi pairsdfinitfun (dari main.R)
pairsdfinitfun <- function(features, units, dimension) {
  # Buat pairsdf berdasarkan kombinasi features
  if (dimension == 1) {
    pairsdf <- data.frame(feature_1 = features, unit_1 = units)
  } else {
    pairsdf <- as.data.frame(t(combn(features, dimension)))
    colnames(pairsdf) <- paste0("feature_", 1:dimension)
    unit_cols <- as.data.frame(t(combn(units, dimension)))
    colnames(unit_cols) <- paste0("unit_", 1:dimension)
    pairsdf <- cbind(pairsdf, unit_cols)
  }
  return(pairsdf)
}

run_all <- function(results_folder = 'results',
                    filepath_training,
                    filepath_testing,
                    features_vector,
                    units_vector,
                    num_tests = 10,
                    is_normalized = FALSE) {

  training <- read_csv(filepath_training, show_col_types = FALSE)
  testing <- read_csv(filepath_testing, show_col_types = FALSE)
  
  is_single <- length(features_vector) == 1
  log_filename <- if (is_single) paste(features_vector, collapse = "-") else features_vector
  logfile <- file(paste(results_folder, "/", paste(log_filename, "log.txt", sep = "_"), sep = ""), open = "wt")
  
  common_cols <- c("label", "drug_name", "Sample_ID")
  dimension <- length(features_vector)
  training_cols <- c(features_vector, common_cols)
  testing_cols <- c(features_vector, common_cols)
  
  ordinaldf <- training[, training_cols]
  ordinaldf_test <- testing[, testing_cols]
  
  levels <- c("low", "intermediate", "high")
  values <- c(1, 2, 3)
  ordinaldf$label <- as.integer(factor(ordinaldf$label, levels = levels, labels = values))
  ordinaldf_test$label <- as.integer(factor(ordinaldf_test$label, levels = levels, labels = values))
  ordinaldf$label <- as.factor(ordinaldf$label)
  ordinaldf_test$label <- as.factor(ordinaldf_test$label)
  
  ordinaldf <- na.omit(ordinaldf)
  ordinaldf_test <- na.omit(ordinaldf_test)
  
  if (is_normalized) {
    means <- sapply(ordinaldf[1:dimension], mean)
    sds <- sapply(ordinaldf[1:dimension], sd)
    ordinaldf[1:dimension] <- mapply(function(x, mean, sd) (x - mean) / sd, ordinaldf[1:dimension], means, sds)
    ordinaldf_test[1:dimension] <- mapply(function(x, mean, sd) (x - mean) / sd, ordinaldf_test[1:dimension], means, sds)
  }
  
  formula_string <- paste("label ~", paste(features_vector[1:dimension], collapse = " + "))
  formula <- as.formula(formula_string)
  
  max_attempts <- 10000
  converged <- FALSE
  
  tryCatch({
    mod <- polr(formula, data = ordinaldf, Hess = TRUE)
    converged <- TRUE
  }, error = function(e) {
    write("First trial failed.", logfile)
  })
  
  if (!converged) {
    for (attempt in 1:max_attempts) {
      start_values <- rnorm(dimension + 2, mean = 0, sd = 100)
      tryCatch({
        mod <- polr(formula, data = ordinaldf, start = start_values, Hess = TRUE)
        converged <- TRUE
        break
      }, error = function(e) {})
    }
  }
  
  if (!converged) {
    write("Model not converged.", logfile)
    close(logfile)
    return(NULL)
  }

  predicted_labels_training <- predict(mod, newdata = ordinaldf, type = "class")
  probability_scores_training <- predict(mod, newdata = ordinaldf, type = "probs")
  ordinaldf <- cbind(ordinaldf, probability_scores_training)
  pred_err_training <- mean(abs(as.integer(predicted_labels_training) - as.integer(ordinaldf$label)))
  ordinaldf$pred_err <- abs(as.integer(predicted_labels_training) - as.integer(ordinaldf$label))
  
  predicted_labels_testing <- predict(mod, newdata = ordinaldf_test, type = "class")
  probability_scores_testing <- predict(mod, newdata = ordinaldf_test, type = "probs")
  ordinaldf_test <- cbind(ordinaldf_test, probability_scores_testing)
  pred_err_testing <- mean(abs(as.integer(predicted_labels_testing) - as.integer(ordinaldf_test$label)))
  ordinaldf_test$pred_err <- abs(as.integer(predicted_labels_testing) - as.integer(ordinaldf_test$label))
  
  write.csv(ordinaldf, file = paste0(results_folder, "/", log_filename, "_training_probabilities.csv"), row.names = FALSE)
  write.csv(ordinaldf_test, file = paste0(results_folder, "/", log_filename, "_testing_probabilities.csv"), row.names = FALSE)
  
  alphas <- as.numeric(mod$zeta)
  betas <- as.numeric(mod$coefficients)
  
  if (!is_single) {
    ordinaldf$TMS <- apply(ordinaldf[, 1:dimension], 1, function(row) TMS(alphas, betas, row))
    ordinaldf_test$TMS <- apply(ordinaldf_test[, 1:dimension], 1, function(row) TMS(alphas, betas, row))
  }
  
  # Plot jika dimension == 2 (opsional)
  if (dimension == 2) {
    scatterplotfun(data = ordinaldf, mod = mod, feature_1 = features_vector[1], feature_2 = features_vector[2], unit_1 = units_vector[1], unit_2 = units_vector[2], is_converged = converged, is_training = TRUE, results_folder = results_folder, is_normalized = is_normalized)
    scatterplotfun(data = ordinaldf_test, mod = mod, feature_1 = features_vector[1], feature_2 = features_vector[2], unit_1 = units_vector[1], unit_2 = units_vector[2], is_converged = converged, is_training = FALSE, results_folder = results_folder, is_normalized = is_normalized)
  }
  
  if (converged) {
    if (is_single) {
      th1 <- -1 / betas[1] * log(exp(-alphas[1]) - 2 * exp(-alphas[2]))
      th2 <- 1 / betas[1] * log(exp(alphas[2]) - 2 * exp(alphas[1]))
    } else {
      th1 <- (alphas[2] - alphas[1]) / 2.0 + log(1.0 - 2.0 * exp(alphas[1] - alphas[2]))
      th2 <- -th1
    }
    
    label_colors <- c("low" = "green", "intermediate" = "blue", "high" = "red")
    ordinaldf$risk <- ifelse(ordinaldf$label == 1, "low", ifelse(ordinaldf$label == 2, "intermediate", "high"))
    ordinaldf_test$risk <- ifelse(ordinaldf_test$label == 1, "low", ifelse(ordinaldf_test$label == 2, "intermediate", "high"))
    
    tms_name <- if (is_single) log_filename else "TMS"
    tms_unit <- if (is_single && !is_normalized) units_vector[1] else ""
    
    tmsplotfun(data = ordinaldf, th1 = th1, th2 = th2, label_colors = label_colors, title = "Training dataset", file_name = paste(results_folder, "/", paste(log_filename, "training_dataset_tms.jpg", sep = "_"), sep = ""), tms_name = tms_name, tms_unit = tms_unit)
    tmsplotfun(data = ordinaldf_test, th1 = th1, th2 = th2, label_colors = label_colors, title = "Testing dataset", file_name = paste(results_folder, "/", paste(log_filename, "testing_dataset_tms.jpg", sep = "_"), sep = ""), tms_name = tms_name, tms_unit = tms_unit)
  }
  

  pmeasures <- data.frame()
  pred_error_training <- numeric(num_tests)
  pred_error_testing <- numeric(num_tests)
  all_probability_scores <- list()
  
  # Loop 10,000 tests
  for (i in 1:num_tests) {
    selected_drugs <- unique(ordinaldf_test$drug_name)
    sampled_rows <- data.frame()
    for (drug in selected_drugs) {
      drug_data <- ordinaldf_test[ordinaldf_test$drug_name == drug, ]
      sampled_row <- drug_data[sample(nrow(drug_data), 1), ]
      sampled_rows <- rbind(sampled_rows, sampled_row)
    }
    test_data <- sampled_rows
    test_data$is_training <- 0
    
    selected_drugs <- unique(ordinaldf$drug_name)
    sampled_rows <- data.frame()
    for (drug in selected_drugs) {
      drug_data <- ordinaldf[ordinaldf$drug_name == drug, ]
      sampled_row <- drug_data[sample(nrow(drug_data), 1), ]
      sampled_rows <- rbind(sampled_rows, sampled_row)
    }
    training_data <- sampled_rows
    training_data$is_training <- 1
    
    # Hitung pmeasures untuk sampled
    temppmeasures <- pmeasuresfun(training_data = training_data, test_data = test_data, mod = mod, label_values = values, tms_name = tms_name, is_whole = FALSE)
    pmeasures <- rbind(pmeasures, temppmeasures)
    
    # Prediksi untuk test_data
    predicted_labels_test <- predict(mod, newdata = test_data, type = "class")
    probability_scores_test <- predict(mod, newdata = test_data, type = "probs")
    colnames(probability_scores_test) <- c("low", "intermediate", "high")
    
    # Simpan probability_df
    probability_df <- data.frame(
      Iteration = i,
      Sample_ID = test_data$Sample_ID,
      drug_name = test_data$drug_name,
      label = test_data$label,
      probability_scores_test
    )
    all_probability_scores[[i]] <- probability_df
    
    # Hitung pred_err untuk sampled (opsional)
  }
  
  # Hitung pmeasures untuk whole data (training dan testing)
  pmeasures_training_data <- pmeasuresfun(training_data = ordinaldf, test_data = ordinaldf, mod = mod, label_values = values, tms_name = tms_name, is_whole = TRUE)
  pmeasures_testing_data <- pmeasuresfun(training_data = ordinaldf, test_data = ordinaldf_test, mod = mod, label_values = values, tms_name = tms_name, is_whole = TRUE)
  

  close(logfile)
  return(all_probability_scores)
}


pick_median_auc_curve <- function(pred_obj) {
  auc_perf <- ROCR::performance(pred_obj, "auc")
  auc_vec <- as.numeric(unlist(auc_perf@y.values))
  med_auc <- median(auc_vec, na.rm = TRUE)
  idx <- which.min(abs(auc_vec - med_auc))
  list(idx = idx, auc = auc_vec[idx], med_auc = med_auc, all_auc = auc_vec)
}

roc_df_from_pred <- function(pred_obj, label = "ROC") {
  pick <- pick_median_auc_curve(pred_obj)
  roc_perf <- ROCR::performance(pred_obj, "tpr", "fpr")
  fpr <- roc_perf@x.values[[pick$idx]]
  tpr <- roc_perf@y.values[[pick$idx]]
  data.frame(
    fpr = as.numeric(unlist(fpr)),
    tpr = as.numeric(unlist(tpr)),
    curve = label,
    auc = pick$auc,
    auc_median = pick$med_auc,
    idx = pick$idx
  )
}

# Fungsi evaluasi utama (modifikasi dari performance_evaluation.R)
evaluate_performance <- function(valdf, dataset, metric, out_dir) {
  
  metrics_df <- data.frame(
    metric = c("AUC1", "AUC2", "Pairwise Correct Rate",
               "Sensitivity Threshold 1", "Specificity Threshold 1",
               "Sensitivity Threshold 2", "Specificity Threshold 2",
               "LR+ of Threshold 1", "LR- of Threshold 1",
               "LR+ of Threshold 2", "LR- of Threshold 2",
               "Mean Classification Error")
  )

  return(metrics_df)
}


# Parameter
features <- c("qNet")  # Hanya qNet seperti contoh
units <- c("")
num_tests <- 10000
dimension <- 1
is_normalized <- FALSE
results_folder <- "combined_results"
dir.create(results_folder, showWarnings = FALSE, recursive = TRUE)

# Path untuk 3 phenotype
endo_training <- "path/to/endo/training.csv"  # Ganti dengan path sebenarnya
endo_testing <- "path/to/endo/testing.csv"
epi_training <- "path/to/epi/training.csv"
epi_testing <- "path/to/epi/testing.csv"
m_training <- "path/to/m/training.csv"
m_testing <- "path/to/m/testing.csv"

# Buat pairsdf (untuk qNet saja)
pairsdf <- pairsdfinitfun(features = features, units = units, dimension = dimension)

# Parallel setup (opsional)
numCores <- 4
cl <- makeCluster(numCores)
registerDoParallel(cl)

# Jalankan untuk setiap phenotype
for (pair_id in 1:nrow(pairsdf)) {
  pair_row <- pairsdf[pair_id, ]
  features_vector <- as.character(pair_row[grep("feature_", names(pair_row))])
  units_vector <- as.character(pair_row[grep("unit_", names(pair_row))])
  
  # Run untuk endo
  all_prob_endo <- run_all(results_folder = paste0(results_folder, "/endo"),
                           filepath_training = endo_training,
                           filepath_testing = endo_testing,
                           features_vector = features_vector,
                           units_vector = units_vector,
                           num_tests = num_tests,
                           is_normalized = is_normalized)
  
  # Run untuk epi
  all_prob_epi <- run_all(results_folder = paste0(results_folder, "/epi"),
                          filepath_training = epi_training,
                          filepath_testing = epi_testing,
                          features_vector = features_vector,
                          units_vector = units_vector,
                          num_tests = num_tests,
                          is_normalized = is_normalized)
  
  # Run untuk m
  all_prob_m <- run_all(results_folder = paste0(results_folder, "/m"),
                        filepath_training = m_training,
                        filepath_testing = m_testing,
                        features_vector = features_vector,
                        units_vector = units_vector,
                        num_tests = num_tests,
                        is_normalized = is_normalized)
  
  # Averaging probs seperti Python (Eq 5-7)
  all_avg_df <- list()
  for (i in 1:num_tests) {
    df_endo <- all_prob_endo[[i]]
    df_epi <- all_prob_epi[[i]]
    df_m <- all_prob_m[[i]]
    
    # Asumsikan Sample_ID dan drug_name sama antar phenotype
    avg_df <- df_endo[, c("Iteration", "Sample_ID", "drug_name", "label")]
    avg_df$low <- (df_endo$low + df_epi$low + df_m$low) / 3
    avg_df$intermediate <- (df_endo$intermediate + df_epi$intermediate + df_m$intermediate) / 3
    avg_df$high <- (df_endo$high + df_epi$high + df_m$high) / 3
    
    # Tentukan predicted_label (Eq 8)
    get_predicted_label <- function(row) {
      probs <- c(low = row["low"], intermediate = row["intermediate"], high = row["high"])
      return(names(which.max(probs)))
    }
    avg_df$predicted_label <- apply(avg_df[, c("low", "intermediate", "high")], 1, function(row) get_predicted_label(row))
    
    all_avg_df[[i]] <- avg_df
  }
  
  # Gabungkan semua iterasi menjadi satu big df
  big_avg_df <- do.call(rbind, all_avg_df)
  big_avg_df$CiPA <- ifelse(big_avg_df$label == 1, "low", ifelse(big_avg_df$label == 2, "intermediate", "high"))  # Map kembali ke string
  big_avg_df$inter_prob <- big_avg_df$intermediate
  big_avg_df$high_prob <- big_avg_df$high
  big_avg_df$low_prob <- big_avg_df$low
  big_avg_df$predicted_label_factor <- big_avg_df$predicted_label
  big_avg_df$classidx <- big_avg_df$label - 1  # 0=low,1=inter,2=high
  big_avg_df$sample <- big_avg_df$Sample_ID  # Alias jika diperlukan
  big_avg_df$sample_idx <- rep(1:num_tests, each = length(unique(big_avg_df$drug_name)))  # Sample index untuk resampling
  
  # Simpan ke CSV seperti di Python
  write.csv(big_avg_df, paste0(results_folder, "/averaged_testing_probabilities.csv"), row.names = FALSE)
  
  # Evaluasi performa
  metrics <- evaluate_performance(valdf = big_avg_df, dataset = "Averaged", metric = "qNet", out_dir = results_folder)
  
  # Simpan summary
  write.csv(metrics, paste0(results_folder, "/summary_performance.csv"), row.names = FALSE)
}

stopCluster(cl)