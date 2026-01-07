
# Tujuan: Training 3 model (endo, epi, m), 10.000 resampling, average probs, evaluasi performa

library(readr)
library(MASS)      
library(pROC)
library(ggplot2)
library(ROCR)
library(rms)
library(foreach)
library(doParallel)


source("trainingandtesting.R")

# ==================== PARAMETER ====================
features <- "qNet"                  
units    <- ""                      
num_tests <- 10000                  
is_normalized <- FALSE              
results_folder <- "Ensemble_Results_qNet"
dir.create(results_folder, showWarnings = FALSE, recursive = TRUE)

# Path ke data 3 phenotype (ganti dengan path Anda yang sebenarnya)
paths <- list(
  endo = list(
    training = "path/to/training_endo.csv",
    testing  = "path/to/testing_endo.csv"
  ),
  epi = list(
    training = "path/to/training_epi.csv",
    testing  = "path/to/testing_epi.csv"
  ),
  m = list(
    training = "path/to/training_m.csv",
    testing  = "path/to/testing_m.csv"
  )
)

# Nama phenotype untuk folder dan labelling
phenotypes <- c("endo", "epi", "m")

# Setup parallel (opsional, bisa dimatikan jika tidak diperlukan)
numCores <- detectCores() - 1
cl <- makeCluster(numCores)
registerDoParallel(cl)


run_phenotype <- function(phenotype, train_path, test_path) {
  subfolder <- file.path(results_folder, phenotype)
  dir.create(subfolder, showWarnings = FALSE, recursive = TRUE)
  
  # Jalankan run_all dan ambil all_probability_scores
  probs_list <- run_all(
    results_folder = subfolder,
    filepath_training = train_path,
    filepath_testing  = test_path,
    features_vector = features,
    units_vector    = units,
    num_tests       = num_tests,
    is_normalized   = is_normalized
  )
  
  return(probs_list)  # list dengan 10000 data.frame (masing-masing 16 baris, 1 per drug)
}


cat("Starting training for 3 phenotypes...\n")
prob_lists <- foreach(ph = phenotypes, .packages = c("readr", "MASS")) %dopar% {
  run_phenotype(ph, paths[[ph]]$training, paths[[ph]]$testing)
}

names(prob_lists) <- phenotypes
stopCluster(cl)

cat("Training selesai. Mulai averaging probabilities...\n")

# ==================== AVERAGING PROBABILITIES ====================
all_avg <- list()

for (i in 1:num_tests) {
  df_endo <- prob_lists$endo[[i]]
  df_epi  <- prob_lists$epi[[i]]
  df_m    <- prob_lists$m[[i]]
  
  avg_df <- df_endo[, c("Iteration", "Sample_ID", "drug_name", "label")]
  
  avg_df$low         <- (df_endo$low         + df_epi$low         + df_m$low)         / 3
  avg_df$intermediate<- (df_endo$intermediate+ df_epi$intermediate+ df_m$intermediate)/ 3
  avg_df$high        <- (df_endo$high        + df_epi$high        + df_m$high)        / 3
  
  # Predicted label berdasarkan prob tertinggi (Eq. 8)
  avg_df$predicted_label <- apply(avg_df[, c("low", "intermediate", "high")], 1,
                                  function(p) c("low", "intermediate", "high")[which.max(p)])
  
  all_avg[[i]] <- avg_df
}

big_df <- do.call(rbind, all_avg)
big_df$CiPA <- factor(ifelse(big_df$label == 1, "low",
                             ifelse(big_df$label == 2, "intermediate", "high")),
                      levels = c("low", "intermediate", "high"))


big_df$low_prob        <- big_df$low
big_df$inter_prob      <- big_df$intermediate
big_df$high_prob       <- big_df$high
big_df$predicted_label_factor <- factor(big_df$predicted_label,
                                        levels = c("low", "intermediate", "high"))
big_df$classidx        <- as.numeric(big_df$label) - 1   # 0=low, 1=inter, 2=high
big_df$sample_idx      <- rep(1:num_tests, each = length(unique(big_df$drug_name)))

# Simpan probabilities rata-rata
avg_output <- file.path(results_folder, "averaged_testing_probabilities.csv")
write_csv(big_df, avg_output)
cat("Averaged probabilities disimpan di:", avg_output, "\n")


cat("Mulai evaluasi performa...\n")

# Konstanta
CL <- 10000  # sesuai num_tests
dataset <- "Ensemble_qNet"
metric  <- "qNet"

# Siapkan valdf
valdf <- big_df

# --- ROC1: Non-low vs Low ---
forROC1 <- valdf
forROC1$positive_prob <- rowSums(valdf[, c("inter_prob", "high_prob")])
forROC1$class <- as.numeric(forROC1$classidx > 0)

# --- ROC2: High vs Non-high ---
forROC2 <- valdf
forROC2$positive_prob <- forROC2$high_prob
forROC2$class <- as.numeric(forROC2$classidx == 2)

# Bangun matrix prediksi dan label per drug (untuk ROCR)
drugs <- unique(valdf$drug_name)
pred1_mat <- matrix(NA, nrow = CL, ncol = length(drugs))
pred2_mat <- matrix(NA, nrow = CL, ncol = length(drugs))
label1_mat <- matrix(NA, nrow = CL, ncol = length(drugs))
label2_mat <- matrix(NA, nrow = CL, ncol = length(drugs))

for (j in seq_along(drugs)) {
  drug <- drugs[j]
  sub <- valdf[valdf$drug_name == drug, ]
  pred1_mat[1:nrow(sub), j] <- sub$positive_prob[1:nrow(sub)]  # ROC1
  pred2_mat[1:nrow(sub), j] <- sub$high_prob[1:nrow(sub)]      # ROC2
  label1_mat[1:nrow(sub), j] <- sub$class[1:nrow(sub)]         # ROC1
  label2_mat[1:nrow(sub), j] <- as.numeric(sub$classidx == 2)[1:nrow(sub)]
}

pred1_mat <- t(pred1_mat[, colSums(is.na(pred1_mat)) == 0])
pred2_mat <- t(pred2_mat[, colSums(is.na(pred2_mat)) == 0])
label1_mat <- t(label1_mat[, colSums(is.na(label1_mat)) == 0])
label2_mat <- t(label2_mat[, colSums(is.na(label2_mat)) == 0])

# ROC objects
ROC1obj <- prediction(pred1_mat, label1_mat, label.ordering = c(0,1))
ROC2obj <- prediction(pred2_mat, label2_mat, label.ordering = c(0,1))

# AUC dengan CI
AUC1_vals <- unlist(performance(ROC1obj, "auc")@y.values)
AUC1_ci <- quantile(AUC1_vals, c(0.025, 0.5, 0.975))
AUC2_vals <- unlist(performance(ROC2obj, "auc")@y.values)
AUC2_ci <- quantile(AUC2_vals, c(0.025, 0.5, 0.975))

# Plot ROC (median curve)
df_roc1 <- roc_df_from_pred(ROC1obj, "Non-low vs Low")
df_roc2 <- roc_df_from_pred(ROC2obj, "High vs Non-high")
df_roc <- rbind(df_roc1, df_roc2)
df_diag <- data.frame(fpr = c(0,1), tpr = c(0,1))

p <- ggplot() +
  geom_line(data = df_roc, aes(fpr, tpr, color = curve), size = 1) +
  geom_line(data = df_diag, aes(fpr, tpr), linetype = "dashed", color = "black") +
  coord_equal() + theme_classic() +
  labs(title = "ROC Curves - Ensemble qNet",
       x = "False Positive Rate", y = "True Positive Rate")

roc_plot_file <- file.path(results_folder, "ROC_Ensemble_qNet.png")
ggsave(roc_plot_file, p, width = 7, height = 6, dpi = 300)
cat("ROC plot disimpan di:", roc_plot_file, "\n")

# Hitung metrik lain (Pairwise, Sens/Spec, LR+, LR-, Classification Error)
# ... (sama seperti bagian akhir performance_evaluation.R yang Anda lampirkan)
# Contoh singkat:
pairwise_correct <- tapply(valdf$predicted_label == valdf$CiPA, valdf$drug_name, mean)
pairwise_median <- median(pairwise_correct)
class_error <- mean(valdf$predicted_label != valdf$CiPA)

# Simpan semua hasil ke tabel
results_table <- data.frame(
  Metric = c("AUC Non-low vs Low", "AUC High vs Non-high", "Pairwise Correct Rate", "Classification Error"),
  Median = c(AUC1_ci[2], AUC2_ci[2], pairwise_median, class_error),
  Lower  = c(AUC1_ci[1], AUC2_ci[1], quantile(pairwise_correct, 0.025), NA),
  Upper  = c(AUC1_ci[3], AUC2_ci[3], quantile(pairwise_correct, 0.975), NA)
)

table_file <- file.path(results_folder, "Performance_Summary.csv")
write_csv(results_table, table_file)
cat("Tabel performa disimpan di:", table_file, "\n")
cat("Semua proses selesai!\n")