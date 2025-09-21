# ==========================================
# DISCRETE-TIME SURVIVAL (INFANT MORTALITY)
# NUHDSS-style data (child death event
# ==========================================
rm(list = ls())

# ---- Libraries ----
suppressPackageStartupMessages({
  library(lubridate)
  library(readr)
  library(rpart)
  library(rpart.plot)
  library(tidyr)
  library(pec)
  library(survival)
  library(discSurv)
  library(ranger)
  library(pROC)
  library(ggplot2)
  library(dplyr)
  library(gridExtra)
  library(RColorBrewer)
  library(viridis)
  library(knitr)
  library(kableExtra)
  library(grid)
  library(tibble)
  library(randomForestSRC)
})

set.seed(123)

# ==========================================
# 1) Load & prepare infant data
# ==========================================
load("C:/Users/sipho/Downloads/survdat.rdata")
all5y <- dat

cat("Original data dimensions:", paste(dim(all5y), collapse=" x "), "\n")
cat("Event rate (death):", mean(all5y$eventDeath == "1", na.rm = TRUE), "\n")

# Period grouping like before
all5y$Period <- cut(
  all5y$period,
  breaks = c(-Inf, 2006, 2011, Inf),
  labels = c("P2002-2006", "P2007-2011", "P2012-2018")
)

# Harmonize names (as in your previous script)
colnames(all5y)[colnames(all5y) == "bcg"]     <- "BCG_vaccination"
colnames(all5y)[colnames(all5y) == "igaMom"]  <- "mom_engagement_inco"
colnames(all5y)[colnames(all5y) == "educMom"] <- "mom_education"

# ---- Preprocess (factors, imputations) ----
preprocess_data <- function(df) {
  # Binary event 0/1
  df$eventDeath <- ifelse(df$eventDeath == "1", 1, 0)
  
  # Factors expected in formula
  facs <- c("slumarea","genderChild","momMaritalstatus","Period",
            "mom_education","multiplebirth","mom_engagement_inco","BCG_vaccination")
  for(v in facs){
    if (v %in% names(df)) df[[v]] <- factor(df[[v]])
  }
  
  # Helpful imputations, keep it light
  for(v in c("hhsize","agefirstBirth","ageHH")){
    if(v %in% names(df)){
      df[[v]] <- suppressWarnings(as.numeric(df[[v]]))
      med <- median(df[[v]], na.rm = TRUE)
      df[[v]][is.na(df[[v]])] <- med
    }
  }
  
  # Mild cleaning of specific vars (optional safety)
  if ("BCG_vaccination" %in% names(df)) {
    x <- as.character(df$BCG_vaccination)
    x[x %in% c("Dont know", NA)] <- "No"
    df$BCG_vaccination <- factor(x, levels = c("No","Yes"))
  }
  if ("mom_engagement_inco" %in% names(df)) {
    x <- as.character(df$mom_engagement_inco)
    x[x %in% c("Dont know", NA)] <- "Yes"
    df$mom_engagement_inco <- factor(x, levels = c("No","Yes"))
  }
  if ("mom_education" %in% names(df)) {
    x <- as.character(df$mom_education)
    x[is.na(x)] <- "At least secondary"
    df$mom_education <- factor(x, levels = c("Primary","At least secondary"))
  }
  df
}
all5y <- preprocess_data(all5y)

# View the unique values in mom_education
table(all5y$mom_education, useNA = "ifany")

# Step 1: Convert to character (if it's a factor)
all5y$mom_education <- as.character(all5y$mom_education)

# Step 2: Replace "Missing" or NA with "At least secondary"
all5y$mom_education[is.na(all5y$mom_education) | all5y$mom_education == "Missing"] <- "At least secondary"

# Step 3: Convert back to factor if needed
all5y$mom_education <- factor(all5y$mom_education)

# Step 4: Double check
table(all5y$mom_education, useNA = "ifany")


tab<-table(all5y$mom_education, all5y$eventDeath)
# Row percentages
row_perc <- prop.table(tab, margin = 1) * 100

# Display nicely
round(row_perc, 2)
# Step 1: Convert to character if it's a factor
all5y$multiplebirth <- as.character(all5y$multiplebirth)

# Step 2: Replace "Missing" or NA with "Multiple"
all5y$multiplebirth[is.na(all5y$multiplebirth) | all5y$multiplebirth == "Missing"] <- "Multiple"

# Step 3: Convert back to factor (if needed by model)
all5y$multiplebirth <- factor(all5y$multiplebirth)

# Step 4: Verify the result
table(all5y$multiplebirth, useNA = "ifany")





table(all5y$multiplebirth,all5y$eventDeath)
# ==========================================
# 2) Discretize time & life table
# ==========================================
# Use 6-month intervals (changed from 12 to 6)
interval_width <- 6
if (!"Time" %in% names(all5y)) stop("Expected a 'Time' variable (months) in all5y.")
all5y$Time <- suppressWarnings(as.numeric(all5y$Time))
all5y$Time[is.na(all5y$Time) | all5y$Time <= 0] <- 1

# Cap to 16 intervals (≈ up to 8 years), adjust if you prefer
all5y$team <- pmin(ceiling(all5y$Time / interval_width), 16)
# event indicator for short data
all5y$cens <- all5y$eventDeath

# Life table & simple hazard plot
LFTB <- lifeTable(dataShort = all5y, timeColumn = "team", eventColumn = "cens")

hazard_data <- data.frame(
  Time = 1:min(16, nrow(LFTB$Output)),
  Hazard = LFTB$Output$hazard[1:min(16, nrow(LFTB$Output))]
)

p_hazard <- ggplot(hazard_data, aes(x = Time, y = Hazard)) +
  geom_line(linewidth = 2, color = "#2E8B57", alpha = 0.8) +  # Fixed: linewidth
  geom_point(size = 3, color = "#1C5F3F", alpha = 0.9) +
  geom_area(alpha = 0.3, fill = "#90EE90") +
  scale_x_continuous(breaks = seq(0, 16, 2)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(title = "Marginal Hazard over Time", 
       x = "6-month interval", 
       y = "Hazard",
       subtitle = "Discrete-time survival analysis")
print(p_hazard)




# ==========================================
# 3) K-fold CV for Survival Tree (classification on discrete event)
# ==========================================
message("=== PERFORMING CROSS-VALIDATION FOR SURVIVAL TREE (Infant Data) ===")

perform_tree_cv <- function(data, k_folds=5, seed=123){
  set.seed(seed)
  n <- nrow(data)
  folds <- sample(cut(seq_len(n), breaks = k_folds, labels = FALSE))
  
  out <- list(cindex=numeric(k_folds), auc=numeric(k_folds),
              brier=numeric(k_folds), accuracy=numeric(k_folds))
  
  for (fold in 1:k_folds){
    message(sprintf("Fold %d/%d", fold, k_folds))
    te_idx <- which(folds == fold)
    tr <- data[-te_idx, ]; te <- data[te_idx, ]
    
    trLong <- dataLong(tr, timeColumn="team", eventColumn="cens") |> as.data.frame()
    teLong <- dataLong(te, timeColumn="team", eventColumn="cens") |> as.data.frame()
    
    # modest grid
    cp_grid <- c(0.001, 0.01)
    minsplit_grid <- c(10, 30)
    minbucket_grid <- c(5, 15)
    
    best_c <- -Inf; best <- NULL
    
    for (cp in cp_grid) for (ms in minsplit_grid) for (mb in minbucket_grid){
      tree <- rpart(
        y ~ timeInt + momMaritalstatus + slumarea + genderChild + Period +
          mom_education + multiplebirth + mom_engagement_inco + BCG_vaccination + hhsize,
        data = trLong, method = "class",
        parms = list(split = "gini"),
        control = rpart.control(minsplit = ms, minbucket = mb, cp = cp)
      )
      
      # 10% val from training short data, predict in short scale
      vidx <- sample(nrow(tr), max(10, round(0.1*nrow(tr))))
      val <- tr[vidx, ]; val$timeInt <- val$team
      
      ok <- try({
        phat <- predict(tree, newdata = val, type = "prob")[, "1"]
        cix <- discSurv::cIndex(phat, val$timeInt, val$cens, tr$team, tr$cens)
        if (is.finite(cix) && cix > best_c){ best_c <- cix; best <- tree }
      }, silent = TRUE)
    }
    
    if (!is.null(best)){
      te$timeInt <- te$team
      phat <- predict(best, newdata = te, type = "prob")[,"1"]
      
      out$cindex[fold]   <- discSurv::cIndex(phat, te$timeInt, te$cens, tr$team, tr$cens)
      out$auc[fold]      <- if (length(unique(te$cens))>1) auc(roc(te$cens, phat, quiet=TRUE)) else NA
      out$brier[fold]    <- mean((phat - as.numeric(te$cens))^2)
      out$accuracy[fold] <- mean(ifelse(phat>0.5,1,0) == te$cens)
    } else {
      out$cindex[fold] <- out$auc[fold] <- out$brier[fold] <- out$accuracy[fold] <- NA
    }
  }
  out
}

cv_tree <- perform_tree_cv(all5y, k_folds = 5)
message(sprintf("CV C-Index: mean=%.4f sd=%.4f",
                mean(cv_tree$cindex, na.rm=TRUE), sd(cv_tree$cindex, na.rm=TRUE)))
message(sprintf("CV AUC:     mean=%.4f sd=%.4f",
                mean(cv_tree$auc, na.rm=TRUE), sd(cv_tree$auc, na.rm=TRUE)))
message(sprintf("CV Brier:   mean=%.4f sd=%.4f",
                mean(cv_tree$brier, na.rm=TRUE), sd(cv_tree$brier, na.rm=TRUE)))
message(sprintf("CV Acc:     mean=%.4f sd=%.4f",
                mean(cv_tree$accuracy, na.rm=TRUE), sd(cv_tree$accuracy, na.rm=TRUE)))

# ==========================================
# 4) Train/Test split & long format
# ==========================================
set.seed(123)
Ntrain <- min( round(0.8*nrow(all5y)), nrow(all5y)-10 )
tr_idx <- sample(nrow(all5y), Ntrain)
HT  <- all5y[tr_idx, ]
HTE <- all5y[-tr_idx, ]

TrainLong <- dataLong(HT,  timeColumn="team", eventColumn="cens") |> as.data.frame()
TestLong  <- dataLong(HTE, timeColumn="team", eventColumn="cens") |> as.data.frame()

# ==========================================
# 5) Additional data cleaning for missing values
# ==========================================
clean_missing <- function(df) {
  # Handle categorical variables
  factor_cols <- sapply(df, is.factor)
  for (col in names(df)[factor_cols]) {
    if (any(is.na(df[[col]]))) {
      levels(df[[col]]) <- c(levels(df[[col]]), "Missing")
      df[[col]][is.na(df[[col]])] <- "Missing"
    }
  }
  # Handle numeric variables
  numeric_cols <- sapply(df, is.numeric)
  for (col in names(df)[numeric_cols]) {
    if (any(is.na(df[[col]]))) {
      df[[col]][is.na(df[[col]])] <- median(df[[col]], na.rm = TRUE)
    }
  }
  df
}
TrainLong_clean <- clean_missing(TrainLong)
TestLong_clean  <- clean_missing(TestLong)
HTE_clean       <- clean_missing(HTE)
HTE_clean$timeInt <- HTE_clean$team

# ==========================================
# 6) Models & comparison
# ==========================================

model_names <- c("Discrete_Logistic", "Complementary_LogLog",
                 "Survival_Tree_Gini", "Survival_Forest_Hellinger")

brier_score <- function(p, y) mean((p - as.numeric(y))^2)

# Common model formula
form <- y ~ timeInt + momMaritalstatus + slumarea + BCG_vaccination + genderChild +
  Period + mom_education + multiplebirth + mom_engagement_inco + hhsize

message("=== RUNNING MODEL COMPARISON (Infant Mortality) ===")

# Result containers
cindex_results <- setNames(rep(NA_real_, length(model_names)), model_names)
auc_results    <- setNames(rep(NA_real_, length(model_names)), model_names)
brier_results  <- setNames(rep(NA_real_, length(model_names)), model_names)
predictions_list <- list()

m1 <- m2 <- m3 <- m4 <- NULL


# ===============================
# Logistic & cloglog models with clean summary tables
# ===============================

# Treat timeInt as factor for discrete-time GLMs
TrainLong_clean$timeInt <- as.factor(TrainLong_clean$timeInt)
HTE_clean$timeInt <- as.factor(HTE_clean$timeInt)

# --- Helper function: Significance codes in p-values ---
format_pvalues <- function(p) {
  paste0(
    formatC(p, format = "e", digits = 3),
    ifelse(p < 0.001, "***",
           ifelse(p < 0.01,  "**",
                  ifelse(p < 0.05,  "*",
                         ifelse(p < 0.1,   ".", ""))))
  )
}

# -----------------------------
# 1. DISCRETE LOGISTIC MODEL
# -----------------------------
cat("=== [1/2] Logistic Model ===\n")
m1 <- glm(formula = form, data = TrainLong_clean, family = binomial("logit"))
summ1 <- summary(m1)
hr1 <- exp(coef(m1))
ci1 <- exp(confint.default(m1))  # Wald CI

pvals_fmt1 <- format_pvalues(summ1$coefficients[, 4])

summary_table1 <- data.frame(
  Variable    = rownames(summ1$coefficients),
  Coefficient = round(coef(m1), 4),
  Std_Error   = round(summ1$coefficients[, 2], 4),
  z_value     = round(summ1$coefficients[, 3], 3),
  p_value     = pvals_fmt1,
  HR          = round(hr1, 4),
  CI_lower    = round(ci1[, 1], 4),
  CI_upper    = round(ci1[, 2], 4),
  row.names   = NULL  # remove rownames
)


# --- Logistic baseline hazards ---
coef_m1 <- coef(m1)
intercept1 <- coef_m1[1]
time_coefs1 <- coef_m1[grep("^timeInt", names(coef_m1))]

logit_hazards <- data.frame(
  time = 1,
  hazard = exp(intercept1) / (1 + exp(intercept1))
)

for (j in 2:10) {
  coef_j <- ifelse(paste0("timeInt", j) %in% names(time_coefs1),
                   time_coefs1[paste0("timeInt", j)], 0)
  eta <- intercept1 + coef_j
  haz_j <- exp(eta) / (1 + exp(eta))   # logistic CDF
  logit_hazards <- rbind(logit_hazards, data.frame(time = j, hazard = haz_j))
}

# --- Plot Logistic baseline hazard ---
ggplot(logit_hazards, aes(x = time, y = hazard)) +
  geom_line(color = "#1F78B4", size = 1.2) +
  geom_point(color = "#1F78B4", size = 2) +
  labs(title = "Baseline Hazard (Logistic Model)",
       x = "Time Interval",
       y = "Baseline Hazard") +
  theme_minimal()


# --- Logistic ---
summary_table1_clean <- subset(summary_table1,
                               !Variable %in% c("(Intercept)") & !grepl("^timeInt", Variable))

print(summary_table1_clean)

# Predictions and Evaluation
phat1 <- predict(m1, newdata = HTE_clean, type = "response") |> as.numeric()
predictions_list[["Discrete_Logistic"]] <- phat1

cindex_results["Discrete_Logistic"] <- discSurv::cIndex(
  phat1,
  as.numeric(as.character(HTE_clean$timeInt)),
  HTE_clean$cens,
  HT$team,
  HT$cens
)

auc_results["Discrete_Logistic"] <- if(length(unique(HTE_clean$cens)) > 1)
  pROC::auc(pROC::roc(HTE_clean$cens, phat1, quiet = TRUE)) else NA

brier_results["Discrete_Logistic"] <- brier_score(phat1, HTE_clean$cens)

cat(sprintf("C-index: %.4f, AUC: %.4f, Brier: %.5f\n",
            cindex_results["Discrete_Logistic"],
            auc_results["Discrete_Logistic"],
            brier_results["Discrete_Logistic"]))


# -----------------------------
# 2. COMPLEMENTARY LOG-LOG MODEL
# -----------------------------
cat("=== [2/2] Complementary Log-Log Model ===\n")
m2 <- glm(formula = form, data = TrainLong_clean, family = binomial("cloglog"))
summ2 <- summary(m2)
hr2 <- exp(coef(m2))
ci2 <- exp(confint.default(m2))  # Wald CI

pvals_fmt2 <- format_pvalues(summ2$coefficients[, 4])

summary_table2 <- data.frame(
  Variable    = rownames(summ2$coefficients),
  Coefficient = round(coef(m2), 4),
  Std_Error   = round(summ2$coefficients[, 2], 4),
  z_value     = round(summ2$coefficients[, 3], 3),
  p_value     = pvals_fmt2,
  HR          = round(hr2, 4),
  CI_lower    = round(ci2[, 1], 4),
  CI_upper    = round(ci2[, 2], 4),
  row.names   = NULL
)

# --- Complementary log-log baseline hazards ---
coef_m2 <- coef(m2)
intercept2 <- coef_m2[1]
time_coefs2 <- coef_m2[grep("^timeInt", names(coef_m2))]

cloglog_hazards <- data.frame(
  time = 1,
  hazard = 1 - exp(-exp(intercept2))   # cloglog CDF
)

for (j in 2:10) {
  coef_j <- ifelse(paste0("timeInt", j) %in% names(time_coefs2),
                   time_coefs2[paste0("timeInt", j)], 0)
  eta <- intercept2 + coef_j
  haz_j <- 1 - exp(-exp(eta))   # cloglog CDF
  cloglog_hazards <- rbind(cloglog_hazards, data.frame(time = j, hazard = haz_j))
}

# --- Plot Cloglog baseline hazard ---
ggplot(cloglog_hazards, aes(x = time, y = hazard)) +
  geom_line(color = "red", size = 1.2) +
  geom_point(color = "red", size = 2) +
  labs(title = "Baseline Hazard (Complementary Log-Log Model)",
       x = "Time Interval",
       y = "Baseline Hazard") +
  theme_minimal()


# --- Complementary log-log ---
summary_table2_clean <- subset(summary_table2,
                               !Variable %in% c("(Intercept)") & !grepl("^timeInt", Variable))

print(summary_table2_clean)


# Predictions and Evaluation
phat2 <- predict(m2, newdata = HTE_clean, type = "response") |> as.numeric()
predictions_list[["Complementary_LogLog"]] <- phat2

cindex_results["Complementary_LogLog"] <- discSurv::cIndex(
  phat2,
  as.numeric(as.character(HTE_clean$timeInt)),
  HTE_clean$cens,
  HT$team,
  HT$cens
)

auc_results["Complementary_LogLog"] <- if(length(unique(HTE_clean$cens)) > 1)
  pROC::auc(pROC::roc(HTE_clean$cens, phat2, quiet = TRUE)) else NA

brier_results["Complementary_LogLog"] <- brier_score(phat2, HTE_clean$cens)

cat(sprintf("C-index: %.4f, AUC: %.4f, Brier: %.5f\n",
            cindex_results["Complementary_LogLog"],
            auc_results["Complementary_LogLog"],
            brier_results["Complementary_LogLog"]))

##############################################################################################


# --------------------------------------------
# ML Models (Treat timeInt as continuous)
# --------------------------------------------
TrainLong_clean$timeInt <- as.numeric(as.character(TrainLong_clean$timeInt))
HTE_clean$timeInt <- as.numeric(as.character(HTE_clean$timeInt))

# ------------------ 3) Survival Tree (rpart) ------------------
cat("\n[3/4] Fitting Survival Tree (classification on event)…\n")
m3 <- rpart(
  form,
  data = TrainLong_clean,
  method = "class",
  parms = list(split = "gini", prior = c(`0` = 0.7, `1` = 0.3)),
  control = rpart.control(minsplit = 50, minbucket = 10, cp = 0.006, xval = 1)
)

printcp(m3)
cat("\nVariable importance (rpart):\n")
print(sort(m3$variable.importance, decreasing = TRUE))

rpart.plot::rpart.plot(
  x = m3,
  type = 5,
  extra = 107,
  fallen.leaves = TRUE,
  main = "Discrete-Time Survival Tree (classification on event)",
  box.palette = "GnBu",
  shadow.col = "#999999",
  branch.lty = 1,
  branch.lwd = 3,
  cex = 0.7,
  varlen = 0,
  faclen = 0,
  roundint = TRUE,
  clip.right.labs = FALSE,
  under = FALSE,
  tweak = 1.1,
  nn = FALSE
)

phat3 <- predict(m3, newdata = HTE_clean, type = "prob")[,"1"]
predictions_list[["Survival_Tree_Gini"]] <- phat3

cindex_results["Survival_Tree_Gini"] <- discSurv::cIndex(phat3, HTE_clean$timeInt, HTE_clean$cens, HT$team, HT$cens)
auc_results["Survival_Tree_Gini"]    <- if(length(unique(HTE_clean$cens))>1) auc(roc(HTE_clean$cens, phat3, quiet=TRUE)) else NA
brier_results["Survival_Tree_Gini"]  <- brier_score(phat3, HTE_clean$cens)

cat(sprintf("C-index: %.4f, AUC: %.4f, Brier: %.5f\n",
            cindex_results["Survival_Tree_Gini"],
            auc_results["Survival_Tree_Gini"],
            brier_results["Survival_Tree_Gini"]))


# ------------------ 4) Hellinger Survival Forest ------------------
cat("\n[4/4] Fitting Hellinger Survival Forest…\n")

tab <- table(TrainLong_clean$y)
n_min <- as.integer(min(tab))
sampsize <- rep(n_min, length(tab))
names(sampsize) <- names(tab)

m4 <- ranger(
  form, data = TrainLong_clean,
  num.trees = 500,
  probability = TRUE,
  splitrule = "hellinger",
  mtry = max(2, floor(sqrt(ncol(TrainLong_clean) - 1))),
  min.node.size = 20,
  replace = TRUE,
  sampsize = sampsize,
  respect.unordered.factors = "partition",
  importance = "impurity",
  seed = 123
)

print(m4)
cat("\nVariable importance (Hellinger Forest):\n")
print(sort(m4$variable.importance, decreasing = TRUE))

pred_mat <- predict(m4, data = HTE_clean, type = "response")$predictions
phat4 <- if (!is.null(colnames(pred_mat)) && "1" %in% colnames(pred_mat)) pred_mat[, "1"] else pred_mat[, 2]
predictions_list[["Survival_Forest_Hellinger"]] <- phat4

cindex_results["Survival_Forest_Hellinger"] <- discSurv::cIndex(phat4, HTE_clean$timeInt, HTE_clean$cens, HT$team, HT$cens)
auc_results["Survival_Forest_Hellinger"] <- if (length(unique(HTE_clean$cens)) > 1 && length(unique(phat4)) > 1)
  as.numeric(pROC::auc(pROC::roc(HTE_clean$cens, phat4, quiet = TRUE))) else NA_real_
brier_results["Survival_Forest_Hellinger"] <- brier_score(phat4, HTE_clean$cens)

cat(sprintf("C-index: %.4f, AUC: %.4f, Brier: %.5f\n",
            cindex_results["Survival_Forest_Hellinger"],
            auc_results["Survival_Forest_Hellinger"],
            brier_results["Survival_Forest_Hellinger"]))

###########################################################################################

# ==========================================
# 7) Results Summary Table
# ==========================================
results_df <- data.frame(
  Model = model_names,
  C_Index = round(cindex_results, 4),
  AUC = round(auc_results, 4),
  Brier_Score = round(brier_results, 5),
  stringsAsFactors = FALSE
)

cat("\n=== FINAL RESULTS SUMMARY ===\n")
print(results_df)

# ==========================================
# 8) ROC Curves Plot
# ==========================================
cat("\n=== PLOTTING ROC CURVES ===\n")

# Function to create ROC curve data
create_roc_data <- function(actual, predicted, model_name) {
  if (length(unique(actual)) > 1 && length(unique(predicted)) > 1) {
    roc_obj <- roc(actual, predicted, quiet = TRUE)
    return(data.frame(
      fpr = 1 - roc_obj$specificities,
      tpr = roc_obj$sensitivities,
      model = model_name,
      auc = as.numeric(auc(roc_obj))
    ))
  } else {
    return(data.frame(
      fpr = c(0, 1),
      tpr = c(0, 1),
      model = model_name,
      auc = 0.5
    ))
  }
}

# Combine ROC data for all models
roc_data_list <- lapply(names(predictions_list), function(model_name) {
  create_roc_data(HTE_clean$cens, predictions_list[[model_name]], model_name)
})
roc_combined <- do.call(rbind, roc_data_list)

# Create ROC plot
p_roc <- ggplot(roc_combined, aes(x = fpr, y = tpr, color = model)) +
  geom_line(size = 1.2, alpha = 0.8) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50", alpha = 0.7) +
  scale_color_viridis_d(name = "Model", 
                        labels = function(x) paste0(gsub("_", " ", x), 
                                                    " (AUC: ", 
                                                    sprintf("%.3f", 
                                                            sapply(x, function(m) unique(roc_combined$auc[roc_combined$model == m]))), 
                                                    ")")) +
  labs(title = "ROC Curves Comparison",
       subtitle = "Discrete-Time Survival Models",
       x = "False Positive Rate (1 - Specificity)",
       y = "True Positive Rate (Sensitivity)") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom",
        legend.title = element_text(size = 11),
        legend.text = element_text(size = 10)) +
  coord_equal()

print(p_roc)

# ==========================================
# 9) Variable Importance Plots
# ==========================================
cat("\n=== PLOTTING VARIABLE IMPORTANCE ===\n")

# Extract variable importance from different models
create_vi_plot <- function(model, model_name, title_suffix = "") {
  if (model_name == "rpart") {
    vi_data <- data.frame(
      Variable = names(model$variable.importance),
      Importance = as.numeric(model$variable.importance),
      stringsAsFactors = FALSE
    )
  } else if (model_name == "ranger") {
    vi_data <- data.frame(
      Variable = names(model$variable.importance),
      Importance = as.numeric(model$variable.importance),
      stringsAsFactors = FALSE
    )
  } else {
    return(NULL)
  }
  
  # Sort by importance
  vi_data <- vi_data[order(vi_data$Importance, decreasing = TRUE), ]
  vi_data$Variable <- factor(vi_data$Variable, levels = rev(vi_data$Variable))
  
  p <- ggplot(vi_data, aes(x = Importance, y = Variable)) +
    geom_col(fill = "steelblue", alpha = 0.7) +
    geom_text(aes(label = round(Importance, 2)), 
              hjust = -0.1, size = 3) +
    labs(title = paste("Variable Importance:", title_suffix),
         x = "Importance",
         y = "Variables") +
    theme_minimal(base_size = 11) +
    theme(axis.text.y = element_text(size = 9))
  
  return(p)
}

# Create variable importance plots
p_vi_tree <- create_vi_plot(m3, "rpart", "Survival Tree")
p_vi_forest <- create_vi_plot(m4, "ranger", "Hellinger Forest")

# Display plots
if (!is.null(p_vi_tree)) print(p_vi_tree)
if (!is.null(p_vi_forest)) print(p_vi_forest)

# Combine variable importance plots
if (!is.null(p_vi_tree) && !is.null(p_vi_forest)) {
  p_vi_combined <- grid.arrange(p_vi_tree, p_vi_forest, ncol = 2)
}


##########################################################################################################
# ==========================================
# 10) Model Performance Comparison Plot
# ==========================================
cat("\n=== PLOTTING MODEL PERFORMANCE COMPARISON ===\n")

# Debug: Print results_df structure
cat("Results dataframe structure:\n")
print(str(results_df))
cat("Column names:", paste(colnames(results_df), collapse = ", "), "\n")

# Create beautiful color palette
beautiful_colors <- c(
  "C_Index" = "#FF6B6B",      # Coral red
  "AUC" = "#4ECDC4",          # Teal
  "Brier_Score" = "#45B7D1",  # Sky blue
  "IBS" = "#96CEB4"           # Mint green
)

# Reshape results for plotting (exclude Brier and IBS for main comparison as they're inverse metrics)
results_main <- results_df %>%
  pivot_longer(cols = c("C_Index", "AUC"), 
               names_to = "Metric", 
               values_to = "Value") %>%
  mutate(Model = gsub("_", " ", Model))

# Main performance plot (C-Index and AUC - higher is better)
p_performance_main <- ggplot(results_main, aes(x = Model, y = Value, fill = Metric)) +
  geom_col(position = "dodge", alpha = 0.85, width = 0.7) +
  geom_text(aes(label = round(Value, 3)), 
            position = position_dodge(width = 0.7), 
            vjust = -0.5, size = 3.5, fontface = "bold") +
  scale_fill_manual(values = beautiful_colors[c("C_Index", "AUC")]) +
  labs(title = "Model Performance Comparison",
       subtitle = "Discrimination Metrics (Higher is Better)",
       x = "Models",
       y = "Score",
       fill = "Metric") +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    legend.position = "top",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  ylim(0, 1)

# Check available columns for error metrics
available_error_cols <- intersect(c("Brier_Score", "IBS"), colnames(results_df))
cat("Available error columns:", paste(available_error_cols, collapse = ", "), "\n")

if (length(available_error_cols) > 0) {
  # Error metrics plot (Brier and IBS - lower is better)
  results_error <- results_df %>%
    pivot_longer(cols = all_of(available_error_cols), 
                 names_to = "Metric", 
                 values_to = "Value") %>%
    mutate(Model = gsub("_", " ", Model))
  
  p_performance_error <- ggplot(results_error, aes(x = Model, y = Value, fill = Metric)) +
    geom_col(position = "dodge", alpha = 0.85, width = 0.7) +
    geom_text(aes(label = round(Value, 4)), 
              position = position_dodge(width = 0.7), 
              vjust = -0.5, size = 3.5, fontface = "bold") +
    scale_fill_manual(values = beautiful_colors[available_error_cols],
                      labels = gsub("_", " ", available_error_cols)) +
    labs(title = "Model Error Metrics",
         subtitle = "Calibration Metrics (Lower is Better)",
         x = "Models",
         y = "Error Score",
         fill = "Metric") +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      legend.position = "top",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 11),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank()
    )
  
  print(p_performance_main)
  print(p_performance_error)
  
  # Combined comprehensive view
  p_combined_metrics <- grid.arrange(p_performance_main, p_performance_error, ncol = 2)
} else {
  # If no error columns available, just show main plot
  cat("Warning: No error metrics columns found. Showing only main performance plot.\n")
  print(p_performance_main)
}
##########################################################################################
# ------------------ 4) Hellinger Survival Forest with tuning ------------------
cat("\n[4/4] Hyperparameter tuning for Hellinger Survival Forest…\n")

tab <- table(TrainLong_clean$y)
n_min <- as.integer(min(tab))
sampsize <- rep(n_min, length(tab))
names(sampsize) <- names(tab)

# Define small grid of hyperparameters
grid <- expand.grid(
  mtry = c(2, floor(sqrt(ncol(TrainLong_clean) - 1)), 10),
  min.node.size = c(5, 10, 20, 50)
)

best_fit <- NULL
best_score <- Inf

for (i in seq_len(nrow(grid))) {
  g <- grid[i, ]
  cat("Fitting model", i, "with mtry =", g$mtry,
      "min.node.size =", g$min.node.size, "...\n")
  
  fit <- ranger(
    form, data = TrainLong_clean,
    num.trees = 500,
    probability = TRUE,
    splitrule = "hellinger",
    mtry = g$mtry,
    min.node.size = g$min.node.size,
    replace = TRUE,
    sampsize = sampsize,
    respect.unordered.factors = "partition",
    importance = "permutation",
    seed = 123 + i
  )
  
  score <- fit$prediction.error  # OOB Brier score
  cat(" -> OOB Brier score:", round(score, 4), "\n")
  
  if (score < best_score) {
    best_fit <- fit
    best_score <- score
  }
}

cat("\nBest OOB Brier score:", round(best_score, 4), "\n")
print(best_fit)

print(sort(fit$variable.importance, decreasing = TRUE))

pred_mat <- predict(fit, data = HTE_clean, type = "response")$predictions
phat4 <- if (!is.null(colnames(pred_mat)) && "1" %in% colnames(pred_mat)) pred_mat[, "1"] else pred_mat[, 2]
predictions_list[["Survival_Forest_Hellinger"]] <- phat4

cindex_results["Survival_Forest_Hellinger"] <- discSurv::cIndex(phat4, HTE_clean$timeInt, HTE_clean$cens, HT$team, HT$cens)
auc_results["Survival_Forest_Hellinger"] <- if (length(unique(HTE_clean$cens)) > 1 && length(unique(phat4)) > 1)
  as.numeric(pROC::auc(pROC::roc(HTE_clean$cens, phat4, quiet = TRUE))) else NA_real_
brier_results["Survival_Forest_Hellinger"] <- brier_score(phat4, HTE_clean$cens)

cat(sprintf("C-index: %.4f, AUC: %.4f, Brier: %.5f\n",
            cindex_results["Survival_Forest_Hellinger"],
            auc_results["Survival_Forest_Hellinger"],
            brier_results["Survival_Forest_Hellinger"]))

