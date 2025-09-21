# Load necessary libraries
rm(list=ls())
library(lubridate)
library(tidycmprsk)
library(readxl)
library(rpart)
library(rpart.plot) # For tree plotting
library(tidyr)
library(pec)
library(caret)
library(survival)
library(discSurv)
library(ipred)
library(ranger)
library(pROC)
library(ROSE)
library(nnet)
library(FSA) # For dunnTest
library(ggplot2) # For plotting
library(Hmisc) # For C-index calculation
library(xtable)
library(dplyr)
library(gridExtra) # For arranging plots
library(RColorBrewer) # For color palettes
library(viridis) # For color palettes
library(splines) # For spline models
library(grid)
library(knitr)
library(kableExtra)

# Load breast cancer data
breastcancerdata <- read_excel("Data_sets/Breastcancerdata.xlsx")

# Display first few rows and column names
head(breastcancerdata)
names(breastcancerdata)

# Convert to data frame and rename columns
mydat <- as.data.frame(breastcancerdata)
names(mydat) <- c("Age", "Race", "Marital_Status", "T_Stage", "N_Stage","x6th_Stage", 
                  "differentiate", "Grade", "A_Stage", "Tumor_Size", "Estrogen_Status", "Progesterone_Status",
                  "Regional_Node_Examined", "Reginol_Node_Positive", "Survival_months", "Status")

# Create binary patient status variable (1 = dead, 0 = alive)
mydat$Patient_status <- ifelse(mydat$Status == "Alive", 0, 1)

# Create simplified marital status variable
Marital <- ifelse(mydat$Marital_Status %in% c("Separated","Widowed","Divorced"), "Had_a_partner",
                  ifelse(mydat$Marital_Status %in% c("Married"), "Married", as.character(mydat$Marital_Status)))

# Create ratio variable (handle division by zero)
mydat$Rat <- ifelse(mydat$Reginol_Node_Positive == 0, 0, 
                    round(mydat$Regional_Node_Examined / mydat$Reginol_Node_Positive, 0))
# ============================================
# MERGE "anaplastic; Grade IV" INTO "3"
mydat <- mydat %>%
  mutate(
    Grade = as.character(Grade),   # convert to character for recoding
    Grade = ifelse(Grade == "anaplastic; Grade IV", "3", Grade),
    Grade = factor(Grade, levels = c("1", "2", "3"))  # set desired levels
  )

# Check the result
table(mydat$Grade)

# Discretize survival time into intervals
time <- NULL
for(i in 1:nrow(mydat)){
  if(mydat$Survival_months[i] >= 1 & mydat$Survival_months[i] < 6){
    time[i] <- 1
  }else if (mydat$Survival_months[i] >= 6 & mydat$Survival_months[i] < 12){
    time[i] <- 2
  }else if (mydat$Survival_months[i] >= 12 & mydat$Survival_months[i] < 18){
    time[i] <- 3
  }else if (mydat$Survival_months[i] >= 18 & mydat$Survival_months[i] < 24){
    time[i] <- 4
  }else if (mydat$Survival_months[i] >= 24 & mydat$Survival_months[i] < 30){
    time[i] <- 5
  }else if (mydat$Survival_months[i] >= 30 & mydat$Survival_months[i] < 36){
    time[i] <- 6
  }else if (mydat$Survival_months[i] >= 36 & mydat$Survival_months[i] < 42){
    time[i] <- 7
  }else if (mydat$Survival_months[i] >= 42 & mydat$Survival_months[i] < 48){
    time[i] <- 8
  }else if (mydat$Survival_months[i] >= 48 & mydat$Survival_months[i] < 54){
    time[i] <- 9
  }else if (mydat$Survival_months[i] >= 54 & mydat$Survival_months[i] < 60){
    time[i] <- 10
  }else if (mydat$Survival_months[i] >= 60 & mydat$Survival_months[i] < 66){
    time[i] <- 11
  }else if (mydat$Survival_months[i] > 66 & mydat$Survival_months[i] < 72){
    time[i] <- 12
  }else if (mydat$Survival_months[i] >= 72 & mydat$Survival_months[i] < 78){
    time[i] <- 13
  }else if (mydat$Survival_months[i] >= 78 & mydat$Survival_months[i] < 84){
    time[i] <- 14
  }else if (mydat$Survival_months[i] >= 84 & mydat$Survival_months[i] < 90){
    time[i] <- 15
  }else if (mydat$Survival_months[i] >= 90 & mydat$Survival_months[i] < 96){
    time[i] <- 16
  }else if (mydat$Survival_months[i] >= 96 & mydat$Survival_months[i] < 102){
    time[i] <- 17
  } else {
    time[i] <- 18
  }
}

# Cap time at 16
team <- ifelse(time >= 16, 16, time)

# Force censoring at 16
cens <- ifelse(team == 14, 0, mydat$Patient_status)


# Convert categorical variables to factors
mydat$Race <- factor(mydat$Race)
mydat$N_Stage <- factor(mydat$N_Stage)
mydat$T_Stage <- factor(mydat$T_Stage)
mydat$differentiate <- factor(mydat$differentiate)
mydat$A_Stage <- factor(mydat$A_Stage)
mydat$x6th_Stage <- factor(mydat$x6th_Stage)
mydat$Marital_Status <- factor(mydat$Marital_Status)
mydat$Estrogen_Status <- factor(mydat$Estrogen_Status)
mydat$Progesterone_Status <- factor(mydat$Progesterone_Status)
mydat$Status <- factor(mydat$Status)
mydat$Patient_status <- factor(mydat$Patient_status)

# Add new variables to dataset
mydat <- as.data.frame(cbind(mydat, team, cens, Marital))

# Convert numeric variables
mydat$Tumor_Size <- as.numeric(as.character(mydat$Tumor_Size))
mydat$Regional_Node_Examined <- as.numeric(as.character(mydat$Regional_Node_Examined))

# Extract life tables and plot hazard graph
par(mar = c(5, 4, 4, 2) + 0.1)
LFTB <- lifeTable(dataShort = mydat, timeColumn = "team", eventColumn = "cens")

# Plot basic hazard rate
plot(x = 1:dim(LFTB$Output)[1], y = LFTB$Output$hazard,
     type = "l", xlab = "Time interval",
     ylab = "Hazard", las = 1, main = "Life table estimated marginal hazard rate")

# Create ggplot version of hazard plot
y <- LFTB$Output$hazard
x <- seq(1:16)
x1 <- scale(x, center = TRUE, scale = TRUE)
datt <- data.frame(x1, y)
daty <- data.frame(cbind(y, x))

bl <- ggplot(aes(x = x, y = y), data = daty) +
  geom_line(linewidth = 1.5) +
  theme(
    axis.text.x = element_text(colour = "black", size = 12, face = "bold"),
    axis.text.y = element_text(colour = "black", size = 12, face = "bold"),
    text = element_text(size = 20)) + 
  xlab("Time in months") + 
  ylab("Hazard") + 
  ylim(0, 0.025) + 
  scale_x_continuous(breaks = seq(0, 15, 2))
print(bl)

# ===== CROSS-VALIDATION FOR SURVIVAL TREE =====
print("=== PERFORMING CROSS-VALIDATION FOR SURVIVAL TREE ===")

# Function to perform k-fold cross-validation for survival tree
perform_tree_cv <- function(data, k_folds = 5, seed = 123) {
  set.seed(seed)
  n <- nrow(data)
  fold_indices <- sample(cut(seq(1,n), breaks = k_folds, labels = FALSE))
  
  cv_results <- list(
    cindex = numeric(k_folds),
    auc = numeric(k_folds),
    brier = numeric(k_folds),
    accuracy = numeric(k_folds)
  )
  
  for(fold in 1:k_folds) {
    print(paste("Processing fold", fold, "of", k_folds))
    
    # Split data
    test_indices <- which(fold_indices == fold)
    train_data <- data[-test_indices, ]
    test_data <- data[test_indices, ]
    
    # Convert to long format
    trainLong <- as.data.frame(dataLong(dataShort = train_data, timeColumn = "team", eventColumn = "cens"))
    testLong <- as.data.frame(dataLong(dataShort = test_data, timeColumn = "team", eventColumn = "cens"))
    
    # Convert timeInt to factor 
    trainLong$timeInt <- as.factor(trainLong$timeInt)
    testLong$timeInt <- as.factor(testLong$timeInt)
    
   #hyperparameter combinations
    cp_values <- c(0.001, 0.01, 0.1)
    minsplit_values <- c(10, 20, 30)
    minbucket_values <- c(5, 10, 15)
    
    best_cindex <- 0
    best_model <- NULL
    
    # Grid search for best parameters
    for(cp in cp_values) {
      for(minsplit in minsplit_values) {
        for(minbucket in minbucket_values) {
          # Fit survival tree with current parameters (using Rat instead of node variables)
          tree_model <- rpart(y ~ timeInt + Race + N_Stage + Estrogen_Status + Marital + Age + Grade + Rat +
                                Tumor_Size + Progesterone_Status
                              , 
                              data = trainLong, method = "class",
                              parms = list(split = "gini"),
                              control = rpart.control(minsplit = minsplit, cp = cp, minbucket = minbucket))
          
          # Make predictions on validation subset (10% of training data)
          val_indices <- sample(nrow(train_data), round(0.1 * nrow(train_data)))
          val_data <- train_data[val_indices, ]
          colnames(val_data)[19] <- "timeInt"
          val_data$timeInt <- as.factor(val_data$timeInt)
          
          tryCatch({
            pred_probs <- predict(tree_model, newdata = val_data, type = "prob")[, "1"]
            
            # Calculate C-index for validation - FIXED: Use numeric time values
            temp_cindex <- cIndex(marker = pred_probs,
                                  testTime = as.numeric(as.character(val_data$timeInt)),
                                  testEvent = val_data$cens,
                                  trainTime = train_data$team,
                                  trainEvent = train_data$cens)
            
            if(temp_cindex > best_cindex) {
              best_cindex <- temp_cindex
              best_model <- tree_model
            }
          }, error = function(e) {
            # Skip this parameter combination if it fails
          })
        }
      }
    }
    
    # Use best model for final predictions on test set
    if(!is.null(best_model)) {
      colnames(test_data)[19] <- "timeInt"
      test_data$timeInt <- as.factor(test_data$timeInt)
      pred_probs <- predict(best_model, newdata = test_data, type = "prob")[, "1"]
      
      # Calculate metrics - FIXED: Use numeric time values
      cv_results$cindex[fold] <- cIndex(marker = pred_probs,
                                        testTime = as.numeric(as.character(test_data$timeInt)),
                                        testEvent = test_data$cens,
                                        trainTime = train_data$team,
                                        trainEvent = train_data$cens)
      
      # AUC
      if(length(unique(test_data$cens)) > 1) {
        roc_obj <- roc(test_data$cens, pred_probs, quiet = TRUE)
        cv_results$auc[fold] <- auc(roc_obj)
      } else {
        cv_results$auc[fold] <- NA
      }
      
      # Brier Score
      cv_results$brier[fold] <- mean((pred_probs - as.numeric(test_data$cens))^2)
      
      # Accuracy
      pred_class <- ifelse(pred_probs > 0.5, 1, 0)
      cv_results$accuracy[fold] <- mean(pred_class == test_data$cens)
      
    } else {
      # If no model worked, set to NA
      cv_results$cindex[fold] <- NA
      cv_results$auc[fold] <- NA
      cv_results$brier[fold] <- NA
      cv_results$accuracy[fold] <- NA
    }
  }
  
  return(cv_results)
}

# Perform cross-validation
cv_results <- perform_tree_cv(mydat, k_folds = 5)

# Display cross-validation results
print("Cross-Validation Results for Survival Tree:")
print(paste("Mean C-Index:", round(mean(cv_results$cindex, na.rm = TRUE), 4), 
            "± SD:", round(sd(cv_results$cindex, na.rm = TRUE), 4)))
print(paste("Mean AUC:", round(mean(cv_results$auc, na.rm = TRUE), 4), 
            "± SD:", round(sd(cv_results$auc, na.rm = TRUE), 4)))
print(paste("Mean Brier Score:", round(mean(cv_results$brier, na.rm = TRUE), 4), 
            "± SD:", round(sd(cv_results$brier, na.rm = TRUE), 4)))
print(paste("Mean Accuracy:", round(mean(cv_results$accuracy, na.rm = TRUE), 4), 
            "± SD:", round(sd(cv_results$accuracy, na.rm = TRUE), 4)))

# ===== MAIN MODEL FITTING AND COMPARISON =====
print("=== RUNNING MODEL COMPARISON ===")

# ======================================================
# 0. Preprocessing: dual time representation
# ======================================================
# Sample training and testing data indices
set.seed(123)
Ntrain <- 3219
train_indices <- sample(nrow(mydat), Ntrain)
HT <- mydat[train_indices, ]
HTE <- mydat[-train_indices, ]

# Convert to long format for discrete survival analysis
TrainLong <- as.data.frame(dataLong(dataShort = HT, timeColumn = "team", eventColumn = "cens"))
TestLong  <- as.data.frame(dataLong(dataShort = HTE, timeColumn = "team", eventColumn = "cens"))

TrainLong$timeInt <- factor(TrainLong$timeInt)
TestLong$timeInt  <- factor(TestLong$timeInt)

TrainLong$timeNum <- as.numeric(as.character(TrainLong$timeInt))
TestLong$timeNum  <- as.numeric(as.character(TestLong$timeInt))

# ======================================================
# 0. Preprocessing: dual time representation
# ======================================================
# Make sure TrainLong and TestLong exist from dataLong() step
TrainLong$timeInt <- factor(TrainLong$timeInt)
TestLong$timeInt  <- factor(TestLong$timeInt)

# Create numeric version for ML models and evaluation
TrainLong$timeNum <- as.numeric(as.character(TrainLong$timeInt))
TestLong$timeNum  <- as.numeric(as.character(TestLong$timeInt))

# ======================================================
# FULL DISCRETE SURVIVAL ANALYSIS WITH FAST RSF TUNING
# ======================================================

# ----------------------------
# 0. Utility Functions
# ----------------------------
brier_score <- function(pred_probs, actual_events) {
  mean((pred_probs - actual_events)^2)
}

# RSF tuner (fast: small grid, 3-fold CV, 200 trees)
tune_rsf_simple <- function(formula, data, k = 3) {
  if (!is.factor(data$y)) data$y <- factor(data$y, levels = c(0,1))
  
  grid <- expand.grid(
    mtry            = c(2, floor(sqrt(ncol(data)-1))),
    min.node.size   = c(5, 10),
    sample.fraction = c(0.632, 0.8),
    num.trees       = c(200),
    stringsAsFactors = FALSE
  )
  
  folds <- sample(rep(1:k, length.out = nrow(data)))
  results <- grid
  results$mean_auc   <- NA_real_
  results$mean_brier <- NA_real_
  
  for (gi in seq_len(nrow(grid))) {
    g <- grid[gi, ]
    aucs <- briers <- numeric(k)
    
    for (fold in 1:k) {
      tr <- data[folds != fold, , drop = FALSE]
      va <- data[folds == fold, , drop = FALSE]
      
      fit <- ranger(
        formula              = formula,
        data                 = tr,
        num.trees            = g$num.trees,
        mtry                 = g$mtry,
        min.node.size        = g$min.node.size,
        sample.fraction      = g$sample.fraction,
        probability          = TRUE,
        splitrule            = "hellinger",
        respect.unordered.factors = "partition",
        seed                 = 123
      )
      
      pr <- predict(fit, data = va, type = "response")$predictions
      col1 <- which(colnames(pr) == "1"); if (length(col1) == 0) col1 <- 2
      prob1 <- pr[, col1]
      
      y_val <- as.numeric(as.character(va$y))
      aucs[fold]   <- suppressMessages(auc(roc(y_val, prob1)))
      briers[fold] <- brier_score(prob1, y_val)
    }
    
    results$mean_auc[gi]   <- mean(aucs, na.rm = TRUE)
    results$mean_brier[gi] <- mean(briers, na.rm = TRUE)
  }
  
  ord <- order(-results$mean_auc, results$mean_brier)
  best <- results[ord[1], ]
  list(best = best, cv_results = results)
}

# ======================================================
# Discrete Survival Models with Hazard Ratios Extraction
# Logistic + Complementary Log-Log + Tree + Forest
# ======================================================

brier_score <- function(pred_probs, actual_events) {
  mean((pred_probs - actual_events)^2)
}

extract_hr_table <- function(model) {
  summ <- summary(model)$coefficients
  ci   <- suppressMessages(confint(model))
  hr   <- exp(coef(model))
  hr_ci <- exp(ci)
  
  out <- data.frame(
    Variable    = rownames(summ),
    Coefficient = round(summ[, 1], 4),
    Std_Error   = round(summ[, 2], 4),
    z_value     = round(summ[, 3], 3),
    p_value     = signif(summ[, 4], 3),
    HR          = round(hr, 4),
    CI_lower    = round(hr_ci[, 1], 4),
    CI_upper    = round(hr_ci[, 2], 4),
    row.names   = NULL
  )
  return(out)
}

# =====================================================
# 2. Constants and storage
# =====================================================
n_models <- 4
n_datasets <- 1
n_timepoints <- 16

cindex_results <- matrix(NA, nrow = n_datasets, ncol = n_models)  
auc_results <- matrix(NA, nrow = n_datasets, ncol = n_models)  
brier_results <- matrix(NA, nrow = n_datasets, ncol = n_models)  
prediction_errors <- array(NA, dim = c(n_datasets, n_models, n_timepoints))  

logit_table <- NULL
cloglog_table <- NULL

# =====================================================
# 3. Main loop
# =====================================================
for (i in 1:n_datasets) {
  for (j in 1:n_models) {
    print(paste("Dataset:", i, "Model:", j))
    
    if (j == 1) {
      # -----------------------------
      # Logistic Regression
      # -----------------------------
      m1 <- glm(y ~ timeInt + Race + N_Stage + T_Stage + Estrogen_Status + Marital +
                  Age + Grade + Rat + Tumor_Size + Progesterone_Status,
                data = TrainLong, family = binomial(link = "logit"))
      
      # Store HR table
      logit_table <- extract_hr_table(m1)
      
      HTE_temp <- HTE
      colnames(HTE_temp)[19] <- "timeInt"
      HTE_temp$timeInt <- factor(HTE_temp$timeInt, levels = levels(TrainLong$timeInt))
      HTE_temp$timeNum <- as.numeric(as.character(HTE_temp$timeInt))
      
      pred_probs <- predict(m1, newdata = HTE_temp, type = "response")
      pred_probs <- as.numeric(pred_probs)
      
      cindex_results[i, j] <- cIndex(marker = pred_probs,
                                     testTime = HTE_temp$timeNum,
                                     testEvent = HTE_temp$cens,
                                     trainTime = as.numeric(as.character(HT$team)),
                                     trainEvent = HT$cens)
      if(length(unique(HTE_temp$cens)) > 1) {
        roc_obj <- roc(HTE_temp$cens, pred_probs, quiet = TRUE)
        auc_results[i, j] <- auc(roc_obj)
      }
      brier_results[i, j] <- brier_score(pred_probs, as.numeric(HTE_temp$cens))
      
    } else if (j == 2) {
      # -----------------------------
      # Complementary Log-Log
      # -----------------------------
      m2 <- glm(y ~ timeInt + Race + N_Stage + T_Stage + Estrogen_Status + Marital +
                  Age + Grade + Rat + Tumor_Size + Progesterone_Status,
                data = TrainLong, family = binomial(link = "cloglog"))
      
      # Store HR table
      cloglog_table <- extract_hr_table(m2)
      
      HTE_temp <- HTE
      colnames(HTE_temp)[19] <- "timeInt"
      HTE_temp$timeInt <- factor(HTE_temp$timeInt, levels = levels(TrainLong$timeInt))
      HTE_temp$timeNum <- as.numeric(as.character(HTE_temp$timeInt))
      
      pred_probs <- predict(m2, newdata = HTE_temp, type = "response")
      pred_probs <- as.numeric(pred_probs)
      
      cindex_results[i, j] <- cIndex(marker = pred_probs,
                                     testTime = HTE_temp$timeNum,
                                     testEvent = HTE_temp$cens,
                                     trainTime = as.numeric(as.character(HT$team)),
                                     trainEvent = HT$cens)
      if(length(unique(HTE_temp$cens)) > 1) {
        roc_obj <- roc(HTE_temp$cens, pred_probs, quiet = TRUE)
        auc_results[i, j] <- auc(roc_obj)
      }
      brier_results[i, j] <- brier_score(pred_probs, as.numeric(HTE_temp$cens))
      
    } else if (j == 3) {
      # -----------------------------
      # Survival Tree
      # -----------------------------
      m3 <- rpart(y ~ timeNum + Race + N_Stage + T_Stage + Estrogen_Status + Marital +
                    Age + Grade + Rat + Tumor_Size + Progesterone_Status,
                  data = TrainLong, method = "class",
                  parms = list(split = "gini"),
                  control = rpart.control(minsplit = 10, cp = 0.001, minbucket = 5))
      
      HTE_temp <- HTE
      colnames(HTE_temp)[19] <- "timeInt"
      HTE_temp$timeInt <- factor(HTE_temp$timeInt, levels = levels(TrainLong$timeInt))
      HTE_temp$timeNum <- as.numeric(as.character(HTE_temp$timeInt))
      
      pred_probs <- predict(m3, newdata = HTE_temp, type = "prob")[, "1"]
      
      cindex_results[i, j] <- cIndex(marker = pred_probs,
                                     testTime = HTE_temp$timeNum,
                                     testEvent = HTE_temp$cens,
                                     trainTime = as.numeric(as.character(HT$team)),
                                     trainEvent = HT$cens)
      if(length(unique(HTE_temp$cens)) > 1) {
        roc_obj <- roc(HTE_temp$cens, pred_probs, quiet = TRUE)
        auc_results[i, j] <- auc(roc_obj)
      }
      brier_results[i, j] <- brier_score(pred_probs, as.numeric(HTE_temp$cens))
      
    } else if (j == 4) {
      # -----------------------------
      # Random Survival Forest
      # -----------------------------
      formula_rsf <- y ~ timeNum + Race + N_Stage + T_Stage + Estrogen_Status + Marital +
        Age + Grade + Rat + Tumor_Size + Progesterone_Status
      
      m4 <- ranger(
        formula              = formula_rsf,
        data                 = TrainLong,
        num.trees            = 5000,
        mtry                 = 3,
        min.node.size        = 15,
        sample.fraction      = 0.7,
        probability          = TRUE,
        splitrule            = "hellinger",
        respect.unordered.factors = "partition",
        seed                 = 123
      )
      
      HTE_temp <- HTE
      colnames(HTE_temp)[19] <- "timeInt"
      HTE_temp$timeInt <- factor(HTE_temp$timeInt, levels = levels(TrainLong$timeInt))
      HTE_temp$timeNum <- as.numeric(as.character(HTE_temp$timeInt))
      
      pred_probs <- predict(m4, data = HTE_temp, type = "response")$predictions[, 2]
      
      cindex_results[i, j] <- cIndex(marker = pred_probs,
                                     testTime = HTE_temp$timeNum,
                                     testEvent = HTE_temp$cens,
                                     trainTime = as.numeric(as.character(HT$team)),
                                     trainEvent = HT$cens)
      if(length(unique(HTE_temp$cens)) > 1) {
        roc_obj <- roc(HTE_temp$cens, pred_probs, quiet = TRUE)
        auc_results[i, j] <- auc(roc_obj)
      }
      brier_results[i, j] <- brier_score(pred_probs, as.numeric(HTE_temp$cens))
    }
  }
}


# ==========================================================
# Baseline Hazard Extraction and Plotting (Logit & Cloglog)
# ==========================================================

# ---- Logistic Model ----
coef_m1 <- coef(m1)
intercept_m1 <- coef_m1[1]
time_coefs_m1 <- coef_m1[grep("^timeInt", names(coef_m1))]

# Add baseline (reference category: time 1)
time_effects_m1 <- c(0, time_coefs_m1)
hazards_logit <- sapply(time_effects_m1, function(b) {
  exp(intercept_m1 + b) / (1 + exp(intercept_m1 + b))
})

hazard_logit_df <- data.frame(
  Time = 1:length(hazards_logit),
  Hazard = hazards_logit
)

# Plot Logistic baseline hazard
p_logit <- ggplot(hazard_logit_df, aes(x = Time, y = Hazard)) +
  geom_line(size = 1.2, color = "#1F78B4") +
  geom_point(size = 2, color = "#1F78B4") +
  labs(
    title = "Baseline Hazard Function (Logistic Model)",
    x = "Time Interval",
    y = "Baseline Hazard"
  ) +
  theme_minimal(base_size = 14)

print(p_logit)


# ---- Complementary Log-Log Model ----
coef_m2 <- coef(m2)
intercept_m2 <- coef_m2[1]
time_coefs_m2 <- coef_m2[grep("^timeInt", names(coef_m2))]

time_effects_m2 <- c(0, time_coefs_m2)
hazards_cloglog <- sapply(time_effects_m2, function(b) {
  1 - exp(-exp(intercept_m2 + b))
})

hazard_cloglog_df <- data.frame(
  Time = 1:length(hazards_cloglog),
  Hazard = hazards_cloglog
)

# Plot cloglog baseline hazard
p_cloglog <- ggplot(hazard_cloglog_df, aes(x = Time, y = Hazard)) +
  geom_line(size = 1.2, color = "#E31A1C") +
  geom_point(size = 2, color = "#E31A1C") +
  labs(
    title = "Baseline Hazard Function (Complementary Log-Log Model)",
    x = "Time Interval",
    y = "Baseline Hazard"
  ) +
  theme_minimal(base_size = 14)

print(p_cloglog)

# ============================================
# FUNCTION: Extract summary with significance codes inside p-values
# ============================================
extract_summary_full <- function(model) {
  summ <- summary(model)$coefficients
  
  # Remove Intercept & timeInt
  keep_idx <- !(grepl("^timeInt", rownames(summ)) | rownames(summ) == "(Intercept)")
  summ <- summ[keep_idx, , drop = FALSE]
  
  # Compute HRs and 95% CI
  hr <- exp(summ[, 1])
  se <- summ[, 2]
  z_val <- qnorm(0.975)
  hr_ci <- cbind(exp(summ[, 1] - z_val * se),
                 exp(summ[, 1] + z_val * se))
  
  # Add significance stars directly in p-values
  signif_codes <- ifelse(summ[, 4] < 0.001, "***",
                         ifelse(summ[, 4] < 0.01,  "**",
                                ifelse(summ[, 4] < 0.05,  "*",
                                       ifelse(summ[, 4] < 0.1,   ".", ""))))
  
  pvals_with_codes <- paste0(signif(summ[, 4], 3), signif_codes)
  
  # Build clean dataframe
  data.frame(
    Variable    = rownames(summ),
    Coefficient = round(summ[, 1], 4),
    Std_Error   = round(summ[, 2], 4),
    z_value     = round(summ[, 3], 3),
    p_value     = pvals_with_codes,
    HR          = round(hr, 4),
    CI_lower    = round(hr_ci[, 1], 4),
    CI_upper    = round(hr_ci[, 2], 4),
    row.names   = NULL
  )
}

# ============================================
# APPLY TO BOTH MODELS
# ============================================
logit_summary   <- extract_summary_full(m1)
cloglog_summary <- extract_summary_full(m2)

# Print tables with note
cat("=== Logistic Regression Summary (Excl. Intercept & timeInt) ===\n")
print(knitr::kable(logit_summary, caption = "Logistic Regression Hazard Ratios"))

cat("\n=== Complementary Log-Log Regression Summary (Excl. Intercept & timeInt) ===\n")
print(knitr::kable(cloglog_summary, caption = "Complementary Log-Log Hazard Ratios"))

cat("\n\\textit{Signif. codes:} *** $p < 0.001$, ** $p < 0.01$, * $p < 0.05$, . $p < 0.1$\n")

# =====================================================
# 4. Results
# =====================================================
cat("\n=== Logistic Model: Hazard Ratios ===\n")
print(knitr::kable(logit_table, format = "markdown"))

cat("\n=== Complementary Log-Log Model: Hazard Ratios ===\n")
print(knitr::kable(cloglog_table, format = "markdown"))

cat("\n=== Performance Results ===\n")
perf_results <- data.frame(
  Model = c("Logistic", "Cloglog", "Survival Tree", "Survival Forest"),
  C_index = round(cindex_results[1, ], 3),
  AUC     = round(auc_results[1, ], 3),
  Brier   = round(brier_results[1, ], 3)
)
print(knitr::kable(perf_results, format = "markdown"))


print("=== MODEL COMPARISON RESULTS ===")

# C-Index Results
BreastCancer_cindex_results <- as.data.frame(cindex_results)
names(BreastCancer_cindex_results) <- c('CI_Discrete_Logistic', 'CI_Complementary_LogLog', 'CI_Survival_Tree_Gini', 'CI_Survival_Forest_Hellinger')
print("C-Index Results:")
print(BreastCancer_cindex_results)

# AUC Results
BreastCancer_auc_results <- as.data.frame(auc_results)
names(BreastCancer_auc_results) <- c('AUC_Discrete_Logistic', 'AUC_Complementary_LogLog', 'AUC_Survival_Tree_Gini', 'AUC_Survival_Forest_Hellinger')
print("AUC Results:")
print(BreastCancer_auc_results)

# Brier Score Results
BreastCancer_brier_results <- as.data.frame(brier_results)
names(BreastCancer_brier_results) <- c('Brier_Discrete_Logistic', 'Brier_Complementary_LogLog', 'Brier_Survival_Tree_Gini', 'Brier_Survival_Forest_Hellinger')
print("Brier Score Results (Lower is Better):")
print(BreastCancer_brier_results)

# ===== VISUALIZATION AND PLOTS =====
print("=== GENERATING PLOTS AND VISUALIZATIONS ===")

# Store all predictions for ROC curves
all_predictions <- list()
model_names <- c("Discrete_Logistic", "Complementary_LogLog", 
                 "Survival_Tree_Gini", "Survival_Forest_Hellinger")

# Prepare test dataset with both representations of time
HTE_final <- HTE
colnames(HTE_final)[19] <- "timeInt"
HTE_final$timeInt <- factor(HTE_final$timeInt, levels = levels(TrainLong$timeInt))
HTE_final$timeNum <- as.numeric(as.character(HTE_final$timeInt))

# Generate predictions for each model
all_predictions[[1]] <- predict(m1, newdata = HTE_final, type = "response")        # logistic
all_predictions[[2]] <- predict(m2, newdata = HTE_final, type = "response")        # cloglog
all_predictions[[3]] <- predict(m3, newdata = HTE_final, type = "prob")[, "1"]     # survival tree
all_predictions[[4]] <- predict(m4, data = HTE_final, type = "response")$predictions[, 2]  # survival forest


# Create ROC curves
par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)
colors <- c("blue", "red", "green", "orange")

plot(1, 1, type = "n", xlim = c(0, 1), ylim = c(0, 1), 
     xlab = "1 - Specificity", ylab = "Sensitivity", 
     main = "ROC Curves for All Models",
     cex.main = 1.2, cex.lab = 1.1)

for(i in 1:4) {
  if(length(unique(HTE_final$cens)) > 1) {
    roc_obj <- roc(HTE_final$cens, all_predictions[[i]], quiet = TRUE)
    lines(1 - roc_obj$specificities, roc_obj$sensitivities, 
          col = colors[i], lwd = 2)
  }
}

# Add legend
auc_values <- as.numeric(BreastCancer_auc_results[1, ])
legend("bottomright", legend = paste0(model_names, " (AUC: ", round(auc_values, 3), ")"), 
       col = colors, lwd = 2, cex = 0.8) 

# Enhanced ROC plot with ggplot2
roc_data_list <- list()
for(i in 1:4) {
  if(length(unique(HTE_final$cens)) > 1) {
    roc_obj <- roc(HTE_final$cens, all_predictions[[i]], quiet = TRUE)
    roc_df <- data.frame(
      FPR = 1 - roc_obj$specificities,
      TPR = roc_obj$sensitivities,
      Model = model_names[i]
    )
    roc_data_list[[i]] <- roc_df
  }
}

roc_data <- do.call(rbind, roc_data_list)

p_roc <- ggplot(roc_data, aes(x = FPR, y = TPR, color = Model)) +
  geom_line(linewidth = 1.2) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
  theme_minimal(base_size = 15) +
  ggtitle("ROC Curves for All Models") +
  xlab("False Positive Rate (1 - Specificity)") +
  ylab("True Positive Rate (Sensitivity)") +
  scale_color_manual(values = colors) +
  theme(panel.grid.major = element_line(color = "grey80"),
        panel.grid.minor = element_line(color = "grey90"),
        legend.position = "bottom")

print(p_roc)

# Summary table of model performance
model_summary <- data.frame(
  Model = model_names,
  C_Index = round(as.numeric(BreastCancer_cindex_results), 3),
  AUC = round(as.numeric(BreastCancer_auc_results), 3),
  Brier_Score = round(as.numeric(BreastCancer_brier_results), 3)
)

model_summary %>%
  kable(caption = "Performance Summary of Survival Models") %>%
  kable_styling(full_width = FALSE, bootstrap_options = c("striped", "hover"))

# Model summaries
summary(m1)
summary(m2)
###########################################################################################
# Tree plot
color_palette <- c("#E0F7FA", "#B2EBF2", "#80DEEA", "#4DD0E1", "#26C6DA", "#00BCD4")
rpart.plot(m3, 
           type = 3,
           extra = 107,
           fallen.leaves = TRUE,
           main = "Survival Tree Model",
           box.palette = color_palette,
           shadow.col = "gray",
           roundint = FALSE)
#################################################################################################
# =====================================================================
# CREATE INTERPRETABLE TREE PLOT
# =====================================================================

# Create a cleaner, more interpretable tree plot
plot_interpretable_tree <- function(m3, title = "Interpretable Survival Tree") {
  
  # Custom function to format node labels
  format_node_label <- function(yval, n) {
    death_prob <- yval[2]  # Probability of death
    sample_size <- n
    deaths <- round(death_prob * sample_size)
    hazard <- round(death_prob, 4)
    
    paste0("n=", sample_size, "\n",
           "Deaths=", deaths, "\n", 
           "Hazard=", hazard)
  }
  
  rpart.plot(m3,
             type = 3,                    # Separate split labels from node labels
             extra = 107,                 # Show sample size and event probability
             fallen.leaves = TRUE,        
             main = title,
             box.palette = c("#90EE90", "#FFB347", "#FF6B6B"),  # Green to Red
             shadow.col = "lightgray",    
             branch.lty = 1,              
             branch.lwd = 5,              
             cex = 0.7,                   
             varlen = 0,                  
             faclen = 0,                  
             roundint = TRUE,            
             clip.right.labs = FALSE,     
             under = FALSE,               
             tweak = 1.1,
             digits = 5)
}

# Plot the interpretable tree
plot_interpretable_tree(m3, "Breast Cancer Survival Tree - Risk Stratification")

summary(m3)
summary(m4)
##########################################################################################

# Enhanced hazard rate plot
hazard_data <- data.frame(
  Time = 1:16,
  Hazard = LFTB$Output$hazard
)

p_hazard_enhanced <- ggplot(hazard_data, aes(x = Time, y = Hazard)) +
  geom_line(linewidth = 2, color = "#2E8B57", alpha = 0.8) +
  geom_point(size = 3, color = "#1C5F3F", alpha = 0.9) +
  geom_area(alpha = 0.3, fill = "#90EE90") +
  scale_x_continuous(breaks = seq(0, 16, 2)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  labs(
    title = "Life Table Estimated Marginal Hazard Rate",
    subtitle = "Hazard function over time intervals",
    x = "Time Interval (6-month periods)",
    y = "Hazard Rate"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold", color = "#2C3E50"),
    plot.subtitle = element_text(hjust = 0.5, size = 12, color = "#7F8C8D"),
    axis.title = element_text(size = 12, face = "bold"),
    axis.text = element_text(size = 11),
    panel.grid.major = element_line(color = "grey90", linetype = "dotted"),
    panel.grid.minor = element_blank(),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  )

print(p_hazard_enhanced)

# Variable importance for random forest
m4_with_importance <- ranger(y ~ timeInt + Race + N_Stage + T_Stage + Estrogen_Status + Marital + 
                               Age + Grade + Rat + Tumor_Size + Progesterone_Status, 
                             data = TrainLong, 
                             num.trees = 500,
                             probability = TRUE, 
                             splitrule = "hellinger",
                             importance = "impurity")

var_importance <- importance(m4_with_importance)
var_imp_df <- data.frame(
  Variable = names(var_importance),
  Importance = as.numeric(var_importance),
  stringsAsFactors = FALSE
)

var_imp_df <- var_imp_df[order(var_imp_df$Importance, decreasing = TRUE), ]
var_imp_df$Category <- ifelse(var_imp_df$Importance > median(var_imp_df$Importance), 
                              "Important", "Less Important")

p_var_importance <- ggplot(var_imp_df, aes(x = reorder(Variable, Importance), 
                                           y = Importance, 
                                           fill = Category)) +
  geom_col(width = 0.7, alpha = 0.8) +
  geom_text(aes(label = round(Importance, 3)), 
            hjust = -0.1, size = 3.5, fontface = "bold") +
  coord_flip() +
  scale_fill_manual(values = c("Important" = "#2E8B57", "Less Important" = "#CD853F")) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.x = element_line(color = "grey90", linetype = "dashed"),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.title = element_text(size = 12, face = "bold"),
    legend.position = "bottom",
    legend.title = element_text(face = "bold")
  ) +
  labs(
    title = "Random Forest Variable Importance",
    subtitle = "Ranking of Predictive Features",
    x = "Variables",
    y = "Importance Score",
    fill = "Importance Level"
  )

print(p_var_importance)
####################################################################################################


# =====================================================================
# 3. ENHANCED MODEL COMPARISON PLOTS
# =====================================================================

# Custom theme for all plots
custom_theme <- function() {
  theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold", color = "#2C3E50"),
      plot.subtitle = element_text(hjust = 0.5, size = 11, color = "#7F8C8D"),
      axis.title = element_text(size = 11, face = "bold"),
      axis.text = element_text(size = 10),
      panel.grid.major = element_line(color = "grey90", linetype = "dotted"),
      panel.grid.minor = element_blank(),
      legend.position = "bottom",
      legend.title = element_text(face = "bold"),
      strip.text = element_text(face = "bold")
    )
}

# Enhanced C-Index plot
df_cindex_enhanced <- data.frame(
  Model = factor(model_names, levels = model_names),
  C_Index = as.numeric(cindex_results[1, ])
)

p1_enhanced <- ggplot(df_cindex_enhanced, aes(x = Model, y = C_Index, fill = Model)) +
  geom_col(width = 0.6, alpha = 0.9) +
  geom_text(aes(label = sprintf("%.3f", C_Index)), 
            vjust = -0.5, size = 4, fontface = "bold", color = "#2C3E50") +
  scale_fill_viridis_d(option = "plasma", begin = 0.2, end = 0.8) +
  scale_y_continuous(limits = c(0, max(df_cindex_enhanced$C_Index) * 1.15)) +
  custom_theme() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    title = "C-Index Performance",
    subtitle = "Concordance Index by Model",
    y = "C-Index",
    x = ""
  ) +
  guides(fill = "none")

# Enhanced AUC plot
df_auc_enhanced <- data.frame(
  Model = factor(model_names, levels = model_names),
  AUC = as.numeric(auc_results[1, ])
)

p2_enhanced <- ggplot(df_auc_enhanced, aes(x = Model, y = AUC, fill = Model)) +
  geom_col(width = 0.6, alpha = 0.9) +
  geom_text(aes(label = sprintf("%.3f", AUC)), 
            vjust = -0.5, size = 4, fontface = "bold", color = "#2C3E50") +
  scale_fill_viridis_d(option = "viridis", begin = 0.2, end = 0.8) +
  scale_y_continuous(limits = c(0, max(df_auc_enhanced$AUC) * 1.15)) +
  custom_theme() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    title = "AUC Performance",
    subtitle = "Area Under the ROC Curve",
    y = "AUC",
    x = ""
  ) +
  guides(fill = "none")

# Enhanced Brier Score plot
df_brier_enhanced <- data.frame(
  Model = factor(model_names, levels = model_names),
  Brier = as.numeric(brier_results[1, ])
)

p3_enhanced <- ggplot(df_brier_enhanced, aes(x = Model, y = Brier, fill = Model)) +
  geom_col(width = 0.6, alpha = 0.9) +
  geom_text(aes(label = sprintf("%.4f", Brier)), 
            vjust = -0.5, size = 4, fontface = "bold", color = "#2C3E50") +
  scale_fill_viridis_d(option = "mako", begin = 0.2, end = 0.8) +
  scale_y_continuous(limits = c(0, max(df_brier_enhanced$Brier) * 1.15)) +
  custom_theme() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(
    title = "Brier Score Performance",
    subtitle = "Lower Values Indicate Better Performance",
    y = "Brier Score",
    x = ""
  ) +
  guides(fill = "none")

# Arrange enhanced bar plots
 grid.arrange(p1_enhanced, p2_enhanced, p3_enhanced, nrow = 1,
             top = textGrob("Model Performance Comparison", 
                            gp = gpar(fontsize = 16, fontface = "bold")))


# ======================================================
# Track OOB error across increasing number of trees
# ======================================================

# Define grid of trees to test
tree_points <- seq(50, 500, by = 50)  # adjust if you want more points
oob_errors <- numeric(length(tree_points))

for (k in seq_along(tree_points)) {
  model_k <- ranger(
    formula              = formula_rsf,
    data                 = TrainLong,
    num.trees            = tree_points[k],
    mtry                 = best$mtry,
    min.node.size        = best$min.node.size,
    sample.fraction      = best$sample.fraction,
    probability          = TRUE,
    splitrule            = "hellinger",
    respect.unordered.factors = "partition",
    seed                 = 123
  )
  oob_errors[k] <- model_k$prediction.error
}

# Put results in a dataframe
df_oob <- data.frame(
  Trees = tree_points,
  OOB_Error = oob_errors
)

# Plot with ggplot2
library(ggplot2)
ggplot(df_oob, aes(x = Trees, y = OOB_Error)) +
  geom_line(color = "#2E86AB", size = 1.2) +
  geom_point(color = "#A23B72", size = 2) +
  labs(title = "OOB Error Curve - Random Survival Forest",
       x = "Number of Trees",
       y = "OOB Error") +
  theme_minimal(base_size = 14) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"))


summary(m3)
