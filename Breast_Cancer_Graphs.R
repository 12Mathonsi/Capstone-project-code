# ========================== LIFE-TABLE SURVIVAL ANALYSIS (discSurv: fixed for your version) ==========================
rm(list = ls())

# Load Required Libraries
library(readxl)
library(survival)
library(dplyr)
library(ggplot2)
library(gridExtra)
library(table1)
library(scales)
library(knitr)
library(kableExtra)
library(RColorBrewer)
library(tidyr)
library(discSurv)
library(survminer)
library(viridis)

options(scipen = 999)

# ====================== 1. DATA LOADING AND PREPARATION ==================================
cat("Loading Breast Cancer Dataset for Life-time Table Analysis...\n")
bc_data <- read_excel("Data_sets/Breastcancerdata.xlsx")

colnames(bc_data) <- c(
  "Age", "Race", "Marital.Status", "T.Stage", "N.Stage", "X6th.Stage",
  "differentiate", "Grade", "A.Stage", "Tumor.Size", "Estrogen.Status",
  "Progesterone.Status", "Regional.Node.Examined", "Reginol.Node.Positive",
  "Survival.Months", "Status"
)

# ================= 2. DERIVED VARIABLES ============================
bc_data <- bc_data %>%
  mutate(
    status_binary = ifelse(Status == "Dead", 1L, 0L),
    Node.Ratio = ifelse(Regional.Node.Examined > 0,
                        Reginol.Node.Positive / Regional.Node.Examined, 0),
    Age.Group = cut(Age, breaks = c(0, 50, 65, Inf),
                    labels = c("≤50", "51–65", ">65"), include.lowest = TRUE),
    Tumor.Size.Category = cut(Tumor.Size, breaks = c(0, 20, 50, Inf),
                              labels = c("≤20mm", "21–50mm", ">50mm"), include.lowest = TRUE)
  )

# ============= 3. CLEANING AND FILTERING ============================
bc_clean <- bc_data %>%
  filter(
    !is.na(Survival.Months), Survival.Months > 0,
    !is.na(Status), !is.na(Age), !is.na(Tumor.Size),
    Regional.Node.Examined >= Reginol.Node.Positive
  )

# ================= 4. DISCRETE TIME INTERVALS ============================
create_discrete_intervals <- function(survival_months) {
  intervals <- cut(
    survival_months,
    breaks = c(0, 6, 12, 18, 24, 30, 36, 42, 48, 54, 60, 66, 72, 78, 84, 90, 96, Inf),
    labels = 1:17,
    include.lowest = TRUE,
    right = FALSE
  )
  as.integer(as.character(intervals))
}

bc_discrete <- bc_clean %>%
  mutate(
    discrete_time   = create_discrete_intervals(Survival.Months),
    event_indicator = status_binary
  ) %>%
  filter(!is.na(discrete_time)) %>%
  mutate(
    discrete_time   = as.integer(discrete_time),
    event_indicator = as.integer(event_indicator)
  )


# Convert categoricals
factor_vars <- c("Race", "Marital.Status", "T.Stage", "N.Stage", "X6th.Stage",
                 "Grade", "A.Stage", "Estrogen.Status", "Progesterone.Status", "Age.Group")
for (v in factor_vars) {
  if (v %in% names(bc_discrete)) {
    bc_discrete[[v]] <- droplevels(as.factor(bc_discrete[[v]]))
  }
}
bc_discrete <- as.data.frame(bc_discrete)

cat("Data prepared for life table analysis:\n")
cat("- Total observations:", nrow(bc_discrete), "\n")
cat("- Events (deaths):", sum(bc_discrete$event_indicator, na.rm = TRUE), "\n")
cat("- Time intervals: 1-16 (representing 6-month periods)\n\n")

# ================= 5. OVERALL LIFE-TABLE SURVIVAL ESTIMATION ============================
cat("=== OVERALL LIFE-TIME TABLE SURVIVAL ESTIMATION ===\n")

overall_lifetable <- discSurv::lifeTable(
  dataShort   = bc_discrete,
  timeColumn  = "discrete_time",
  eventColumn = "event_indicator"
)

lt_output <- overall_lifetable$Output
lt_output$Time_Period <- rownames(lt_output)  # use interval labels

# Life table summary
lifetable_summary <- lt_output %>%
  dplyr::select(Time_Period, atRisk, events, hazard, S) %>%
  dplyr::mutate(
    hazard       = round(hazard, 4),
    S            = round(S, 4),
    surv_percent = paste0(round(S * 100, 2), "%")
  ) %>%
  dplyr::rename(
    "Time Period"   = Time_Period,
    "At Risk"       = atRisk,
    "Events"        = events,
    "Hazard Rate"   = hazard,
    "Survival Prob" = S,
    "Survival %"    = surv_percent
  )

print(kable(lifetable_summary, format = "markdown", digits = 4))

# Survival plot
overall_survival_plot <- ggplot(lt_output, aes(x = seq_len(nrow(lt_output)), y = S)) +
  geom_step(size = 1.5, color = "#2E86AB") +
  geom_point(size = 2, color = "#A23B72") +
  labs(title = "Overall Life-Table Survival Estimation",
       subtitle = "Breast Cancer Patients",
       x = "Time Interval", y = "Survival Probability") +
  scale_y_continuous(limits = c(0.75, 1), labels = scales::percent_format()) +
  theme_minimal()
print(overall_survival_plot)

# Hazard plot
overall_hazard_plot <- ggplot(lt_output, aes(x = seq_len(nrow(lt_output)), y = hazard)) +
  geom_line(size = 1.5, color = "#1F78B4") +
  geom_point(size = 2.5, color = "#A23B72") +
  labs(title = "Overall Hazard Rate Over Time",
       subtitle = "Life-Table Estimated Hazard",
       x = "Time Interval", y = "Hazard Rate") +
  theme_minimal()
print(overall_hazard_plot)

# ================== 6B. HAZARD PLOTS BY CATEGORY ==================
# ================== FUNCTION: CREATE LIFE TABLES BY CATEGORY ==================
create_category_lifetables <- function(data, category_var, category_name) {
  vals <- droplevels(as.factor(data[[category_var]]))
  survival_data <- data.frame()
  hazard_data   <- data.frame()
  
  for (cat in levels(vals)) {
    subset_data <- data[vals == cat, , drop = FALSE]
    if (nrow(subset_data) <= 10) next
    
    lt <- try(
      discSurv::lifeTable(
        dataShort   = subset_data,
        timeColumn  = "discrete_time",
        eventColumn = "event_indicator"
      ),
      silent = TRUE
    )
    if (inherits(lt, "try-error") || is.null(lt$Output)) next
    out <- lt$Output
    if (!all(c("S","hazard") %in% names(out))) next
    
    k <- nrow(out)
    
    survival_data <- rbind(
      survival_data,
      data.frame(
        Time_Interval = seq_len(k),
        Survival      = out$S,
        Category      = as.character(cat),
        Category_Type = category_name
      )
    )
    hazard_data <- rbind(
      hazard_data,
      data.frame(
        Time_Interval = seq_len(k),
        Hazard        = out$hazard,
        Category      = as.character(cat),
        Category_Type = category_name
      )
    )
  }
  
  list(survival_data = survival_data, hazard_data = hazard_data)
}





# AGE GROUP
age_results <- create_category_lifetables(bc_discrete, "Age.Group", "Age Group")
if (nrow(age_results$hazard_data) > 0) {
  age_hazard_plot <- ggplot(age_results$hazard_data,
                            aes(x = Time_Interval, y = Hazard, color = Category)) +
    geom_line(size = 1.2) + geom_point(size = 1.5) +
    labs(title = "Life-Table Hazard by Age Group",
         x = "Time Interval (6-month periods)", y = "Hazard Rate",
         color = "Age Group") +
    scale_color_viridis_d() + theme_minimal()
  print(age_hazard_plot)
}

# T STAGE
tstage_results <- create_category_lifetables(bc_discrete, "T.Stage", "T Stage")
if (nrow(tstage_results$hazard_data) > 0) {
  tstage_hazard_plot <- ggplot(tstage_results$hazard_data,
                               aes(x = Time_Interval, y = Hazard, color = Category)) +
    geom_line(size = 1.2) + geom_point(size = 1.5) +
    labs(title = "Life-Table Hazard by T Stage",
         x = "Time Interval (6-month periods)", y = "Hazard Rate",
         color = "T Stage") +
    scale_color_brewer(type = "qual", palette = "Set2") + theme_minimal()
  print(tstage_hazard_plot)
}

# GRADE
grade_results <- create_category_lifetables(bc_discrete, "Grade", "Grade")
if (nrow(grade_results$hazard_data) > 0) {
  grade_hazard_plot <- ggplot(grade_results$hazard_data,
                              aes(x = Time_Interval, y = Hazard, color = Category)) +
    geom_line(size = 1.2) + geom_point(size = 1.5) +
    labs(title = "Life-Table Hazard by Histologic Grade",
         x = "Time Interval (6-month periods)", y = "Hazard Rate",
         color = "Grade") +
    scale_color_brewer(type = "seq", palette = "Reds") + theme_minimal()
  print(grade_hazard_plot)
}

# ESTROGEN STATUS
estrogen_results <- create_category_lifetables(bc_discrete, "Estrogen.Status", "Estrogen Status")
if (nrow(estrogen_results$hazard_data) > 0) {
  estrogen_hazard_plot <- ggplot(estrogen_results$hazard_data,
                                 aes(x = Time_Interval, y = Hazard, color = Category)) +
    geom_line(size = 1.2) + geom_point(size = 1.5) +
    labs(title = "Life-Table Hazard by Estrogen Receptor Status",
         x = "Time Interval (6-month periods)", y = "Hazard Rate",
         color = "ER Status") +
    scale_color_manual(values = c("#E31A1C", "#1F78B4")) + theme_minimal()
  print(estrogen_hazard_plot)
}

# Example: Age Group
age_results <- create_category_lifetables(bc_discrete, "Age.Group", "Age Group")
if (nrow(age_results$survival_data) > 0) {
  age_survival_plot <- ggplot(age_results$survival_data,
                              aes(x = Time_Interval, y = Survival, color = Category)) +
    geom_step(size = 1.2) + geom_point(size = 1.5) +
    labs(title = "Life-Table Survival by Age Group",
         x = "Time Interval", y = "Survival Probability",
         color = "Age Group") +
    scale_y_continuous(limits = c(0.75, 1), labels = scales::percent_format()) +
    scale_color_viridis_d() + theme_minimal()
  print(age_survival_plot)
}

# ================== HAZARD PLOTS FOR RACE, T STAGE, PROGESTERONE ==================

# RACE
race_results <- create_category_lifetables(bc_discrete, "Race", "Race")
if (nrow(race_results$hazard_data) > 0) {
  race_hazard_plot <- ggplot(race_results$hazard_data,
                             aes(x = Time_Interval, y = Hazard, color = Category)) +
    geom_line(size = 1.2) + geom_point(size = 1.5) +
    labs(title = "Life-Table Hazard by Race",
         x = "Time Interval (6-month periods)", y = "Hazard Rate",
         color = "Race") +
    scale_color_brewer(type = "qual", palette = "Dark2") +
    theme_minimal()
  print(race_hazard_plot)
}

# N STAGE
tstage_results <- create_category_lifetables(bc_discrete, "N.Stage", "N Stage")
if (nrow(tstage_results$hazard_data) > 0) {
  tstage_hazard_plot <- ggplot(tstage_results$hazard_data,
                               aes(x = Time_Interval, y = Hazard, color = Category)) +
    geom_line(size = 1.2) + geom_point(size = 1.5) +
    labs(title = "Life-Table Hazard by N Stage",
         x = "Time Interval (6-month periods)", y = "Hazard Rate",
         color = "N Stage") +
    scale_color_brewer(type = "qual", palette = "Set2") +
    theme_minimal()
  print(tstage_hazard_plot)
}

# PROGESTERONE STATUS
prog_results <- create_category_lifetables(bc_discrete, "Progesterone.Status", "Progesterone Status")
if (nrow(prog_results$hazard_data) > 0) {
  prog_hazard_plot <- ggplot(prog_results$hazard_data,
                             aes(x = Time_Interval, y = Hazard, color = Category)) +
    geom_line(size = 1.2) + geom_point(size = 1.5) +
    labs(title = "Life-Table Hazard by Progesterone Status",
         x = "Time Interval (6-month periods)", y = "Hazard Rate",
         color = "PR Status") +
    scale_color_manual(values = c("#FF7F00", "#377EB8")) +
    theme_minimal()
  print(prog_hazard_plot)
}




# ================== OVERALL HAZARD PLOT (WHOLE DATA) ==================

overall_hazard_plot <- ggplot(lt_output, aes(x = seq_len(nrow(lt_output)), y = hazard)) +
  geom_line(size = 1.4) +
  geom_point(size = 2.5, color = "darkgreen") +
  labs(title = "Life-Table Hazard (Overall)",
       subtitle = "Breast Cancer Patients",
       x = "Time Interval (6-month periods)", 
       y = "Hazard Rate") +
  scale_x_continuous(
    breaks = seq_len(nrow(lt_output)),
    labels = paste0((seq_len(nrow(lt_output))-1)*6, "-", seq_len(nrow(lt_output))*6)
  ) +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
        plot.subtitle = element_text(hjust = 0.5, size = 12),
        axis.text.x = element_text(angle = 45, hjust = 1))

print(overall_hazard_plot)



# ================= 7. SUMMARY STATISTICS ============================
if("S" %in% names(lt_output)) {
  if(nrow(lt_output) >= 2)  cat("1-year survival:", round(lt_output$S[2]  * 100, 1), "%\n")
  if(nrow(lt_output) >= 4)  cat("2-year survival:", round(lt_output$S[4]  * 100, 1), "%\n")
  if(nrow(lt_output) >= 6)  cat("3-year survival:", round(lt_output$S[6]  * 100, 1), "%\n")
  if(nrow(lt_output) >= 10) cat("5-year survival:", round(lt_output$S[10] * 100, 1), "%\n")
  
  median_survival_interval <- which(lt_output$S <= 0.5)[1]
  if(!is.na(median_survival_interval)) {
    cat("Median survival time: ~", median_survival_interval * 6, "months\n")
  } else {
    cat("Median survival time: not reached (> 50% alive)\n")
  }
}

cat("\n=== ANALYSIS COMPLETE ===\n")

