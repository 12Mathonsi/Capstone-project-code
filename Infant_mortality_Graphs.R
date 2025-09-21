# ========================== INFANT MORTALITY LIFE-TABLE HAZARD ==========================
rm(list = ls())

# ---- Libraries ----
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(lubridate)
  library(tidyr)
  library(knitr)
  library(kableExtra)
  library(discSurv)
  library(RColorBrewer)
  library(viridis)
})

options(scipen = 999)

# ====================== 1. LOAD & CLEAN DATA =============================
load("C:/Users/sipho/Downloads/survdat.rdata")
all5y <- dat

cat("Original data dimensions:", paste(dim(all5y), collapse=" x "), "\n")

# ---- Rename & harmonize ----
colnames(all5y)[colnames(all5y) == "bcg"]     <- "BCG_vaccination"
colnames(all5y)[colnames(all5y) == "igaMom"]  <- "mom_engagement_inco"
colnames(all5y)[colnames(all5y) == "educMom"] <- "mom_education"

# ---- Recode categorical vars ----
all5y$eventDeath <- ifelse(all5y$eventDeath %in% c("1","Dead"), 1L, 0L)

all5y$wealthHH <- factor(replace_na(all5y$wealthHH, "Lowest"), 
                         levels = c("Lowest", "Middle", "Highest"))
all5y$BCG_vaccination <- factor(recode(all5y$BCG_vaccination, "Dont know" = "No"),
                                levels = c("No","Yes"))
all5y$mom_engagement_inco <- factor(recode(all5y$mom_engagement_inco, "Dont know" = "Yes"),
                                    levels = c("No","Yes"))
all5y$mom_education <- factor(replace_na(all5y$mom_education, "At least secondary"),
                              levels = c("Primary", "At least secondary"))
all5y$multiplebirth[is.na(all5y$multiplebirth)] <- "Multiple"

# Period grouping
all5y$Period <- cut(
  all5y$period,
  breaks = c(-Inf, 2006, 2011, Inf),
  labels = c("P2002-2006", "P2007-2011", "P2012-2018")
)

# ====================== 2. DISCRETIZE TIME =============================
interval_width <- 6   # 6 months
all5y$Time <- suppressWarnings(as.numeric(all5y$Time))
all5y$Time[is.na(all5y$Time) | all5y$Time <= 0] <- 1

# Cap to 16 intervals (0–96 months)
all5y$team <- pmin(ceiling(all5y$Time / interval_width), 10)

# Event indicator
all5y$cens <- all5y$eventDeath
all5y$cens
# ====================== 3. OVERALL LIFE-TABLE ==========================
overall_lft <- discSurv::lifeTable(
  dataShort   = all5y,
  timeColumn  = "team",
  eventColumn = "cens"
)

lt_output <- overall_lft$Output
lt_output$Interval <- 1:nrow(lt_output)

# Hazard summary table
hazard_summary <- lt_output %>%
  select(Interval, atRisk, events, hazard, S) %>%
  mutate(
    hazard       = round(hazard, 4),
    S            = round(S, 4),
    surv_percent = paste0(round(S * 100, 2), "%")
  ) %>%
  rename(
    "Time Interval" = Interval,
    "At Risk"       = atRisk,
    "Events"        = events,
    "Hazard Rate"   = hazard,
    "Survival Prob" = S,
    "Survival %"    = surv_percent
  )

print(kable(hazard_summary, format = "markdown"))

# ====================== 4. OVERALL HAZARD PLOT ==========================
overall_hazard_plot <- ggplot(lt_output, aes(x = Interval, y = hazard)) +
  geom_area(alpha = 0.3, fill = "black") +
  geom_line(size = 2, color = "black") +
  geom_point(size = 3, color = "black") +
  scale_x_continuous(
    breaks = 1:16,
    labels = paste0(seq(0, 90, 6), "-", seq(6, 96, 6), "m")
  ) +
  labs(title = "Overall Life-Table Hazard",
       subtitle = "Infant & Child Mortality (NUHDSS)",
       x = "Age Interval (months)",
       y = "Hazard") +
  theme_minimal(base_size = 14) +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold", size = 18),
    plot.subtitle = element_text(hjust = 0.5, size = 14),
    panel.border  = element_rect(color = "black", fill = NA, linewidth = 1) # <-- Add box
  )

print(overall_hazard_plot)

# ====================== 5. SUBGROUP HAZARD PLOTS ==========================
create_category_lifetables <- function(data, category_var, category_name) {
  vals <- droplevels(as.factor(data[[category_var]]))
  hazard_data <- data.frame()
  
  for (cat in levels(vals)) {
    subset_data <- data[vals == cat, , drop = FALSE]
    if (nrow(subset_data) <= 10) next
    
    lt <- try(
      discSurv::lifeTable(
        dataShort   = subset_data,
        timeColumn  = "team",
        eventColumn = "cens"
      ),
      silent = TRUE
    )
    if (inherits(lt, "try-error") || is.null(lt$Output)) next
    out <- lt$Output
    
    hazard_data <- rbind(
      hazard_data,
      data.frame(
        Time_Interval = 1:nrow(out),
        Hazard        = out$hazard,
        Category      = as.character(cat),
        Category_Type = category_name
      )
    )
  }
  hazard_data
}

plot_hazard_by_group <- function(hazard_data, group_name, legend_name, colors) {
  ggplot(hazard_data, aes(x = Time_Interval, y = Hazard, color = Category)) +
    geom_line(size = 2, alpha = 0.9) +
    geom_point(size = 3, alpha = 0.8) +
    scale_color_manual(values = colors) +
    labs(title = paste("Life-table Hazard by", group_name),
         x = "Time Interval (6-month periods)", 
         y = "Hazard",
         color = legend_name) +
    theme_minimal(base_size = 14) +
    theme(
      axis.title = element_text(size = 20, face = "bold"),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 18, color = "#2C3E50"),
      plot.subtitle = element_text(hjust = 0.5, size = 12, color = "#34495E"),
      legend.title = element_text(face = "bold", size = 20, color = "#2C3E50"),
      legend.text  = element_text(size = 19, color = "#2C3E50"),
      panel.grid.major = element_line(color = "#BDC3C7", size = 0.4, linetype = "dashed"),
      panel.grid.minor = element_line(color = "#ECF0F1", size = 0.2),
      panel.background = element_rect(fill = "#FEFEFE"),
      plot.background = element_rect(fill = "white", color = NA)
    )
}

# ---- Subgroups ----
bcg_results     <- create_category_lifetables(all5y, "BCG_vaccination", "BCG Vaccination")
edu_results     <- create_category_lifetables(all5y, "mom_education", "Mother's Education")
gender_results  <- create_category_lifetables(all5y, "genderChild", "Child's Gender")
slum_results    <- create_category_lifetables(all5y, "slumarea", "Slum Area")
marital_results <- create_category_lifetables(all5y, "momMaritalstatus", "Marital Status")
Period_results  <- create_category_lifetables(all5y, "Period", "Period")
multi_results    <- create_category_lifetables(all5y, "multiplebirth", "Multiple Births")
income_results   <- create_category_lifetables(all5y, "mom_engagement_inco", "Maternal Income Engagement")

# ---- Plot Hazards ----
if (nrow(Period_results) > 0) 
  print(plot_hazard_by_group(Period_results, "Period", "Period", c("#8E44AD","#16A085","#E67E22")))

if (nrow(bcg_results) > 0) 
  print(plot_hazard_by_group(bcg_results, "BCG Vaccination", "BCG", c("#E74C3C","#27AE60")))

if (nrow(edu_results) > 0) 
  print(plot_hazard_by_group(edu_results, "Mother's Education", "Education", c("#3498DB","#E67E22")))

if (nrow(gender_results) > 0) 
  print(plot_hazard_by_group(gender_results, "Child's Gender", "Gender", c("#9B59B6","#1ABC9C")))

if (nrow(slum_results) > 0) 
  print(plot_hazard_by_group(slum_results, "Slum Area", "Slum Area", c("#F39C12","#2ECC71")))

if (nrow(marital_results) > 0) 
  print(plot_hazard_by_group(marital_results, "Mother's Marital Status", "Marital", c("#8E44AD","#16A085","#E67E22")))

if (nrow(multi_results) > 0) 
  print(plot_hazard_by_group(multi_results, "Multiple Births", "Multiple Births", c("#FF6B6B","#4ECDC4")))
if (nrow(income_results) > 0) 
  print(plot_hazard_by_group(income_results, "Maternal Income Engagement", "Income Engagement", c("#1ABC9C","#E67E22")))
