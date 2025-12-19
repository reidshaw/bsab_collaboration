################################################################################
# GAUSSIAN MIXTURE MODEL WITH SURVIVAL ANALYSIS
# Complete Analysis: CRS, ICANS, Response, and Progression-Free Survival
#
# This script extends the GMM analysis to include survival outcomes
################################################################################

library(mclust)
library(tidyverse)
library(GGally)
library(pheatmap)
library(readxl)
library(survival)
library(survminer)

cat("==================================================================\n")
cat("GMM ANALYSIS WITH SURVIVAL OUTCOMES\n")
cat("==================================================================\n\n")

# =============================================================================
# LOAD AND PREPARE DATA
# =============================================================================

cat("STEP 1: Loading data...\n")

# Load Excel file
full_data <- read_excel("CRS risk project data template.xlsx", skip = 1)

# Extract data dictionary
data_dictionary <- full_data[1, ] |>
  pivot_longer(cols = everything(), names_to = "Variable", values_to = "Description") |>
  mutate(Variable_Number = row_number()) |>
  select(Variable_Number, Variable, Description)

# Extract patient data
df_clean <- full_data[-1, ]

cat("✓ Loaded", nrow(df_clean), "patients\n\n")

# =============================================================================
# SELECT VARIABLES
# =============================================================================

cat("STEP 2: Selecting variables...\n")

# Pre-infusion predictors
pre_infusion_vars <- c(
  "Age at bispecific antibody start",
  "Weight (kg) on C1D1 or within 7 days prior to bispecific start",
  "ECOG performance status at time of bispecific start",
  "Ratio of LDH/Upper Limit of normal  at time of bispecific start",
  "Number of extranodal sites at time of bispecific start",
  "IPI Score at time of initial diagnosis of aggressive lymphoma...127",
  "Number of Cycles of first line treatment given",
  "Absolute monocyte count (AMC) on C1D1 or within 7 days prior to bispecific start",
  "Albumin level on C1D1 or within 7 days prior to bispecific start",
  "CD3 count on C1D1 or within 7 days prior to bispecific start",
  "CD4 count on C1D1 or within 7 days prior to bispecific start",
  "CD8 count on C1D1 or within 7 days prior to bispecific start",
  "ALC on 1st dose of bispecific",
  "C-reactive protein (CRP) level on C1D1 or within 7 days prior to bispecific start",
  "Fibrinogen level on C1D1 or within 7 days prior to bispecific start",
  "D-dimer level on C1D1 or within 7 days prior to bispecific start"
)

short_names <- c("Age", "Weight", "ECOG", "LDH_ratio", "N_extranodal", "IPI_score",
                 "N_cycles_1st_line", "AMC", "Albumin", "CD3", "CD4", "CD8",
                 "ALC", "CRP", "Fibrinogen", "D_dimer")

# Outcome variables
outcome_vars <- c(
  "Record ID",
  "Max grade CRS",
  "Max grade ICANS",
  "Best response  to bispecific",
  "Did the patient have progressive disease after starting bispecific?",
  "If yes, what was the date of progression?...212",
  "Date of first dose of Epco or Obinutuzumab (for Glofit patients)",
  "Date of last known follow-up"
)

cat("✓ Selected", length(pre_infusion_vars), "predictors\n")
cat("✓ Selected outcome variables including survival\n\n")

# =============================================================================
# EXTRACT AND CLEAN DATA
# =============================================================================

cat("STEP 3: Extracting data...\n")

gmm_data_raw <- df_clean |>
  select(all_of(pre_infusion_vars)) |>
  mutate(across(everything(), as.numeric))
colnames(gmm_data_raw) <- short_names

outcomes_raw <- df_clean |>
  select(all_of(outcome_vars)) |>
  rename(
    Patient_ID = `Record ID`,
    CRS_grade = `Max grade CRS`,
    ICANS_grade = `Max grade ICANS`,
    Best_response = `Best response  to bispecific`,
    Had_progression = `Did the patient have progressive disease after starting bispecific?`,
    Progression_date = `If yes, what was the date of progression?...212`,
    Treatment_start_date = `Date of first dose of Epco or Obinutuzumab (for Glofit patients)`,
    Last_followup_date = `Date of last known follow-up`
  )

# Clean data
complete_rows <- complete.cases(gmm_data_raw)
gmm_data <- gmm_data_raw[complete_rows, ]
outcomes <- outcomes_raw[complete_rows, ]

cat("✓ Complete cases:", nrow(gmm_data), "\n\n")

# =============================================================================
# FIT GMM
# =============================================================================

cat("STEP 4: Fitting GMM...\n")

gmm_data_scaled <- scale(gmm_data)
gmm_fit <- Mclust(gmm_data_scaled, G = 2:6)

cat("✓ Best model:", gmm_fit$G, "clusters,", gmm_fit$modelName, "\n\n")

# =============================================================================
# EXTRACT RESULTS
# =============================================================================

cat("STEP 5: Extracting cluster assignments...\n")

results_df <- gmm_data |>
  mutate(
    Patient_ID = outcomes$Patient_ID,
    Cluster = gmm_fit$classification,
    Uncertainty = gmm_fit$uncertainty
  ) |>
  select(Patient_ID, Cluster, Uncertainty, everything()) |>
  left_join(outcomes |> select(-Patient_ID), by = character())

cat("✓ Cluster assignments extracted\n\n")

# =============================================================================
# CALCULATE PFS
# =============================================================================

cat("STEP 6: Calculating progression-free survival...\n")

# Calculate PFS from dates
# If Had_progression = 1, event = 1 and time = date difference
# If Had_progression = 0, event = 0 and time = last follow-up - start date

results_df <- results_df |>
  mutate(
    # Convert dates
    Treatment_start = as.Date(Treatment_start_date, format = "%m/%d/%Y"),
    Progression_date_clean = as.Date(Progression_date, format = "%m/%d/%Y"),
    Last_followup = as.Date(Last_followup_date, format = "%m/%d/%Y"),
    
    # Calculate PFS
    PFS_event = as.numeric(Had_progression),
    PFS_months = case_when(
      PFS_event == 1 ~ as.numeric(difftime(Progression_date_clean, Treatment_start, units = "days")) / 30.44,
      TRUE ~ as.numeric(difftime(Last_followup, Treatment_start, units = "days")) / 30.44
    ),
    
    # Clean up
    PFS_months = pmax(PFS_months, 0.1, na.rm = TRUE),  # Minimum 0.1 months
    PFS_months = round(PFS_months, 1)
  )

# If dates are missing, you may need to use alternative calculations
# Check for missing PFS data
n_missing_pfs <- sum(is.na(results_df$PFS_months) | is.na(results_df$PFS_event))

if (n_missing_pfs > nrow(results_df) * 0.5) {
  cat("⚠ WARNING: Many patients missing PFS data (", n_missing_pfs, "/", nrow(results_df), ")\n")
  cat("  PFS analysis may not be reliable.\n")
  cat("  Consider:\n")
  cat("    1. Checking date formats in Excel file\n")
  cat("    2. Using alternative PFS calculation methods\n")
  cat("    3. Manually entering PFS data if available\n\n")
}

# Remove rows with missing PFS
results_complete <- results_df |>
  filter(!is.na(PFS_months), !is.na(PFS_event))

if (nrow(results_complete) >= 10) {
  cat("✓ PFS calculated for", nrow(results_complete), "patients\n\n")
} else {
  cat("✗ Insufficient PFS data for survival analysis\n")
  cat("  Continuing with other outcome analyses...\n\n")
}

# =============================================================================
# OUTCOME ANALYSIS: CRS
# =============================================================================

cat("OUTCOME ANALYSIS: CRS\n")
cat("=====================\n")

results_df <- results_df |>
  mutate(CRS_grade_num = as.numeric(CRS_grade))

if (sum(!is.na(results_df$CRS_grade_num)) >= gmm_fit$G) {
  crs_summary <- results_df |>
    filter(!is.na(CRS_grade_num)) |>
    group_by(Cluster) |>
    summarise(
      N = n(),
      Mean_CRS = round(mean(CRS_grade_num), 2),
      Pct_Severe_CRS = round(sum(CRS_grade_num >= 3) / n() * 100, 1)
    )
  
  print(crs_summary, n = Inf)
  
  kw_crs <- kruskal.test(CRS_grade_num ~ Cluster, data = results_df)
  cat("\nKruskal-Wallis p-value:", format.pval(kw_crs$p.value, digits = 3), "\n\n")
}

# =============================================================================
# OUTCOME ANALYSIS: ICANS
# =============================================================================

cat("OUTCOME ANALYSIS: ICANS\n")
cat("=======================\n")

results_df <- results_df |>
  mutate(ICANS_grade_num = as.numeric(ICANS_grade))

if (sum(!is.na(results_df$ICANS_grade_num)) >= gmm_fit$G) {
  icans_summary <- results_df |>
    filter(!is.na(ICANS_grade_num)) |>
    group_by(Cluster) |>
    summarise(
      N = n(),
      Mean_ICANS = round(mean(ICANS_grade_num), 2),
      Pct_Severe_ICANS = round(sum(ICANS_grade_num >= 3) / n() * 100, 1)
    )
  
  print(icans_summary, n = Inf)
  
  kw_icans <- kruskal.test(ICANS_grade_num ~ Cluster, data = results_df)
  cat("\nKruskal-Wallis p-value:", format.pval(kw_icans$p.value, digits = 3), "\n\n")
}

# =============================================================================
# OUTCOME ANALYSIS: RESPONSE
# =============================================================================

cat("OUTCOME ANALYSIS: RESPONSE\n")
cat("==========================\n")

results_df <- results_df |>
  mutate(
    Response_clean = str_trim(as.character(Best_response)),
    Response_category = case_when(
      str_detect(Response_clean, regex("CR|Complete", ignore_case = TRUE)) ~ "CR",
      str_detect(Response_clean, regex("PR|Partial", ignore_case = TRUE)) ~ "PR",
      str_detect(Response_clean, regex("SD|Stable", ignore_case = TRUE)) ~ "SD",
      str_detect(Response_clean, regex("PD|Progress", ignore_case = TRUE)) ~ "PD",
      TRUE ~ as.character(Response_clean)
    ),
    ORR = ifelse(Response_category %in% c("CR", "PR"), 1, 0)
  )

if (sum(!is.na(results_df$Response_category)) >= gmm_fit$G) {
  response_summary <- results_df |>
    filter(!is.na(Response_category)) |>
    group_by(Cluster) |>
    summarise(
      N = n(),
      ORR = round(sum(Response_category %in% c("CR", "PR")) / n() * 100, 1),
      CR_Rate = round(sum(Response_category == "CR") / n() * 100, 1)
    )
  
  print(response_summary, n = Inf)
  cat("\n")
}

# =============================================================================
# SURVIVAL ANALYSIS: PFS
# =============================================================================

if (nrow(results_complete) >= 10) {
  
  cat("SURVIVAL ANALYSIS: PROGRESSION-FREE SURVIVAL\n")
  cat("=============================================\n\n")
  
  # Kaplan-Meier analysis
  surv_obj <- Surv(time = results_complete$PFS_months, 
                   event = results_complete$PFS_event)
  km_fit <- survfit(surv_obj ~ Cluster, data = results_complete)
  
  cat("Kaplan-Meier estimates:\n")
  print(km_fit)
  cat("\n")
  
  # Log-rank test
  logrank_test <- survdiff(surv_obj ~ Cluster, data = results_complete)
  cat("Log-rank test p-value:", format.pval(logrank_test$pvalue, digits = 3), "\n\n")
  
  # Plot Kaplan-Meier curves
  cat("Creating Kaplan-Meier plot...\n")
  km_plot <- ggsurvplot(
    km_fit,
    data = results_complete,
    pval = TRUE,
    conf.int = TRUE,
    risk.table = TRUE,
    risk.table.height = 0.3,
    ggtheme = theme_minimal(),
    title = "Progression-Free Survival by Cluster",
    xlab = "Time (months)",
    ylab = "Progression-Free Survival",
    legend.title = "Cluster"
  )
  print(km_plot)
  
  # Cox proportional hazards
  cat("\nCox regression:\n")
  cox_fit <- coxph(surv_obj ~ factor(Cluster), data = results_complete)
  print(summary(cox_fit))
  cat("\n")
  
  # Save survival summary
  pfs_summary <- results_complete |>
    group_by(Cluster) |>
    summarise(
      N = n(),
      Events = sum(PFS_event),
      Event_Rate = round(mean(PFS_event) * 100, 1),
      Median_PFS = round(median(PFS_months[PFS_event == 1]), 1)
    )
  
  write_csv(pfs_summary, "pfs_by_cluster.csv")
  cat("✓ PFS summary saved\n\n")
}

# =============================================================================
# EXPORT RESULTS
# =============================================================================

cat("EXPORTING RESULTS\n")
cat("=================\n")

write_csv(results_df, "gmm_results_with_all_outcomes.csv")
cat("✓ Complete results saved to: gmm_results_with_all_outcomes.csv\n")

if (exists("crs_summary")) {
  write_csv(crs_summary, "crs_by_cluster.csv")
  cat("✓ CRS summary saved\n")
}

if (exists("icans_summary")) {
  write_csv(icans_summary, "icans_by_cluster.csv")
  cat("✓ ICANS summary saved\n")
}

if (exists("response_summary")) {
  write_csv(response_summary, "response_by_cluster.csv")
  cat("✓ Response summary saved\n")
}

cat("\n==================================================================\n")
cat("ANALYSIS COMPLETE\n")
cat("==================================================================\n")
