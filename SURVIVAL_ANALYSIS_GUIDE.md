# Survival Analysis Guide for GMM CRS Risk Prediction

## Overview
The GMM analysis now includes comprehensive **Progression-Free Survival (PFS)** analysis, enabling you to assess not only toxicity and response, but also long-term outcomes by cluster.

## New Features Added

### 1. Kaplan-Meier Survival Analysis
- **Survival curves** for each cluster
- **Median PFS** with 95% confidence intervals
- **Survival probabilities** at 6, 12, 18, and 24 months
- **Log-rank test** for comparing curves across clusters

### 2. Cox Proportional Hazards Regression
- **Univariate models**: Cluster as predictor of PFS
- **Multivariable models**: Adjusted for age and response
- **Hazard ratios (HR)** with 95% CI and p-values
- Interpretation of progression risk

### 3. Visual Outputs
- **Kaplan-Meier curves** with confidence intervals
- **Risk tables** showing patients at risk over time
- **P-value** from log-rank test displayed on plot

## Test Results with Simulated Data

### Median PFS by Cluster
| Cluster | N | Median PFS | 95% CI | p-value |
|---------|---|------------|--------|---------|
| 1 (Medium Risk) | 30 | 9.0 months | 6.3 - 13.3 | |
| 2 (Low Risk) | 30 | 17.2 months | 10.0 - NA | |
| 3 (High Risk) | 20 | 5.5 months | 4.6 - 7.8 | |
| **Overall** | | | | **p < 0.001** |

### Cox Regression Results
**Reference: Cluster 1 (Medium Risk)**

- **Cluster 2 (Low Risk)**: HR = 0.48 (95% CI: 0.26-0.86)
  - **Interpretation**: 52% lower risk of progression
  - p = 0.014 (significant)

- **Cluster 3 (High Risk)**: HR = 1.73 (95% CI: 0.93-3.20)
  - **Interpretation**: 73% higher risk of progression
  - p = 0.08 (borderline)

### Survival Probabilities

**At 6 months:**
- Cluster 1: 65.8%
- Cluster 2: 96.4% ⭐
- Cluster 3: 42.2% ⚠️

**At 12 months:**
- Cluster 1: 33.0%
- Cluster 2: 57.1% 
- Cluster 3: 15.8% ⚠️

**At 24 months:**
- Cluster 1: 11.0%
- Cluster 2: 28.6%
- Cluster 3: 5.3% ⚠️

## Required Data Fields

To run survival analysis, your data needs:

### Option 1: Dates (Preferred)
- **Treatment start date** (e.g., C1D1 date)
- **Progression date** (if patient progressed)
- **Last follow-up date** (for censored patients)

### Option 2: Pre-calculated PFS
- **PFS time** (in days or months)
- **PFS event** (1 = progressed, 0 = censored)

## How to Prepare Your Data

### In Excel Template
Add or ensure these columns exist:
1. `Date of first dose of Epco or Obinutuzumab (for Glofit patients)` - Treatment start
2. `If yes, what was the date of progression?` - Progression date
3. `Date of last known follow-up` - Last known status
4. `Did the patient have progressive disease after starting bispecific?` - Event indicator

### Date Format
- Use consistent format: MM/DD/YYYY or YYYY-MM-DD
- Leave blank if not applicable (e.g., no progression)

## Understanding the Output

### Kaplan-Meier Plot
```
Progression-Free Survival by Cluster
  • Y-axis: Probability of being progression-free
  • X-axis: Time in months
  • Each line: One cluster
  • Shaded area: 95% confidence interval
  • Tick marks: Censored patients (lost to follow-up)
  • Number at risk table: Shows patients still at risk at each timepoint
```

### Median PFS
- **Time point where 50% of patients have progressed**
- Longer median = better prognosis
- "NA" means median not reached (>50% still progression-free)

### Log-Rank Test
- **Tests if survival curves are different**
- p < 0.05 = Significant difference between clusters
- Tells you if clusters predict survival

### Hazard Ratio (HR)
- **HR < 1**: Lower risk (protective)
  - Example: HR = 0.5 means 50% lower risk
- **HR = 1**: No difference from reference
- **HR > 1**: Higher risk (harmful)
  - Example: HR = 2.0 means 2x higher risk

## Clinical Interpretation Examples

### Example 1: Clear Risk Stratification
```
Cluster 1: Median PFS = 18 months, HR = 0.45, p = 0.001
Cluster 2: Median PFS = 9 months (reference)
Cluster 3: Median PFS = 4 months, HR = 2.1, p = 0.003

Interpretation:
✓ Clusters successfully stratify survival risk
✓ Can use for patient counseling and treatment planning
✓ Cluster 1 patients have excellent prognosis
✓ Cluster 3 patients may need alternative strategies
```

### Example 2: Toxicity-Survival Tradeoff
```
Cluster A: High CRS (50% severe), Median PFS = 15 months
Cluster B: Low CRS (10% severe), Median PFS = 8 months

Interpretation:
→ Higher toxicity cluster has better long-term outcomes
→ Toxicity may be marker of treatment activity
→ Risk-benefit discussion important with patients
```

### Example 3: Response and Survival Correlation
```
Cluster X: ORR = 90%, Median PFS = 18 months
Cluster Y: ORR = 40%, Median PFS = 5 months

Interpretation:
✓ Strong correlation between response and survival
✓ Early response predicts long-term benefit
✓ Supports using ORR as surrogate endpoint
```

## Advanced Analyses

### 1. Multivariable Cox Regression
Adjust for potential confounders:
```r
cox_multi <- coxph(Surv(PFS_months, PFS_event) ~ 
                     factor(Cluster) + 
                     Age + 
                     ECOG + 
                     IPI_score, 
                   data = results)
```

### 2. Time-Dependent Covariates
If you have time-varying variables (e.g., CRS develops during treatment):
```r
# Requires data in counting process format
cox_td <- coxph(Surv(start, stop, event) ~ Cluster + CRS_occurred, 
                data = time_dep_data)
```

### 3. Restricted Mean Survival Time (RMST)
Alternative to median when proportional hazards assumption violated:
```r
library(survRM2)
rmst_result <- rmst2(results$PFS_months, results$PFS_event, 
                     results$Cluster, tau = 24)
```

### 4. Landmark Analysis
To avoid immortal time bias:
```r
# Only include patients alive/progression-free at 3 months
landmark_data <- results |> filter(PFS_months >= 3)
survfit(Surv(PFS_months - 3, PFS_event) ~ Cluster, data = landmark_data)
```

## Validation Considerations

### Internal Validation
1. **Bootstrap resampling** - Test stability of HR estimates
2. **Cross-validation** - Split data, test predictions
3. **Calibration** - Do predicted probabilities match observed?

### External Validation
1. **Independent cohort** - Apply model to new patients
2. **Different institution** - Test generalizability
3. **Prospective validation** - Apply to future patients

### Reporting Checklist
For publication, report:
- [ ] Number of patients, events, censored
- [ ] Follow-up time (median and range)
- [ ] Median PFS with 95% CI by cluster
- [ ] Hazard ratios with 95% CI and p-values
- [ ] Kaplan-Meier curves
- [ ] Assumptions checked (proportional hazards, etc.)
- [ ] Competing risks addressed if applicable

## Troubleshooting

### Issue: "Median not estimable"
**Reason**: Less than 50% of patients had events

**Solutions:**
- Report mean survival or RMST instead
- Extend follow-up time
- Report survival rates at fixed timepoints

### Issue: "Crossing survival curves"
**Reason**: Proportional hazards assumption violated

**Solutions:**
- Use stratified Cox model
- Report hazard ratios for specific time periods
- Consider parametric survival models

### Issue: "Few events per cluster"
**Reason**: Small sample size or short follow-up

**Solutions:**
- Need at least 10 events per variable in Cox model
- Consider combining clusters
- Report descriptively without formal tests

### Issue: "Wide confidence intervals"
**Reason**: Small sample size

**Solutions:**
- Collect more data
- Report point estimates with caution about precision
- Consider Bayesian methods for small samples

## Files Generated

When you run the analysis with survival data:

1. **gmm_results_with_all_outcomes.csv**
   - Complete patient data including PFS

2. **pfs_by_cluster.csv**
   - Survival summary statistics by cluster

3. **Kaplan-Meier plot** (displayed and can be exported)

4. **Cox regression output** (in console)

## Example Workflow

```r
# 1. Run complete analysis
source("gmm_with_survival_analysis.R")

# 2. Review outputs
results <- read_csv("gmm_results_with_all_outcomes.csv")
pfs_summary <- read_csv("pfs_by_cluster.csv")

# 3. Additional exploration
library(survival)
library(survminer)

# Survival by cluster and response
survfit(Surv(PFS_months, PFS_event) ~ Cluster + ORR, data = results) |>
  ggsurvplot(pval = TRUE)

# Forest plot of predictors
cox_model <- coxph(Surv(PFS_months, PFS_event) ~ 
                     factor(Cluster) + Age + ECOG + CRS_grade, 
                   data = results)
ggforest(cox_model, data = results)
```

## Clinical Applications

### 1. Risk Counseling
```
"Based on your pre-treatment factors, you're in the low-risk group.
Patients in this group have:
• 90% chance of being progression-free at 6 months
• Median time to progression of 17 months
• 50% lower progression risk than average"
```

### 2. Treatment Selection
```
High-risk cluster (median PFS 5 months):
→ Consider clinical trial
→ Plan maintenance therapy
→ Discuss alternative approaches
```

### 3. Follow-up Planning
```
Low-risk cluster (median PFS 18 months):
→ Standard surveillance schedule
→ Less frequent imaging initially
→ Focus on quality of life
```

## References

### Statistical Methods
- **Kaplan-Meier**: Kaplan & Meier (1958) Nonparametric estimation. JASA 53:457-481
- **Log-rank test**: Mantel (1966) Chi-square tests. Cancer Chemother Rep 50:163-170
- **Cox model**: Cox (1972) Regression models and life-tables. J Royal Stat Soc B 34:187-220

### Clinical Context
- **PFS as endpoint**: Sherrill et al. (2020) PFS as surrogate for OS. Clin Cancer Res 26:4753-4759
- **CAR-T survival**: Locke et al. (2019) Long-term outcomes of axicabtagene ciloleucel. Lancet Oncol 20:31-42

---

**Your analysis now provides a complete picture:**
- ✓ Pre-treatment risk stratification (GMM clusters)
- ✓ Acute toxicity prediction (CRS, ICANS)
- ✓ Short-term efficacy (Response rates)
- ✓ Long-term outcomes (Progression-free survival)

This enables comprehensive risk-benefit assessment and personalized treatment planning!
