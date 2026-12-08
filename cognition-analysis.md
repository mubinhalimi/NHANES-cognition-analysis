Vascular and mental health risk factors for cognitive performance in
older US adults: NHANES 2011-2014
================
Mubin Halimi
2026-12-08

## Overview

Diabetes, high blood pressure, depression and poor sleep are common in
older adults and are all treatable. This analysis asks whether each one
is linked to worse cognitive performance in a nationally representative
sample of US adults aged 60 and over, after accounting for age, sex,
race and ethnicity, and education.

**Data:** the National Health and Nutrition Examination Survey (NHANES),
2011–2012 and 2013–2014 cycles. In these cycles, NHANES gave
participants aged 60 and over three cognitive tests:

| Test | What it measures | Score range |
|----|----|----|
| CERAD Word Learning (immediate and delayed recall) | Learning and memory | 0–30 immediate, 0–10 delayed |
| Animal Fluency | Verbal fluency and executive function | Animals named in 60 seconds |
| Digit Symbol Substitution Test (DSST) | Processing speed and attention | 0–100 |

**Why survey weights matter:** NHANES deliberately oversamples some
groups (for example, older adults and some racial and ethnic groups), so
the raw sample does not look like the US population. Every estimate
below uses the NHANES sample weights and design variables so that
results describe the US population aged 60 and over and standard errors
are correct.

**Study design:** cross-sectional. Associations here do not show that a
risk factor causes worse cognition.

**Tools:** R, survey, haven, dplyr, ggplot2, knitr.

``` r
library(haven)     
library(survey)
library(dplyr)
library(ggplot2)
library(knitr)

options(survey.lonely.psu = "adjust")

data_dir <- "nhanes_data"   
out_dir  <- "output"        
dir.create(data_dir, showWarnings = FALSE)
dir.create(out_dir,  showWarnings = FALSE)
```

## 1. Download the data

The NHANES files are public and download directly from the CDC website,
so no account or application is needed. Each file is downloaded once and
saved in `nhanes_data/`; later knits reuse the saved copy.

| File | Contents                                                     |
|------|--------------------------------------------------------------|
| DEMO | Demographics, education, survey weights and design variables |
| CFQ  | Cognitive functioning tests                                  |
| DIQ  | Diabetes questionnaire                                       |
| BPQ  | Blood pressure questionnaire                                 |
| DPQ  | Depression screener (PHQ-9)                                  |
| SLQ  | Sleep questionnaire                                          |

``` r
get_nhanes <- function(file, year) {
  path <- file.path(data_dir, paste0(file, ".xpt"))
  if (!file.exists(path)) {
    url <- sprintf("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/%d/DataFiles/%s.xpt", year, file)
    download.file(url, path, mode = "wb", quiet = TRUE)
  }
  # If CDC returns a web page instead of data, stop with a clear message
  if (readChar(path, 1, useBytes = TRUE) == "<") {
    file.remove(path)
    stop("Download of ", file, " returned a web page, not data. Check the URL on the NHANES website.")
  }
  read_xpt(path)
}

load_cycle <- function(suffix, year) {
  files <- c("DEMO", "CFQ", "DIQ", "BPQ", "DPQ", "SLQ")
  tables <- lapply(paste0(files, "_", suffix), get_nhanes, year = year)
  Reduce(function(a, b) left_join(a, b, by = "SEQN"), tables) %>%
    mutate(cycle = paste0(year, "-", year + 1))
}

raw <- bind_rows(load_cycle("G", 2011), load_cycle("H", 2013))
cat(nrow(raw), "NHANES participants of all ages across both cycles\n")
```

    ## 19931 NHANES participants of all ages across both cycles

## 2. Clean and derive variables

NHANES codes “refused” and “don’t know” as numbers (such as 7, 9, 77 and
99). Those are converted to missing before any variable is derived, so
they are never mistaken for real answers. Variable values were drawn
from the NHANES codebooks.

``` r
clean <- raw %>%
  mutate(
    # Survey design: combining two 2-year cycles means halving the 2-year weight
    wt_mec_4yr = WTMEC2YR / 2,

    age = RIDAGEYR,                                   # NHANES top-codes age at 80
    age_group = cut(age, c(59, 69, 79, Inf), labels = c("60-69", "70-79", "80+")),
    sex = factor(RIAGENDR, 1:2, c("Male", "Female")),
    race_eth = factor(case_when(
      RIDRETH3 == 3 ~ "Non-Hispanic White",
      RIDRETH3 == 4 ~ "Non-Hispanic Black",
      RIDRETH3 %in% 1:2 ~ "Hispanic",
      RIDRETH3 == 6 ~ "Non-Hispanic Asian",
      RIDRETH3 == 7 ~ "Other or multiracial"),
      levels = c("Non-Hispanic White", "Non-Hispanic Black", "Hispanic",
                 "Non-Hispanic Asian", "Other or multiracial")),
    education = factor(case_when(
      DMDEDUC2 %in% 1:2 ~ "Less than high school",
      DMDEDUC2 == 3     ~ "High school or GED",
      DMDEDUC2 == 4     ~ "Some college",
      DMDEDUC2 == 5     ~ "College graduate"),
      levels = c("College graduate", "Some college", "High school or GED",
                 "Less than high school")),

    # Risk factors (self-reported diagnosis by a doctor)
    diabetes     = case_when(DIQ010 == 1 ~ "Yes", DIQ010 %in% 2:3 ~ "No"),
    hypertension = case_when(BPQ020 == 1 ~ "Yes", BPQ020 == 2 ~ "No"),

    # Sleep: usual hours on work nights; 77 and 99 are refused or don't know
    sleep_hours = ifelse(SLD010H %in% c(77, 99), NA, SLD010H),
    sleep_cat = factor(case_when(
      sleep_hours <= 5 ~ "5 hours or less",
      sleep_hours <= 8 ~ "6-8 hours",
      sleep_hours >= 9 ~ "9 hours or more"),
      levels = c("6-8 hours", "5 hours or less", "9 hours or more"))
  )

# Depression: PHQ-9 total score (0-27) requires all nine items answered;
# 7 and 9 are refused or don't know
phq_items <- paste0("DPQ0", 1:9, "0")
phq <- as.matrix(clean[phq_items])
phq[phq %in% c(7, 9)] <- NA
clean$phq9 <- rowSums(phq)                       # NA if any item is missing
clean$depression <- ifelse(clean$phq9 >= 10, "Yes", "No")   # standard cut-off for moderate or worse

# Cognitive scores
clean <- clean %>%
  mutate(
    cerad_immediate = CFDCST1 + CFDCST2 + CFDCST3,   # sum of three learning trials, 0-30
    cerad_delayed   = CFDCSR,
    animal_fluency  = CFDAST,
    dsst            = CFDDS
  )
```

### Analytic sample

Inclusion criteria: aged 60 or over, completed all three cognitive
tests, and has a value for every covariate. Each exclusion step is
counted so the sample can be reported in a STROBE-style flow.

``` r
covariates <- c("age", "sex", "race_eth", "education",
                "diabetes", "hypertension", "depression", "sleep_cat")

step1 <- clean$age >= 60
step2 <- step1 & clean$CFASTAT %in% 1 &
         !is.na(clean$cerad_immediate) & !is.na(clean$cerad_delayed) &
         !is.na(clean$animal_fluency) & !is.na(clean$dsst)
step3 <- step2 & complete.cases(clean[covariates])

flow <- data.frame(
  Step = c("NHANES 2011-2014 participants", "Aged 60 or over",
           "Completed all three cognitive tests", "Complete covariate data (analytic sample)"),
  n = c(nrow(clean), sum(step1), sum(step2), sum(step3))
) %>% mutate(Excluded = c(NA, -diff(n)))

kable(flow, caption = "Sample selection")
```

| Step                                      |     n | Excluded |
|:------------------------------------------|------:|---------:|
| NHANES 2011-2014 participants             | 19931 |       NA |
| Aged 60 or over                           |  3632 |    16299 |
| Completed all three cognitive tests       |  2934 |      698 |
| Complete covariate data (analytic sample) |  2853 |       81 |

Sample selection

``` r
clean$in_analysis <- step3
```

``` r
# Where the covariate exclusions came from
clean[step2, covariates] %>%
  summarise(across(everything(), ~ sum(is.na(.)))) %>%
  tidyr::pivot_longer(everything(), names_to = "Variable", values_to = "Missing") %>%
  filter(Missing > 0) %>%
  kable(caption = "Missing covariate values among participants who completed testing")
```

| Variable     | Missing |
|:-------------|--------:|
| education    |       3 |
| diabetes     |       2 |
| hypertension |       6 |
| depression   |      65 |
| sleep_cat    |       6 |

Missing covariate values among participants who completed testing

### Composite cognition score

To summarize overall performance, each test score is converted to a
z-score (standardized to the weighted analytic sample’s mean and SD),
and the four z-scores are averaged. A higher composite means better
performance. Participants in the lowest weighted quartile of the
composite are classified as having **low cognitive performance**.

``` r
# Weighted mean and SD of each test in the analytic sample. The design is built on
# the full file and then subset (rather than subsetting the data first), which
# keeps the variance estimates correct.
make_design <- function(d) {
  svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~wt_mec_4yr, nest = TRUE, data = d)
}
des <- subset(make_design(clean), in_analysis)

tests <- c("cerad_immediate", "cerad_delayed", "animal_fluency", "dsst")
for (v in tests) {
  f <- as.formula(paste0("~", v))
  clean[[paste0(v, "_z")]] <- (clean[[v]] - coef(svymean(f, des))) / sqrt(coef(svyvar(f, des)))
}
clean$cog_composite <- rowMeans(clean[paste0(tests, "_z")])

# Lowest weighted quartile of the composite = low cognitive performance
des <- subset(make_design(clean), in_analysis)
q25 <- coef(svyquantile(~cog_composite, des, quantiles = 0.25))[1]
clean$low_cog <- as.integer(clean$cog_composite < q25)

# Final design with every derived variable included
des <- subset(make_design(clean), in_analysis)
```

## 3. Table 1: characteristics of the study population

Counts are unweighted (the actual number of participants). Percentages
and means are survey-weighted, so they estimate the US population aged
60 and over.

``` r
analytic <- clean %>% filter(in_analysis)

# Weighted mean (SD) of a continuous variable
wtd_mean <- function(var, d) {
  f <- as.formula(paste0("~", var))
  sprintf("%.1f (%.1f)", coef(svymean(f, d)), sqrt(coef(svyvar(f, d))))
}
# Unweighted count with weighted percentage for each level of a categorical variable
wtd_pct <- function(var, d, raw) {
  lv <- levels(factor(raw[[var]]))
  est <- coef(svymean(as.formula(paste0("~factor(", var, ")")), d))
  sprintf("%d (%.1f%%)", as.integer(table(factor(raw[[var]], levels = lv))), 100 * est)
}

labels <- c(age = "Age, years, mean (SD)",
            age_group = "Age group, n (%)", sex = "Sex, n (%)", race_eth = "Race and ethnicity, n (%)",
            education = "Education, n (%)", diabetes = "Diabetes, n (%)",
            hypertension = "Hypertension, n (%)", depression = "Depression (PHQ-9 >= 10), n (%)",
            sleep_cat = "Sleep on work nights, n (%)",
            cerad_immediate = "CERAD immediate recall (0-30), mean (SD)",
            cerad_delayed = "CERAD delayed recall (0-10), mean (SD)",
            animal_fluency = "Animal fluency, mean (SD)",
            dsst = "Digit Symbol Substitution Test (0-100), mean (SD)")

# One column of a table: continuous variables get one row; categorical variables
# get a header row and one indented row per level
table_column <- function(vars, d, raw) {
  do.call(rbind, lapply(vars, function(v) {
    if (is.numeric(raw[[v]])) return(data.frame(Characteristic = labels[[v]], value = wtd_mean(v, d)))
    lv <- levels(factor(raw[[v]]))
    rbind(data.frame(Characteristic = labels[[v]], value = ""),
          data.frame(Characteristic = paste0("&nbsp;&nbsp;&nbsp;", lv), value = wtd_pct(v, d, raw)))
  }))
}

# Save a table as CSV, with the indent spaces swapped for a plain "- " so it reads cleanly in Excel
save_table <- function(tab, path, ...) {
  tab$Characteristic <- sub("^(&nbsp;)+", "- ", tab$Characteristic)
  write.csv(tab, path, ...)
}

# Build one table: overall, then split by cognitive performance group
make_table <- function(vars) {
  cols <- list(table_column(vars, des, analytic),
               table_column(vars, subset(des, low_cog == 0), filter(analytic, low_cog == 0)),
               table_column(vars, subset(des, low_cog == 1), filter(analytic, low_cog == 1)))
  tab <- data.frame(cols[[1]]$Characteristic, cols[[1]]$value, cols[[2]]$value, cols[[3]]$value)
  names(tab) <- c("Characteristic",
                  sprintf("Overall (n = %d)", nrow(analytic)),
                  sprintf("Normal cognitive performance (n = %d)", sum(analytic$low_cog == 0)),
                  sprintf("Low cognitive performance (n = %d)", sum(analytic$low_cog == 1)))
  tab
}
```

### Table 1.1: Demographics

``` r
table1_1 <- make_table(c("age", "age_group", "sex", "race_eth", "education"))
save_table(table1_1, file.path(out_dir, "table1_1_demographics.csv"), row.names = FALSE)
kable(table1_1, caption = "Table 1.1. Demographic characteristics of US adults aged 60+ by cognitive performance, NHANES 2011-2014")
```

| Characteristic | Overall (n = 2853) | Normal cognitive performance (n = 1855) | Low cognitive performance (n = 998) |
|:---|:---|:---|:---|
| Age, years, mean (SD) | 69.2 (6.7) | 67.9 (6.1) | 72.9 (6.7) |
| Age group, n (%) |  |  |  |
|    60-69 | 1553 (56.1%) | 1144 (63.7%) | 409 (33.4%) |
|    70-79 | 840 (29.3%) | 520 (27.5%) | 320 (34.7%) |
|    80+ | 460 (14.5%) | 191 (8.8%) | 269 (31.9%) |
| Sex, n (%) |  |  |  |
|    Male | 1386 (45.5%) | 823 (43.9%) | 563 (50.4%) |
|    Female | 1467 (54.5%) | 1032 (56.1%) | 435 (49.6%) |
| Race and ethnicity, n (%) |  |  |  |
|    Non-Hispanic White | 1369 (79.7%) | 984 (83.5%) | 385 (68.1%) |
|    Non-Hispanic Black | 673 (8.3%) | 394 (6.7%) | 279 (13.3%) |
|    Hispanic | 534 (7.0%) | 280 (4.8%) | 254 (13.4%) |
|    Non-Hispanic Asian | 236 (3.3%) | 169 (3.2%) | 67 (3.6%) |
|    Other or multiracial | 41 (1.7%) | 28 (1.8%) | 13 (1.6%) |
| Education, n (%) |  |  |  |
|    College graduate | 662 (30.6%) | 543 (35.8%) | 119 (15.1%) |
|    Some college | 807 (31.6%) | 612 (34.1%) | 195 (23.8%) |
|    High school or GED | 669 (22.0%) | 432 (20.1%) | 237 (27.7%) |
|    Less than high school | 715 (15.8%) | 268 (9.9%) | 447 (33.4%) |

Table 1.1. Demographic characteristics of US adults aged 60+ by
cognitive performance, NHANES 2011-2014

### Table 1.2: Health conditions

``` r
table1_2 <- make_table(c("diabetes", "hypertension", "depression", "sleep_cat"))
save_table(table1_2, file.path(out_dir, "table1_2_health_conditions.csv"), row.names = FALSE)
kable(table1_2, caption = "Table 1.2. Health conditions by cognitive performance")
```

| Characteristic | Overall (n = 2853) | Normal cognitive performance (n = 1855) | Low cognitive performance (n = 998) |
|:---|:---|:---|:---|
| Diabetes, n (%) |  |  |  |
|    No | 2189 (80.8%) | 1475 (83.2%) | 714 (73.6%) |
|    Yes | 664 (19.2%) | 380 (16.8%) | 284 (26.4%) |
| Hypertension, n (%) |  |  |  |
|    No | 1065 (41.0%) | 741 (44.1%) | 324 (31.6%) |
|    Yes | 1788 (59.0%) | 1114 (55.9%) | 674 (68.4%) |
| Depression (PHQ-9 \>= 10), n (%) |  |  |  |
|    No | 2593 (92.8%) | 1726 (94.1%) | 867 (88.9%) |
|    Yes | 260 (7.2%) | 129 (5.9%) | 131 (11.1%) |
| Sleep on work nights, n (%) |  |  |  |
|    6-8 hours | 2192 (80.3%) | 1477 (83.0%) | 715 (72.4%) |
|    5 hours or less | 371 (8.9%) | 219 (8.0%) | 152 (11.6%) |
|    9 hours or more | 290 (10.7%) | 159 (9.0%) | 131 (16.0%) |

Table 1.2. Health conditions by cognitive performance

### Table 1.3: Cognitive test scores

``` r
table1_3 <- make_table(tests)
save_table(table1_3, file.path(out_dir, "table1_3_cognitive_scores.csv"), row.names = FALSE)
kable(table1_3, caption = "Table 1.3. Cognitive test scores by cognitive performance group")
```

| Characteristic | Overall (n = 2853) | Normal cognitive performance (n = 1855) | Low cognitive performance (n = 998) |
|:---|:---|:---|:---|
| CERAD immediate recall (0-30), mean (SD) | 19.7 (4.5) | 21.5 (3.3) | 14.5 (3.5) |
| CERAD delayed recall (0-10), mean (SD) | 6.3 (2.3) | 7.1 (1.7) | 3.7 (1.8) |
| Animal fluency, mean (SD) | 18.1 (5.7) | 19.8 (5.2) | 13.0 (3.8) |
| Digit Symbol Substitution Test (0-100), mean (SD) | 52.1 (16.8) | 57.8 (13.8) | 34.7 (12.5) |

Table 1.3. Cognitive test scores by cognitive performance group

## 4. How cognition varies with age and education

Age and education are the strongest known predictors of performance on
these tests, which is why both are adjusted for in every model.

``` r
by_group <- svyby(~cog_composite, ~age_group + education, des, svymean)
by_group$lower <- by_group$cog_composite - 1.96 * by_group$se
by_group$upper <- by_group$cog_composite + 1.96 * by_group$se

ggplot(by_group, aes(age_group, cog_composite, colour = education, group = education)) +
  geom_point(position = position_dodge(width = 0.4), size = 2) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.15,
                position = position_dodge(width = 0.4)) +
  geom_line(position = position_dodge(width = 0.4)) +
  scale_colour_manual(values = c("#4C78A8", "#72B7B2", "#F58518", "#E45756")) +
  labs(x = "Age group", y = "Composite cognition score (z)", colour = "Education",
       title = "Cognitive performance by age and education",
       subtitle = "Survey-weighted means with 95% confidence intervals") +
  theme_minimal()
```

![](cognition-analysis_files/figure-gfm/age-education-plot-1.png)<!-- -->

## 5. Regression models

### Composite score (linear regression)

Each coefficient is the difference in composite z-score compared with
the reference group, holding the other variables constant. A coefficient
of -0.20 means that group scores 0.2 standard deviations lower on
average.

``` r
model_formula <- ~ diabetes + hypertension + depression + sleep_cat +
                   age + sex + race_eth + education

fit_lin <- svyglm(update(model_formula, cog_composite ~ .), design = des)

tidy_svy <- function(fit, exponentiate = FALSE) {
  est <- coef(fit)
  ci  <- confint(fit)
  p   <- summary(fit)$coefficients[, 4]
  if (exponentiate) { est <- exp(est); ci <- exp(ci) }
  data.frame(term = names(est), estimate = est, lower = ci[, 1], upper = ci[, 2], p = p,
             row.names = NULL) %>%
    filter(term != "(Intercept)")
}

term_labels <- c(
  diabetesYes = "Diabetes", hypertensionYes = "Hypertension", depressionYes = "Depression (PHQ-9 >= 10)",
  `sleep_cat5 hours or less` = "Sleep 5 hours or less (vs 6-8)", `sleep_cat9 hours or more` = "Sleep 9 hours or more (vs 6-8)",
  age = "Age (per year)", sexFemale = "Female (vs male)",
  `race_ethNon-Hispanic Black` = "Non-Hispanic Black (vs White)", race_ethHispanic = "Hispanic (vs White)",
  `race_ethNon-Hispanic Asian` = "Non-Hispanic Asian (vs White)", `race_ethOther or multiracial` = "Other or multiracial (vs White)",
  `educationSome college` = "Some college (vs college graduate)", `educationHigh school or GED` = "High school or GED (vs college graduate)",
  `educationLess than high school` = "Less than high school (vs college graduate)")

fmt_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))

lin <- tidy_svy(fit_lin) %>%
  mutate(Term = term_labels[term],
         `Difference in z-score (95% CI)` = sprintf("%.2f (%.2f to %.2f)", estimate, lower, upper),
         p = fmt_p(p))
write.csv(lin, file.path(out_dir, "linear_model.csv"), row.names = FALSE)
kable(lin %>% select(Term, `Difference in z-score (95% CI)`, p),
      caption = "Survey-weighted linear regression of the composite cognition score")
```

| Term | Difference in z-score (95% CI) | p |
|:---|:---|:---|
| Diabetes | -0.11 (-0.18 to -0.05) | 0.002 |
| Hypertension | -0.07 (-0.13 to -0.01) | 0.030 |
| Depression (PHQ-9 \>= 10) | -0.23 (-0.37 to -0.09) | 0.002 |
| Sleep 5 hours or less (vs 6-8) | -0.02 (-0.10 to 0.06) | 0.628 |
| Sleep 9 hours or more (vs 6-8) | -0.22 (-0.34 to -0.10) | 0.002 |
| Age (per year) | -0.05 (-0.05 to -0.04) | \<0.001 |
| Female (vs male) | 0.24 (0.18 to 0.30) | \<0.001 |
| Non-Hispanic Black (vs White) | -0.38 (-0.49 to -0.27) | \<0.001 |
| Hispanic (vs White) | -0.41 (-0.53 to -0.29) | \<0.001 |
| Non-Hispanic Asian (vs White) | -0.30 (-0.42 to -0.19) | \<0.001 |
| Other or multiracial (vs White) | -0.20 (-0.39 to -0.01) | 0.045 |
| Some college (vs college graduate) | -0.20 (-0.31 to -0.09) | \<0.001 |
| High school or GED (vs college graduate) | -0.44 (-0.57 to -0.32) | \<0.001 |
| Less than high school (vs college graduate) | -0.69 (-0.83 to -0.54) | \<0.001 |

Survey-weighted linear regression of the composite cognition score

### Low cognitive performance (logistic regression)

``` r
fit_log <- svyglm(update(model_formula, low_cog ~ .), design = des, family = quasibinomial())

logit <- tidy_svy(fit_log, exponentiate = TRUE) %>%
  mutate(Term = term_labels[term],
         `Odds ratio (95% CI)` = sprintf("%.2f (%.2f to %.2f)", estimate, lower, upper),
         p = fmt_p(p))
write.csv(logit, file.path(out_dir, "logistic_model.csv"), row.names = FALSE)
kable(logit %>% select(Term, `Odds ratio (95% CI)`, p),
      caption = "Survey-weighted logistic regression: odds of low cognitive performance")
```

| Term                                        | Odds ratio (95% CI) | p       |
|:--------------------------------------------|:--------------------|:--------|
| Diabetes                                    | 1.32 (0.93 to 1.86) | 0.110   |
| Hypertension                                | 1.22 (0.97 to 1.53) | 0.084   |
| Depression (PHQ-9 \>= 10)                   | 1.94 (1.24 to 3.03) | 0.006   |
| Sleep 5 hours or less (vs 6-8)              | 1.21 (0.87 to 1.67) | 0.235   |
| Sleep 9 hours or more (vs 6-8)              | 1.78 (1.09 to 2.93) | 0.025   |
| Age (per year)                              | 1.14 (1.12 to 1.17) | \<0.001 |
| Female (vs male)                            | 0.55 (0.41 to 0.74) | \<0.001 |
| Non-Hispanic Black (vs White)               | 2.51 (1.56 to 4.04) | \<0.001 |
| Hispanic (vs White)                         | 3.37 (2.14 to 5.30) | \<0.001 |
| Non-Hispanic Asian (vs White)               | 1.81 (1.09 to 2.99) | 0.024   |
| Other or multiracial (vs White)             | 1.24 (0.49 to 3.14) | 0.631   |
| Some college (vs college graduate)          | 1.64 (1.10 to 2.45) | 0.019   |
| High school or GED (vs college graduate)    | 3.09 (1.92 to 4.97) | \<0.001 |
| Less than high school (vs college graduate) | 5.78 (3.54 to 9.45) | \<0.001 |

Survey-weighted logistic regression: odds of low cognitive performance

### Risk factors across the individual tests

Running the same model on each test separately shows whether a risk
factor affects one cognitive domain (for example, memory) more than
another (for example, processing speed). Each outcome is standardized,
so coefficients are comparable across tests.

``` r
risk_terms <- c("diabetesYes", "hypertensionYes", "depressionYes",
                "sleep_cat5 hours or less", "sleep_cat9 hours or more")
test_labels <- c(cerad_immediate_z = "CERAD immediate recall", cerad_delayed_z = "CERAD delayed recall",
                 animal_fluency_z = "Animal fluency", dsst_z = "Digit Symbol (DSST)")

per_test <- bind_rows(lapply(names(test_labels), function(v) {
  fit <- svyglm(update(model_formula, as.formula(paste(v, "~ ."))), design = des)
  tidy_svy(fit) %>% filter(term %in% risk_terms) %>% mutate(test = test_labels[v])
})) %>%
  mutate(Term = factor(term_labels[term], levels = rev(term_labels[risk_terms])))

p_tests <- ggplot(per_test, aes(estimate, Term, colour = test)) +
  geom_vline(xintercept = 0, colour = "grey50", linetype = "dashed") +
  geom_pointrange(aes(xmin = lower, xmax = upper), position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = c("#4C78A8", "#72B7B2", "#F58518", "#E45756")) +
  labs(x = "Adjusted difference in test z-score (95% CI)", y = NULL, colour = NULL,
       title = "Risk factors and performance on each cognitive test",
       subtitle = "Adjusted for age, sex, race and ethnicity, and education") +
  theme_minimal() +
  theme(legend.position = "bottom")

dir.create("figures", showWarnings = FALSE)
ggsave("figures/risk_factors_by_test.png", p_tests, width = 8, height = 4.5, dpi = 200)
p_tests
```

![](cognition-analysis_files/figure-gfm/per-test-1.png)<!-- -->

## Summary

- **Sample:** 2853 adults aged 60 and over with complete cognitive
  testing and covariates, representing the US population aged 60+ in
  2011–2014.
- **Diabetes:** composite score difference -0.11 (-0.18 to -0.05) (p =
  0.002); odds ratio for low cognitive performance 1.32 (0.93 to 1.86).
- **Depression:** composite score difference -0.23 (-0.37 to -0.09) (p =
  0.002); odds ratio for low cognitive performance 1.94 (1.24 to 3.03).
- Full results for hypertension and sleep are in the regression tables
  above.

**Limitations:** the data is cross-sectional, so it cannot show whether
a risk factor came before the change in cognition. Diabetes,
hypertension and sleep are self-reported. The three tests are screening
measures, not a clinical diagnosis of cognitive impairment or dementia,
and the low-performance cut-off is defined within this sample.
Participants who could not complete testing (for example, because of a
physical limitation or a language not offered) were excluded, and they
may differ from those who were included.

## Session info

``` r
sessionInfo()
```

    ## R version 4.6.2 (2026-10-29)
    ## Platform: aarch64-apple-darwin23
    ## Running under: macOS Tahoe 26.6.2
    ## 
    ## Matrix products: default
    ## BLAS:   /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRblas.0.dylib 
    ## LAPACK: /Library/Frameworks/R.framework/Versions/4.6/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1
    ## 
    ## locale:
    ## [1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8
    ## 
    ## time zone: America/Los_Angeles
    ## tzcode source: internal
    ## 
    ## attached base packages:
    ## [1] grid      stats     graphics  grDevices utils     datasets  methods  
    ## [8] base     
    ## 
    ## other attached packages:
    ## [1] knitr_1.52      ggplot2_4.0.5   dplyr_1.2.1     survey_4.5     
    ## [5] survival_3.8-13 Matrix_1.7-6    haven_2.6.0    
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] gtable_0.3.6       compiler_4.6.2     tidyselect_1.2.1   Rcpp_1.1.2        
    ##  [5] tidyr_1.3.2        textshaping_1.1.0  systemfonts_1.3.5  splines_4.6.2     
    ##  [9] scales_1.4.0       yaml_2.3.12        fastmap_1.2.0      lattice_0.23-1    
    ## [13] R6_2.6.1           labeling_0.4.3     generics_0.1.4     forcats_1.0.1     
    ## [17] tibble_3.3.1       DBI_1.4.0          RColorBrewer_1.1-3 pillar_1.11.1     
    ## [21] rlang_1.3.0        xfun_0.63          S7_1.0.1           otel_0.3.0        
    ## [25] cli_3.6.6          withr_3.0.3        magrittr_2.0.5     digest_0.6.39     
    ## [29] rstudioapi_0.19.0  hms_1.1.4          lifecycle_1.0.5    vctrs_0.7.3       
    ## [33] evaluate_1.0.5     glue_1.8.1         farver_2.1.2       ragg_1.5.2        
    ## [37] mitools_2.7        purrr_1.2.2        rmarkdown_2.32     tools_4.6.2       
    ## [41] pkgconfig_2.0.3    htmltools_0.5.9
