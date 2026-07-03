# Install required packages
install.packages(c(
  "readxl",
  "ggplot2",
  "broom",
  "modelsummary",
  "AER",        # provides ivreg()
  "fixest",
  "sandwich",
  "lmtest",
  "coefplot",
  "dplyr",
  "tidyr",
  "scales",
  "grf",
  "purrr",
  "patchwork",
  "tibble",
  "forcats",
  "sjPlot"      # optional: for ggcoef_model
))


library(readxl)
library(ggplot2)
library(broom)
library(modelsummary)
library(ivreg)
library(fixest)
library(sandwich)
library(lmtest)
library(coefplot)  # or ggcoef_model from sjPlot
library(dplyr)  # ADD THIS before using %>%
library(tidyr)
library(dplyr)
library(scales)
library(grf)
library(ggplot2)
library(purrr)
library(patchwork)  # to combine plots in grid
library(tibble)
library(forcats)


# ----------------------------------------------------
# 0. SETUP
# ----------------------------------------------------
setwd("/Users/Alessandro/Desktop/ESS/2nd semester/crime/Replication_Materials")


# ----------------------------------------------------
# 1. INITIAL DATA PREP
# ----------------------------------------------------
library(readxl)

# Use full path
df <- read_excel("/Users/Alessandro/Desktop/current work/crime group project/df_nat_merged_bis.xlsx")


#Make variables numeric
df$fem_rate_int_part_avg <- as.numeric(df$fem_rate_int_part_avg)
df$fem_rate_tot_avg <- as.numeric(df$fem_rate_tot_avg)
df$plow <- as.numeric(df$plow)
ethnoatlas <- haven::read_dta("ethnoatlas_dataset.dta")
ethnoatlas$cutoff1 <- 60
ethnoatlas$cutoff2 <- 60
sccs <- haven::read_dta("sccs_dataset.dta")
names(df)

# Controls list
controls <- c(
  "agricultural_suitability", "tropical_climate", "large_animals", "political_hierarchies", "economic_complexity",
  "ln_income", "ln_income_squared", "intensity_agriculture", "hunting", "husbandry", "abs_inherit", "matrilocal",
  "patrilocal", "nuclear_fam", "extended_fam", "year_obs", "years_civil_conflict", "years_interstate_conflict",
  "rugged", "communist_dummy", "european_descent", "oil_pc", "agr_va_gdp2000", "man_va_gdp2000", "serv_va_gdp2000",
  "cath00", "prot00", "othchrist00", "muslim00", "hindu00", "avg_temp2", "avg_precip2", "slope_soil",
  "slope_temp", "slope_precip", "soil_temp", "soil_precip", "temp_precip","male_rate_tot_avg", "intensity_agriculture"
)

# CORRELATION ANALYSIS
vars_to_check <- c("plow", controls)
df_corr <- df[, vars_to_check]
df_corr <- df_corr[complete.cases(df_corr), ]
corr_matrix <- cor(df_corr, use = "complete.obs")
plow_correlations <- corr_matrix["plow", controls]

plow_cor_df <- data.frame(variable = controls, correlation = plow_correlations) %>%
  arrange(desc(abs(correlation)))
plow_cor_df



# three variavles of potential interest: fem_rate_tot_avg, "fem_rate_int_part_avg"
# Not only they will behave similarly in regression,s, but they also very well correlated

# Ensure numeric
df$fem_rate_tot_avg <- as.numeric(df$fem_rate_tot_avg)
df$fem_rate_int_part_avg <- as.numeric(df$fem_rate_int_part_avg)

# Correlation plot: fem_rate_tot_avg vs fem_rate_int_part_avg
ggplot(df, aes(x = fem_rate_int_part_avg, y = fem_rate_tot_avg)) +
  
  geom_point(color = "#4E79A7", size = 2, alpha = 0.7) +
  
  geom_smooth(method = "lm", se = TRUE, color = "#E15759", size = 1.2) +
  
  labs(
    title = "Correlation between Intimate Partner and Total Femicide Rates",
    subtitle = "Scatter plot with fitted linear regression line",
    x = "Femicide Rate (Intimate Partner Avg)",
    y = "Femicide Rate (Total Avg)",
    caption = "Data Source: df_nat_merged_bis.xlsx"
  ) +
  
  theme_minimal(base_family = "serif", base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 20, hjust = 0),
    plot.subtitle = element_text(size = 14, margin = margin(b = 15)),
    plot.caption = element_text(size = 10, hjust = 0, color = "gray40", margin = margin(t = 15)),
    axis.text = element_text(size = 12),
    panel.grid.minor = element_blank(),
    plot.margin = margin(10, 30, 10, 10)
  )
cor_result <- cor(df$fem_rate_tot_avg, df$fem_rate_int_part_avg, use = "complete.obs")
cor_result

# SHOW RANK OF COUNTRIES BY FEMINICIDES
top_20 <- df %>%
  filter(!is.na(fem_rate_int_part_avg)) %>%
  arrange(desc(fem_rate_int_part_avg)) %>%
  slice(1:20)

ggplot(top_20, aes(x = fem_rate_int_part_avg, y = reorder(country, fem_rate_int_part_avg))) +
  
  geom_segment(aes(x = 0, xend = fem_rate_int_part_avg, y = reorder(country, fem_rate_int_part_avg), yend = country),
               color = "#4E79A7", size = 1) +
  
  geom_point(color = "#E15759", size = 4) +
  
  geom_text(aes(label = round(fem_rate_int_part_avg, 2)), hjust = -0.3, size = 4, color = "#333333", fontface = "bold") +
  
  scale_x_continuous(expand = expansion(mult = c(0, 0.1))) +
  
  labs(
    title = "Top 20 Countries by Femicide Rate",
    subtitle = "Lollipop Chart: Femicide rates per 100,000 population",
    x = "Femicide Rate",
    y = NULL,
    caption = "Data Source: df_nat_merged_bis.xlsx"
  ) +
  
  theme_minimal(base_family = "serif", base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 20, hjust = 0),
    plot.subtitle = element_text(size = 14, margin = margin(b = 15)),
    plot.caption = element_text(size = 10, hjust = 0, color = "gray40", margin = margin(t = 15)),
    axis.text.y = element_text(size = 12, face = "bold", color = "#333333"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(color = "gray85"),
    plot.margin = margin(10, 30, 10, 10)
  )


# ----------------------------------------------------
# 2. SCATTER PLOTS
# ----------------------------------------------------
ggplot(df, aes(x = plow, y = fem_rate_tot_avg, label = country)) +
  geom_point() +
  geom_text(vjust = -0.5, size = 3) +
  geom_smooth(method = "lm", se = FALSE) +
  ggtitle("Femicide Rate vs Plow") +
  theme_minimal() +
  theme(panel.grid.major = element_line())


# --------------------------------------------------------------------------------------------------------------------------------------------------
# 3. TABLE III: ALL WORKS FOR FEMALES, IF YOU DO NOT CONTROL FOR AVG LEVEL OF VIOLENCE (MALES) IT DOES NOT WORK! FOR MALES IT DOES NOT WORK
# --------------------------------------------------------------------------------------------------------------------------------------------------
# Model 1
model_tableIII_1 <- lm(
  fem_rate_int_part_avg ~ plow + male_rate_tot_avg  + agricultural_suitability + intensity_agriculture + tropical_climate + large_animals + political_hierarchies + economic_complexity,
  data = df
)
modelsummary(model_tableIII_1, stars = TRUE)

# Model 2
model_tableIII_2 <- lm(
  fem_rate_int_part_avg ~ plow + male_rate_tot_avg + agricultural_suitability + intensity_agriculture + tropical_climate + large_animals + political_hierarchies + economic_complexity + factor(continent),
  data = df
)
modelsummary(model_tableIII_2, stars = TRUE)

# Export
modelsummary(list(model_tableIII_1, model_tableIII_2), output = "TableIII.html", stars = TRUE)
summary(df$fem_rate_int_part_avg[!is.na(residuals(model_tableIII_1))])


# THE ANALYSIS FOR MALES DOES NOT WORK!!!!!!!!!!!!!!!!!!!!!!!!! AS EXPECTED! 
# ------------------------------------------------------------------------------------------------------------------------------------------------
# 4. TABLE IV: ALL WORKS FOR FEMALES, IF YOU DO NOT CONTROL FOR AVG LEVEL OF VIOLENCE (MALES) IT DOES NOT WORK! 
# ------------------------------------------------------------------------------------------------------------------------------------------------
model_tableIV_1 <- lm(fem_rate_int_part_avg ~ plow + male_rate_tot_avg + intensity_agriculture + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared, data = df)
modelsummary(model_tableIV_1, stars = TRUE)

# +  plow*factor(continent)  suggests non linear relationship
model_tableIV_2 <- lm(fem_rate_int_part_avg ~ plow  + male_rate_tot_avg + intensity_agriculture + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared + factor(continent), data = df)

modelsummary(model_tableIV_2, stars = TRUE)

modelsummary(list(model_tableIV_1, model_tableIV_2), output = "TableIV.html", stars = TRUE)

summary(df$fem_rate_tot_avg[!is.na(residuals(model_tableIV_1))])


# ------------------------------------------------------------------------------------------------------------------------------------------------
# 5. TABLE VII
# ------------------------------------------------------------------------------------------------------------------------------------------------
model_tableVII_1 <- lm(fem_rate_int_part_avg ~ plow + male_rate_tot_avg + intensity_agriculture + hunting + husbandry + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared, data = df)
modelsummary(model_tableVII_1, stars = TRUE)

model_tableVII_2 <- lm(fem_rate_int_part_avg ~ plow + male_rate_tot_avg + intensity_agriculture + abs_inherit + matrilocal + patrilocal + nuclear_fam + extended_fam + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared, data = df)
modelsummary(model_tableVII_2, stars = TRUE)

model_tableVII_3 <- lm(fem_rate_int_part_avg ~ plow + male_rate_tot_avg + intensity_agriculture + year_obs + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared, data = df)
modelsummary(model_tableVII_3, stars = TRUE)


model_tableVII_4 <- lm(fem_rate_int_part_avg ~ plow + male_rate_tot_avg + intensity_agriculture + years_civil_conflict + years_interstate_conflict + rugged + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared, data = df)
modelsummary(model_tableVII_4, stars = TRUE)


model_tableVII_5 <- lm(fem_rate_int_part_avg ~ plow + male_rate_tot_avg +  intensity_agriculture + communist_dummy + european_descent + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared, data = df)
modelsummary(model_tableVII_5, stars = TRUE)


model_tableVII_6 <- lm(fem_rate_int_part_avg ~ plow + male_rate_tot_avg + intensity_agriculture + oil_pc + agr_va_gdp2000 + man_va_gdp2000 + serv_va_gdp2000 + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared, data = df)
modelsummary(model_tableVII_6, stars = TRUE)

model_tableVII_7 <- lm(fem_rate_int_part_avg ~ plow + male_rate_tot_avg  + intensity_agriculture + cath00 + prot00 + othchrist00 + muslim00 + hindu00 + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared, data = df)
modelsummary(model_tableVII_7, stars = TRUE)
modelsummary(list(model_tableVII_1, model_tableVII_2, model_tableVII_3, model_tableVII_4, model_tableVII_5, model_tableVII_6, model_tableVII_7), output = "TableVII.html", stars = TRUE)

summary(df$fem_rate_tot_avg[!is.na(residuals(model_tableVII_1))])

# ----------------------------------------------------
# 6. TABLE VIII PANEL B
# ----------------------------------------------------
model_tableVIIIb_1 <- lm(fem_rate_int_part_avg ~ plow_negative_crops + plow_positive_crops + male_rate_tot_avg  + intensity_agriculture  + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared, data = df)
modelsummary(model_tableVIIIb_1, stars = TRUE)

model_tableVIIIb_2 <- lm(fem_rate_int_part_avg ~ plow_negative_crops + plow_positive_crops  + male_rate_tot_avg  + intensity_agriculture   + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared + factor(continent), data = df)
modelsummary(model_tableVIIIb_2, stars = TRUE)
modelsummary(list(model_tableVIIIb_1, model_tableVIIIb_2), output = "TableVIIIb.html", stars = TRUE)

summary(df$fem_rate_int_part_avg[!is.na(residuals(model_tableVIIIb_1))])
car::linearHypothesis(model_tableVIIIb_1, c("plow_negative_crops = 0", "plow_positive_crops = 0"))
car::linearHypothesis(model_tableVIIIb_1, "plow_negative_crops = plow_positive_crops")

# ----------------------------------------------------
# 7. TABLE VIII PANEL C (IV)
# ----------------------------------------------------
iv_model_main <- ivreg(fem_rate_int_part_avg ~ plow + male_rate_tot_avg + intensity_agriculture  + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared | plow_negative_crops + plow_positive_crops    + agricultural_suitability  + intensity_agriculture  + male_rate_tot_avg  + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared, data = df)

iv_model_continent <- ivreg(fem_rate_int_part_avg ~ plow  + male_rate_tot_avg   + intensity_agriculture   + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared + factor(continent) | plow_negative_crops + plow_positive_crops   + agricultural_suitability  + intensity_agriculture  + male_rate_tot_avg  + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared + factor(continent), data = df)

iv_model_tableVII_7 <- ivreg(fem_rate_int_part_avg ~ plow + male_rate_tot_avg  + intensity_agriculture + cath00 + prot00 + othchrist00 + muslim00 + hindu00 + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared + factor(continent) | plow_negative_crops + plow_positive_crops  + male_rate_tot_avg  + intensity_agriculture + cath00 + prot00 + othchrist00 + muslim00 + hindu00 + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared+ factor(continent), data = df)
# List of models
models_iv <- list(
  "IV Model (Main)" = iv_model_main,
  "IV Model (With Continent FE)" = iv_model_continent
)


modelsummary(models_iv, stars = TRUE)
modelsummary(list(iv_model_main, iv_model_continent, iv_model_tableVII_7), output = "TableVIIIc.html", stars = TRUE)



# ----------------------------------------------------
# COEFFICIENT PLOT
# ----------------------------------------------------
# ----------------------------------------------------
# I. DEFINE MODEL LISTS
# ----------------------------------------------------
ols_models <- list(
  "Table III - Model 1" = model_tableIII_1,
  "Table III - Model 2" = model_tableIII_2,
  "Table IV - Model 1" = model_tableIV_1,
  "Table IV - Model 2" = model_tableIV_2,
  "Table VII - Model 1" = model_tableVII_1,
  "Table VII - Model 2" = model_tableVII_2,
  "Table VII - Model 3" = model_tableVII_3,
  "Table VII - Model 4" = model_tableVII_4,
  "Table VII - Model 5" = model_tableVII_5,
  "Table VII - Model 6" = model_tableVII_6,
  "Table VII - Model 7" = model_tableVII_7
)

iv_models <- list(
  "IV - Main" = iv_model_main,
  "IV - Continent FE" = iv_model_continent
)

# ----------------------------------------------------
# II. EXTRACT COEFFICIENTS FUNCTION (90% CI)
# ----------------------------------------------------
library(broom)
library(dplyr)

extract_coefs <- function(models, type_label) {
  lapply(names(models), function(name) {
    tidy(models[[name]], conf.int = TRUE, conf.level = 0.90) %>%
      filter(term == "plow") %>%
      mutate(model = name, type = type_label)
  }) %>% bind_rows()
}

df_ols <- extract_coefs(ols_models, "OLS")
df_iv <- extract_coefs(iv_models, "IV")

coef_data <- bind_rows(df_ols, df_iv)

# ----------------------------------------------------
# III. PLOT COEFFICIENTS PLOW
# ----------------------------------------------------
library(ggplot2)

ggplot(coef_data, aes(x = estimate, y = reorder(model, estimate))) +
  geom_point(size = 3, color = "#2C3E50") +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0.2, color = "#2980B9") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  facet_wrap(~ type, scales = "free_y") +
  labs(
    title = "Effect of Plow on Femicide Rates by Intimate Partner: OLS vs IV",
    x = "Coefficient Estimate (90% CI)",
    y = "Model"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    strip.text = element_text(face = "bold", size = 14),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(size = 11)
  )



# ----------------------------------------------------
# III. PLOT COEFFICIENTS ALL
# ----------------------------------------------------

extract_coefs_all <- function(models, type_label) {
  lapply(names(models), function(name) {
    tidy(models[[name]], conf.int = TRUE, conf.level = 0.90) %>%
      filter(term != "(Intercept)", term != "plow", ) %>%
      mutate(model = name, type = type_label)
  }) %>% bind_rows()
}
df_ols_all <- extract_coefs_all(ols_models, "OLS")
df_iv_all <- extract_coefs_all(iv_models, "IV")

coef_data_all <- bind_rows(df_ols_all, df_iv_all)
ggplot(coef_data_all, aes(x = estimate, y = reorder(term, estimate), color = model)) +
  geom_point(size = 3) +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0.2) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  facet_wrap(~ type, scales = "free_y") +
  labs(
    title = "Effects of Controls on Femicide Rates: OLS vs IV",
    x = "Coefficient Estimate (90% CI)",
    y = "Control Variable",
    color = "Model"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    strip.text = element_text(face = "bold", size = 14),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(size = 11)
  )



# ----------------------------------------------------
# 8. DFBETA ANALYSIS for model_tableIII_1
# ----------------------------------------------------
threshold = 2 / sqrt(nrow(dfb_df))

# 1️⃣ Compute DFBETAs
dfb <- dfbetas(model_tableIII_1)
dfb_df <- as.data.frame(dfb)

# 2️⃣ Get rows used in the model
model_rows <- as.integer(rownames(model.frame(model_tableIII_1)))
dfb_df$country <- df$country[model_rows]

# 3️⃣ Process plow DFBETAs (remove NAs)
dfb_df_plow <- dfb_df %>%
  filter(!is.na(country)) %>%
  select(plow = `plow`, country) %>%
  mutate(
    abs_dfbeta = abs(plow),
    threshold_value <- 2 / sqrt(sum(!is.na(dfb_df$country))),
    influential = abs_dfbeta > threshold
  ) %>%
  arrange(desc(abs_dfbeta))

# 4️⃣ Professional plot
ggplot(dfb_df_plow, aes(x = reorder(country, plow), y = plow, fill = influential)) +
  geom_col(width = 0.75, show.legend = FALSE) +
  scale_fill_manual(values = c(`TRUE` = "#D62728", `FALSE` = "#1F77B4")) +
  geom_hline(aes(yintercept = threshold), linetype = "dashed", color = "gray30", linewidth = 0.8) +
  geom_hline(aes(yintercept = -threshold), linetype = "dashed", color = "gray30", linewidth = 0.8) +
  annotate("text", x = 1, y = threshold + 0.02, label = paste0("Threshold: ±", round(dfb_df_plow$threshold[1], 3)),
           color = "gray30", size = 3.5, hjust = 0, family = "serif") +
  coord_flip(clip = "off") +
  labs(
    title = "Influence Diagnostics: DFBETA for `plow`",
    subtitle = "Countries with DFBETAs exceeding the threshold are highlighted in red.\nDashed lines indicate ±(2 / √n) threshold for influential observations.",
    x = NULL,
    y = "DFBETA for `plow`",
    caption = "Note: DFBETA measures each observation's influence on the plow coefficient.\nCountries ordered by DFBETA size."
  ) +
  theme_minimal(base_family = "serif", base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 18, hjust = 0),
    plot.subtitle = element_text(size = 12.5, color = "gray30", margin = margin(b = 15)),
    plot.caption = element_text(size = 9.5, color = "gray40", margin = margin(t = 15)),
    axis.title.x = element_text(size = 12, face = "bold", margin = margin(t = 8)),
    axis.text.y = element_text(size = 11, face = "bold", color = "black"),
    axis.text.x = element_text(size = 11, color = "black"),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(color = "gray85"),
    plot.margin = margin(15, 40, 15, 15)
  )



# ----------------------------------------------------
# CAUSAL FOREST ANALYSIS
# ----------------------------------------------------

# ----------------------------------------------------
# I. Prepare Data
# ----------------------------------------------------
# Controls list
controls <- c(
  "agricultural_suitability", "tropical_climate", "large_animals", "political_hierarchies", "economic_complexity",
  "ln_income", "ln_income_squared", "intensity_agriculture", "hunting", "husbandry", "abs_inherit", "matrilocal",
  "patrilocal", "nuclear_fam", "extended_fam", "years_civil_conflict", "years_interstate_conflict",
  "rugged", "communist_dummy", "european_descent", "year_obs", "oil_pc", "agr_va_gdp2000", "man_va_gdp2000", "serv_va_gdp2000",
  "cath00", "prot00", "othchrist00", "muslim00", "hindu00", "avg_temp2", "avg_precip2", "slope_soil",
  "slope_temp", "slope_precip", "soil_temp", "soil_precip", "temp_precip","male_rate_tot_avg", "intensity_agriculture"
)

#smt wrong with years obs

df_cf <- df[, c("country", "fem_rate_int_part_avg", "plow", controls)]
df_cf$fem_rate_int_part_avg <- as.numeric(df_cf$fem_rate_int_part_avg)


# Identify non-numeric controls
non_numeric_controls <- controls[sapply(df_cf[, controls], function(x)
  ! is.numeric(x))]
cat("Non-numeric controls:", non_numeric_controls, "\n")

# Convert factors/characters to dummies
if (length(non_numeric_controls) > 0) {
  df_cf <- cbind(df_cf[, setdiff(names(df_cf), non_numeric_controls)], model.matrix( ~ . -
                                                                                       1, data = df_cf[, non_numeric_controls]))
}

# Drop rows with missing values
df_cf <- df_cf[complete.cases(df_cf), ]

# ----------------------------------------------------
# II. Define X, Y, W
# ----------------------------------------------------
X <- as.matrix(df_cf[, setdiff(names(df_cf), c("country", "fem_rate_int_part_avg", "plow"))])

# Force numeric
X <- apply(X, 2, as.numeric)
X <- as.matrix(X)

Y <- df_cf$fem_rate_int_part_avg
W <- df_cf$plow

# Check again
stopifnot(is.numeric(Y))
stopifnot(is.numeric(W))
stopifnot(all(sapply(as.data.frame(X), is.numeric)))

# ----------------------------------------------------
# III. FIT CAUSAL FOREST
# ----------------------------------------------------
cf <- causal_forest(X,
                    Y,
                    W,
                    num.trees = 5000,
                    seed = 123,
                    honesty = TRUE)

# ----------------------------------------------------
# IV. PREDICT CATEs (out-of-bag)
# ----------------------------------------------------
tau_hat_oob <- predict(cf)

# ----------------------------------------------------
# V. PLOT CATE DISTRIBUTION
# ----------------------------------------------------
hist(
  tau_hat_oob$predictions,
  main = "Distribution of Estimated CATEs",
  xlab = "Estimated Treatment Effect (CATE)",
  ylab = "Number of Countries",
  col = "skyblue",
  border = "white"
)

# ----------------------------------------------------
# VI. COMPUTE ATE and CATT
# ----------------------------------------------------
ate <- average_treatment_effect(cf)  # returns [estimate, se]

# ----------------------------------------------------
# VII. PRINT RESULTS
# ----------------------------------------------------
cat(
  "Average Treatment Effect (ATE):",
  round(ate[1], 5),
  " (SE =",
  round(ate[2], 5),
  ", 95% CI = [",
  round(ate[1] - 1.96 * ate[2], 5),
  ",",
  round(ate[1] + 1.96 * ate[2], 5),
  "])\n"
)


# ----------------------------------------------------
# IX. BEST LINEAR PROJECTION ON TOP-K
# ----------------------------------------------------
# Set top-k variable count (5)
k <- 10

# Rank importance & get top 5 names
varimp <- variable_importance(cf)
ranked.vars <- order(varimp, decreasing = TRUE)
top_k_names <- colnames(X)[ranked.vars[1:k]]
print(top_k_names)

# Compute BLP on top 5
X_topk <- X[, ranked.vars[1:k]]
blp <- best_linear_projection(cf, X_topk)
print(blp)

# Prepare dataframe
blp_df <- as.data.frame(matrix(blp, ncol = 4))
colnames(blp_df) <- colnames(blp)
blp_df$variable <- rownames(blp)

# Clean: rename & filter intercept
blp_df <- blp_df %>%
  rename(
    coef = 'Estimate',
    se   = 'Std. Error',
    t    = 't value',
    p    = 'Pr(>|t|)'
  ) %>%
  filter(variable != "(Intercept)") %>%
  mutate(variable = fct_reorder(variable, abs(coef)))

# Plot BLP
ggplot(blp_df, aes(x = variable, y = coef)) +
  geom_point(size = 3, color = "#B22222") +
  geom_errorbar(aes(ymin = coef - 1.96 * se, ymax = coef + 1.96 * se),
                width = 0.15, color = "#003366", linewidth = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40", linewidth = 0.6) +
  coord_flip() +
  labs(
    title = "Best Linear Projection of Conditional Treatment Effects (Top 5 Variables)",
    x = NULL,
    y = "Coefficient Estimate (95% CI)"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    axis.text.y = element_text(size = 13),
    axis.text.x = element_text(size = 12),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_blank()
  )


cate_df <- as.data.frame(X) %>%
  mutate(
    CATE = tau_hat_oob$predictions,
    country = df_cf$country  # optional: keep country name
  )

# Choose variables to plot (top-k importance or all)
vars_to_plot <- colnames(X)
batch_size <- 6  # 12 plots per page
ncol_desired <- 2  # 4 columns (3 rows × 4 columns = 12 plots)


# 🔵 Blue Tones & Professional Layout for Each Plot
cate_plots <- lapply(vars_to_plot, function(var) {
  ggplot(cate_df, aes_string(x = var, y = "CATE")) +
    geom_point(
      size = 1,                # smaller points
      color = "black",
      alpha = 0.6
    ) +
    geom_smooth(
      method = "loess",
      se = TRUE,
      color = "#D55E00",         # Red line (strong)
      linewidth = 1.2,
      fill = "#0072B2",          # Blue bands
      alpha = 0.2
    ) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      color = "gray50",
      linewidth = 0.6
    ) +
    labs(
      title = paste("CATE vs", var),
      x = var,
      y = "Estimated CATE"
    ) +
    theme_minimal(base_size = 14, base_family = "serif") +
    theme(
      plot.title = element_text(
        face = "bold",
        size = 15,
        hjust = 0,
        margin = margin(b = 8)
      ),
      axis.title.x = element_text(face = "bold", size = 13, margin = margin(t = 8)),
      axis.title.y = element_text(face = "bold", size = 13, margin = margin(r = 8)),
      axis.text = element_text(size = 11.5, color = "gray20"),
      panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      panel.border = element_blank(),
      plot.margin = margin(8, 12, 8, 8)
    )
})

for (i in seq_along(plot_batches)) {
  print(
    wrap_plots(plot_batches[[i]], ncol = ncol_desired, byrow = TRUE) +
      plot_layout(guides = "collect") +
      plot_annotation(
        title = paste("Conditional Average Treatment Effects (Page", i, ")"),
        subtitle = "Relationship between each covariate and estimated CATEs.\nLOESS smoothing with 95% confidence intervals.",
        theme = theme(
          plot.title = element_text(
            size = 20,
            face = "bold",
            hjust = 0.5,
            margin = margin(b = 8)
          ),
          plot.subtitle = element_text(
            size = 14,
            face = "plain",
            color = "gray35",
            hjust = 0.5,
            margin = margin(b = 15)
          ),
          plot.margin = margin(18, 22, 18, 22)
        )
      ) &
      theme(
        panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        axis.text = element_text(size = 11.5, color = "gray20"),
        axis.title = element_text(face = "bold", size = 13.5),
        plot.title = element_text(face = "bold", size = 15, hjust = 0),
        plot.margin = margin(8, 12, 8, 8)
      )
  )
}


# 🔄 Paginate and Display
# ➡️ Split cate_plots into batches for pagination
plot_batches <- split(cate_plots, ceiling(seq_along(cate_plots) / batch_size))















##########################  MALES

# ----------------------------------------------------
# 0. SETUP
# ----------------------------------------------------
setwd("/Users/Alessandro/Desktop/Replication_Materials")


# ----------------------------------------------------
# 1. INITIAL DATA PREP
# ----------------------------------------------------
df <- read_excel("df_nat_merged_bis.xlsx")
#Make variables numeric
df$plow <- as.numeric(df$plow)
ethnoatlas <- haven::read_dta("ethnoatlas_dataset.dta")
ethnoatlas$cutoff1 <- 60
ethnoatlas$cutoff2 <- 60
sccs <- haven::read_dta("sccs_dataset.dta")
names(df)
# -------------------------------------------------------------------------------------------------------------------------------------------------
# 3. TABLE III: ALL WORKS FOR FEMALES, IF YOU DO NOT CONTROL FOR AVG LEVEL OF VIOLENCE (MALES) IT DOES NOT WORK! FOR MALES IT DOES NOT WORK
# --------------------------------------------------------------------------------------------------------------------------------------------------
# Model 1
model_tableIII_1 <- lm(
  male_rate_tot_avg ~ plow   + agricultural_suitability + intensity_agriculture + tropical_climate + large_animals + political_hierarchies + economic_complexity,
  data = df
)
modelsummary(model_tableIII_1, stars = TRUE)

# Model 2
model_tableIII_2 <- lm(
  male_rate_tot_avg ~ plow  + agricultural_suitability + intensity_agriculture + tropical_climate + large_animals + political_hierarchies + economic_complexity + factor(continent),
  data = df
)
modelsummary(model_tableIII_2, stars = TRUE)

# Export
modelsummary(list(model_tableIII_1, model_tableIII_2), output = "TableIII.html", stars = TRUE)
summary(df$male_rate_tot_avg[!is.na(residuals(model_tableIII_1))])


# THE ANALYSIS FOR MALES DOES NOT WORK!!!!!!!!!!!!!!!!!!!!!!!!! AS EXPECTED! 
# ------------------------------------------------------------------------------------------------------------------------------------------------
# 4. TABLE IV: ALL WORKS FOR FEMALES, IF YOU DO NOT CONTROL FOR AVG LEVEL OF VIOLENCE (MALES) IT DOES NOT WORK! 
# ------------------------------------------------------------------------------------------------------------------------------------------------
model_tableIV_1 <- lm(male_rate_tot_avg ~ plow  + intensity_agriculture + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared, data = df)
modelsummary(model_tableIV_1, stars = TRUE)

model_tableIV_2 <- lm(male_rate_tot_avg ~ plow  + intensity_agriculture + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared + factor(continent), data = df)
modelsummary(model_tableIV_2, stars = TRUE)

modelsummary(list(model_tableIV_1, model_tableIV_2), output = "TableIV.html", stars = TRUE)

summary(df$male_rate_tot_avg[!is.na(residuals(model_tableIV_1))])

# ------------------------------------------------------------------------------------------------------------------------------------------------
# 5. TABLE VII
# ------------------------------------------------------------------------------------------------------------------------------------------------
model_tableVII_1 <- lm(male_rate_tot_avg ~ plow  + intensity_agriculture + hunting + husbandry + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared, data = df)
modelsummary(model_tableVII_1, stars = TRUE)

model_tableVII_2 <- lm(male_rate_tot_avg ~ plow  + intensity_agriculture + abs_inherit + matrilocal + patrilocal + nuclear_fam + extended_fam + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared, data = df)
modelsummary(model_tableVII_2, stars = TRUE)

model_tableVII_3 <- lm(male_rate_tot_avg ~ plow  + intensity_agriculture + year_obs + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared, data = df)
modelsummary(model_tableVII_3, stars = TRUE)


model_tableVII_4 <- lm(male_rate_tot_avg ~ plow  + intensity_agriculture + years_civil_conflict + years_interstate_conflict + rugged + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared, data = df)
modelsummary(model_tableVII_4, stars = TRUE)


model_tableVII_5 <- lm(male_rate_tot_avg ~ plow  +  intensity_agriculture + communist_dummy + european_descent + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared, data = df)
modelsummary(model_tableVII_5, stars = TRUE)


model_tableVII_6 <- lm(male_rate_tot_avg ~ plow  + intensity_agriculture + oil_pc + agr_va_gdp2000 + man_va_gdp2000 + serv_va_gdp2000 + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared, data = df)
modelsummary(model_tableVII_6, stars = TRUE)

model_tableVII_7 <- lm(male_rate_tot_avg ~ plow   + intensity_agriculture + cath00 + prot00 + othchrist00 + muslim00 + hindu00 + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared, data = df)
modelsummary(model_tableVII_7, stars = TRUE)
modelsummary(list(model_tableVII_1, model_tableVII_2, model_tableVII_3, model_tableVII_4, model_tableVII_5, model_tableVII_6, model_tableVII_7), output = "TableVII.html", stars = TRUE)

summary(df$male_rate_tot_avg[!is.na(residuals(model_tableVII_1))])

# ----------------------------------------------------
# 6. TABLE VIII PANEL B
# ----------------------------------------------------
model_tableVIIIb_1 <- lm(male_rate_tot_avg ~ plow_negative_crops + plow_positive_crops   + intensity_agriculture  + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared, data = df)
modelsummary(model_tableVIIIb_1, stars = TRUE)

model_tableVIIIb_2 <- lm(male_rate_tot_avg ~ plow_negative_crops + plow_positive_crops    + intensity_agriculture   + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared + factor(continent), data = df)
modelsummary(model_tableVIIIb_2, stars = TRUE)
modelsummary(list(model_tableVIIIb_1, model_tableVIIIb_2), output = "TableVIIIb.html", stars = TRUE)

summary(df$male_rate_tot_avg[!is.na(residuals(model_tableVIIIb_1))])
car::linearHypothesis(model_tableVIIIb_1, c("plow_negative_crops = 0", "plow_positive_crops = 0"))
car::linearHypothesis(model_tableVIIIb_1, "plow_negative_crops = plow_positive_crops")

# ----------------------------------------------------
# 7. TABLE VIII PANEL C (IV)
# ----------------------------------------------------
iv_model_main <- ivreg(male_rate_tot_avg ~ plow  + intensity_agriculture  + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared | plow_negative_crops + plow_positive_crops    + agricultural_suitability  + intensity_agriculture    + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared, data = df)

iv_model_continent <- ivreg(male_rate_tot_avg ~ plow     + intensity_agriculture   + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared + factor(continent) | plow_negative_crops + plow_positive_crops   + agricultural_suitability  + intensity_agriculture    + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared + factor(continent), data = df)

iv_model_tableVII_7 <- ivreg(male_rate_tot_avg ~ plow   + intensity_agriculture + cath00 + prot00 + othchrist00 + muslim00 + hindu00 + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared + factor(continent) | plow_negative_crops + plow_positive_crops    + intensity_agriculture + cath00 + prot00 + othchrist00 + muslim00 + hindu00 + agricultural_suitability + tropical_climate + large_animals + political_hierarchies + economic_complexity + ln_income + ln_income_squared+ factor(continent), data = df)

# List of models
models_iv <- list(
  "IV Model (Main)" = iv_model_main,
  "IV Model (With Continent FE)" = iv_model_continent,
  "IV Model Total (With Continent FE)" = iv_model_tableVII_7
)


modelsummary(models_iv, stars = TRUE)
modelsummary(list(iv_model_main, iv_model_continent, iv_model_tableVII_7), output = "TableVIIIc.html", stars = TRUE)



# ----------------------------------------------------
# COEFFICIENT PLOT
# ----------------------------------------------------
# ----------------------------------------------------
# I. DEFINE MODEL LISTS
# ----------------------------------------------------
ols_models <- list(
  "Table III - Model 1" = model_tableIII_1,
  "Table III - Model 2" = model_tableIII_2,
  "Table IV - Model 1" = model_tableIV_1,
  "Table IV - Model 2" = model_tableIV_2,
  "Table VII - Model 1" = model_tableVII_1,
  "Table VII - Model 2" = model_tableVII_2,
  "Table VII - Model 3" = model_tableVII_3,
  "Table VII - Model 4" = model_tableVII_4,
  "Table VII - Model 5" = model_tableVII_5,
  "Table VII - Model 6" = model_tableVII_6,
  "Table VII - Model 7" = model_tableVII_7
)

iv_models <- list(
  "IV - Main" = iv_model_main,
  "IV - Continent FE" = iv_model_continent
)

# ----------------------------------------------------
# II. EXTRACT COEFFICIENTS FUNCTION (90% CI)
# ----------------------------------------------------
library(broom)
library(dplyr)

extract_coefs <- function(models, type_label) {
  lapply(names(models), function(name) {
    tidy(models[[name]], conf.int = TRUE, conf.level = 0.90) %>%
      filter(term == "plow") %>%
      mutate(model = name, type = type_label)
  }) %>% bind_rows()
}

df_ols <- extract_coefs(ols_models, "OLS")
df_iv <- extract_coefs(iv_models, "IV")

coef_data <- bind_rows(df_ols, df_iv)

# ----------------------------------------------------
# III. PLOT COEFFICIENTS PLOW
# ----------------------------------------------------
library(ggplot2)

ggplot(coef_data, aes(x = estimate, y = reorder(model, estimate))) +
  geom_point(size = 3, color = "#2C3E50") +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0.2, color = "#2980B9") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  facet_wrap(~ type, scales = "free_y") +
  labs(
    title = "Effect of Plow on Femicide Rates by Intimate Partner: OLS vs IV",
    x = "Coefficient Estimate (90% CI)",
    y = "Model"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    strip.text = element_text(face = "bold", size = 14),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(size = 11)
  )


