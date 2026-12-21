# =====================================================================
# Models for the Florida ALPR camera project (one section per question)
#
# Input: florida_tract_analysis_data.csv (the merged file from the merge script)
#
# Install once:  install.packages(c("dplyr", "readr", "sandwich", "lmtest", "xgboost"))
# (MASS comes with R. We call it as MASS::glm.nb() instead of library(MASS)
#  because loading MASS hides dplyr's select() function.)
# =====================================================================

library(dplyr)
library(readr)
library(sandwich)   # cluster-robust standard errors
library(lmtest)     # coeftest(): prints a coefficient table with those standard errors
library(xgboost)    # gradient boosting (also computes SHAP values)

set.seed(42)        # makes the random county folds repeatable

# ---- 0. Load the data ----------------------------------------------------
use_file_picker <- TRUE                              # TRUE = pop-up window to pick the CSV
data_file <- "florida_tract_analysis_data.csv"       # used if use_file_picker is FALSE
path <- if (use_file_picker) file.choose() else data_file

tracts <- read_csv(path, show_col_types = FALSE,
                   col_types = cols(GEOID = col_character(), county = col_character()))

# Transformed versions of the predictors (logs make skewed variables easier to model)
tracts <- tracts |>
  mutate(linc  = log(inc),            # log median household income
         lpd   = log(pop_per_sqmi),   # log population density
         lland = log(land_sqmi))      # log land area

cat("Tracts:", nrow(tracts), "| counties:", n_distinct(tracts$county),
    "| tracts with a camera:", sum(tracts$anycam), "\n")

# Helper: coefficient table with standard errors clustered by county.
# "effect" = how many times more cameras per +10 percentage points (for the pct_ variables).
show_model <- function(model, data, keep) {
  ct  <- coeftest(model, vcov = vcovCL, cluster = data$county)
  out <- data.frame(term = rownames(ct), estimate = ct[, 1], std_error = ct[, 2],
                    p_value = ct[, 4], row.names = NULL)
  out <- out[out$term %in% keep, ]
  out$times_per_10pts <- ifelse(grepl("^pct_", out$term), exp(10 * out$estimate), NA)
  out[, -1] <- round(out[, -1], 4)
  rownames(out) <- NULL
  out
}

# =====================================================================
# Q1. Is camera count related to race/ethnicity or income?
# Outcome: cameras per tract. "offset(log(land_sqmi))" tells the model we care about
# cameras PER SQUARE MILE, so big tracts don't get credit just for being big.
# =====================================================================

main_terms <- c("pct_black", "pct_hispanic", "pct_asian", "linc", "lpd")

# 1a. Poisson regression, statewide (compares ALL tracts, across and within counties)
m_pois_state <- glm(cameras ~ pct_black + pct_hispanic + pct_asian + linc + lpd + offset(log(land_sqmi)),
                    family = poisson, data = tracts)
cat("\n --- Q1A: Poisson, statewide --- \n")
print(show_model(m_pois_state, tracts, main_terms))

# 1b. Poisson regression with county fixed effects (compares tracts WITHIN the same county)
# factor(county) gives each county its own baseline level of cameras.
m_pois_fe <- glm(cameras ~ pct_black + pct_hispanic + pct_asian + linc + lpd +
                   factor(county) + offset(log(land_sqmi)),
                 family = poisson, data = tracts)
cat("\n --- Q1B: Poisson with county fixed effects --- \n")
print(show_model(m_pois_fe, tracts, main_terms))

# 1c. Negative binomial with county fixed effects (allows counts to vary more than Poisson does)
m_nb_fe <- MASS::glm.nb(cameras ~ pct_black + pct_hispanic + pct_asian + linc + lpd +
                          factor(county) + offset(log(land_sqmi)),
                        data = tracts)
cat("\n --- Q1C: Negative binomial with county fixed effects --- \n")
print(show_model(m_nb_fe, tracts, main_terms))
cat("Dispersion parameter (theta):", round(m_nb_fe$theta, 3))
cat(" AIC  Poisson:", round(AIC(m_pois_fe), 1), "  Negative binomial:", round(AIC(m_nb_fe), 1))

# 1d. Within-between model: splits each variable into
#     "between" = the county's average and "within" = how far the tract is from that average.
split_vars <- c("pct_black", "pct_hispanic", "pct_asian", "linc", "lpd")
for (v in split_vars) {
  tracts[[paste0(v, "_between")]] <- ave(tracts[[v]], tracts$county)             # county average
  tracts[[paste0(v, "_within")]]  <- tracts[[v]] - tracts[[paste0(v, "_between")]]  # tract minus county average
}
wb_formula <- reformulate(c(paste0(split_vars, "_within"), paste0(split_vars, "_between"),
                            "offset(log(land_sqmi))"), response = "cameras")
m_wb <- glm(wb_formula, family = poisson, data = tracts)
cat("\n --- Q1D. Within-Between Model --- \n")
print(show_model(m_wb, tracts, c(paste0(split_vars, "_within"), paste0(split_vars, "_between"))))

# =====================================================================
# Prediction setup (used for Q2 and Q3)
# We hold out WHOLE COUNTIES: train on some counties, test on counties the model never saw.
# This is more honest than a random split because neighboring tracts look alike.
# =====================================================================

k_folds   <- 5     # number of groups of counties
n_repeats <- 5     # repeat with different random groupings and average (more stable)

make_county_folds <- function(county, k) {
  counties <- unique(county)
  fold_of_county <- sample(rep(1:k, length.out = length(counties)))   # random fold for each county
  names(fold_of_county) <- counties
  unname(fold_of_county[county])
}

# Run cross-validation: fit_predict(train, test, features) must return predictions for `test`.
evaluate <- function(fit_predict, features, outcome, metric) {
  scores <- numeric(n_repeats)
  for (r in 1:n_repeats) {
    folds <- make_county_folds(tracts$county, k_folds)
    pred  <- rep(NA_real_, nrow(tracts))
    for (k in 1:k_folds) {
      test_rows <- folds == k
      pred[test_rows] <- fit_predict(tracts[!test_rows, ], tracts[test_rows, ], features)
    }
    scores[r] <- metric(tracts[[outcome]], pred)
  }
  mean(scores)
}

# Scoring functions
auc <- function(y, p) {            # 0.5 = coin flip, 1 = perfect
  r <- rank(p); n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
poisson_deviance <- function(y, mu) {   # lower = better; for counts
  mu <- pmax(mu, 1e-6)
  2 * mean(ifelse(y == 0, 0, y * log(y / mu)) - (y - mu))
}
mae <- function(y, mu) mean(abs(y - mu))   # average miss, in cameras

# Predictor sets: the "baseline" is density + land area. Then we add income, then race.
feature_sets <- list(
  "Density + area"     = c("lpd", "lland"),
  "+ income"           = c("lpd", "lland", "linc"),
  "+ income + race"    = c("lpd", "lland", "linc", "pct_black", "pct_hispanic", "pct_asian")
)
# NOTE: never use cameras, anycam, cam_verified, cam_dedupe, cams_per_sqmi, camera_types or
# cam_type_* as predictors. They are built from the outcome, so they would give away the answer.

# Gradient boosting settings (small trees, slow learning rate = hard to overfit)
xgb_params <- function(objective) {
  list(objective = objective, max_depth = 3, eta = 0.05, min_child_weight = 10)
}
xgb_rounds <- 200

# =====================================================================
# Q2. Can models predict which neighborhoods have a camera? (anycam: 1 = yes, 0 = no)
# Score: AUC (higher is better, 0.5 = guessing)
# =====================================================================

logit_fp <- function(train, test, features) {            # logistic regression
  fit <- glm(reformulate(features, response = "anycam"), data = train, family = binomial)
  predict(fit, newdata = test, type = "response")
}
xgb_class_fp <- function(train, test, features) {        # gradient boosting classifier
  dtrain <- xgb.DMatrix(as.matrix(train[, features]), label = train$anycam)
  fit <- xgb.train(params = xgb_params("binary:logistic"), data = dtrain,
                   nrounds = xgb_rounds, verbose = 0)
  predict(fit, as.matrix(test[, features]))
}
baseline_class_fp <- function(train, test, features) rep(mean(train$anycam), nrow(test))

q2 <- data.frame(predictors = names(feature_sets),
                 logistic = NA_real_, gradient_boosting = NA_real_)
for (i in seq_along(feature_sets)) {
  q2$logistic[i]          <- evaluate(logit_fp,     feature_sets[[i]], "anycam", auc)
  q2$gradient_boosting[i] <- evaluate(xgb_class_fp, feature_sets[[i]], "anycam", auc)
}
cat("\n --- Q2: AUC on held-out counties --- \n")
print(q2 |> mutate(across(-predictors, ~ round(.x, 3))))

# =====================================================================
# Q3. Can models predict how many cameras a neighborhood has? (count)
# Scores: Poisson deviance (lower is better) and MAE (average miss, in cameras)
# Land area is a predictor here (instead of an offset) so both models know tract size.
# =====================================================================

nb_fp <- function(train, test, features) {               # negative binomial
  fit <- MASS::glm.nb(reformulate(features, response = "cameras"), data = train)
  predict(fit, newdata = test, type = "response")
}
xgb_count_fp <- function(train, test, features) {        # gradient boosting for counts
  dtrain <- xgb.DMatrix(as.matrix(train[, features]), label = train$cameras)
  fit <- xgb.train(params = xgb_params("count:poisson"), data = dtrain,
                   nrounds = xgb_rounds, verbose = 0)
  predict(fit, as.matrix(test[, features]))
}
baseline_count_fp <- function(train, test, features) rep(mean(train$cameras), nrow(test))

q3 <- data.frame(predictors = c("Baseline (just the average)", names(feature_sets)),
                 nb_deviance = NA_real_, gb_deviance = NA_real_, nb_mae = NA_real_, gb_mae = NA_real_)
q3$nb_deviance[1] <- q3$gb_deviance[1] <- evaluate(baseline_count_fp, "lpd", "cameras", poisson_deviance)
q3$nb_mae[1]      <- q3$gb_mae[1]      <- evaluate(baseline_count_fp, "lpd", "cameras", mae)
for (i in seq_along(feature_sets)) {
  q3$nb_deviance[i + 1] <- evaluate(nb_fp,         feature_sets[[i]], "cameras", poisson_deviance)
  q3$gb_deviance[i + 1] <- evaluate(xgb_count_fp,  feature_sets[[i]], "cameras", poisson_deviance)
  q3$nb_mae[i + 1]      <- evaluate(nb_fp,         feature_sets[[i]], "cameras", mae)
  q3$gb_mae[i + 1]      <- evaluate(xgb_count_fp,  feature_sets[[i]], "cameras", mae)
}
cat("\n --- Q3: Error on held-out counties --- \n")
print(q3 |> mutate(across(-predictors, ~ round(.x, 3))))

# =====================================================================
# SHAP: which variables does the gradient boosting model rely on?
# We fit on all tracts (for explanation, not scoring) and let xgboost compute SHAP values.
# A SHAP value is one variable's push on one tract's prediction. We average their size.
# =====================================================================

all_features <- feature_sets[["+ income + race"]]

shap_importance <- function(objective, outcome) {
  dall <- xgb.DMatrix(as.matrix(tracts[, all_features]), label = tracts[[outcome]])
  fit  <- xgb.train(params = xgb_params(objective), data = dall, nrounds = xgb_rounds, verbose = 0)
  shap <- predict(fit, as.matrix(tracts[, all_features]), predcontrib = TRUE)  # last column = BIAS (baseline)
  list(values = shap[, all_features, drop = FALSE],
       importance = sort(colMeans(abs(shap[, all_features, drop = FALSE]))))
}

shap_q2 <- shap_importance("binary:logistic", "anycam")      # units: log-odds of having a camera
shap_q3 <- shap_importance("count:poisson", "cameras")       # units: log of expected cameras

cat("\n --- SHAP: Average impact of each variable --- \n")
cat("Q2 (camera yes/no):\n");   print(round(rev(shap_q2$importance), 3))
cat("Q3 (camera count):\n");    print(round(rev(shap_q3$importance), 3))

png("shap_importance.png", width = 1100, height = 450)   # also saves the chart as a picture file
op <- par(mfrow = c(1, 2), mar = c(4, 8, 3, 1))
barplot(shap_q2$importance, horiz = TRUE, las = 1, col = "steelblue",
        main = "Q2: camera yes/no", xlab = "Average |SHAP|")
barplot(shap_q3$importance, horiz = TRUE, las = 1, col = "steelblue",
        main = "Q3: camera count", xlab = "Average |SHAP|")
par(op)
dev.off()

# Optional: direction of the income effect (each dot = one tract)
op <- par(mar = c(8, 4, 4, 2) + 0.1)                     # extra room at the bottom for the dollar axis
plot(tracts$linc, shap_q3$values[, "linc"], pch = 16, col = rgb(0, 0, 0, 0.25),
     xlab = "", ylab = "SHAP value for income (Q3)",
     main = "Does Higher Income Push Predicted Camera Count Up or Down?")
abline(h = 0, lty = 2)

# Smoothed trend line (lowess) through the points; f = share of points used for each local fit
lines(lowess(tracts$linc, shap_q3$values[, "linc"], f = 0.3), col = "red", lwd = 3)

# Dollar labels on a second axis row, placed at the matching log values
dollar_ticks <- c(10, 20, 35, 50, 75, 100, 150, 200) * 1000
axis(1, at = log(dollar_ticks), labels = paste0("$", dollar_ticks / 1000, "k"), line = 2.5)
title(xlab = "log median income (top row) and median income in dollars (bottom row)", line = 6)
par(op)

# =====================================================================
# FOLLOW-UP TESTS FOR Q1 (decided in advance, 4 tests in total)
#   Test A. Do majority-Black or majority-Hispanic tracts differ from
#           majority-white tracts in the same county?        (2 comparisons)
#   Test B. Does the race/ethnicity link depend on income or density? (2 tests)
# =====================================================================

d <- tracts   # reuse the data already loaded above (it already has linc and lpd)

# Helper: 95% confidence interval for a coefficient, as a "times more/fewer cameras" multiplier
# (cluster-robust by county). `per` = size of the change (10 = per +10 percentage points).
multiplier <- function(model, term, per = 1) {
  ct <- coeftest(model, vcov = vcovCL, cluster = d$county)
  b <- ct[term, 1]; se <- ct[term, 2]
  c(multiplier = exp(per * b), low = exp(per * (b - 1.96 * se)),
    high = exp(per * (b + 1.96 * se)), p_value = ct[term, 4])
}

# =====================================================================
# TEST A. Majority-group tracts
# Every tract gets ONE label. "Majority" means more than 50% of residents.
# Majority-white tracts are the comparison group.
# =====================================================================

d <- d |>
  mutate(tract_type = case_when(pct_white    > 50 ~ "Majority white",
                                pct_black    > 50 ~ "Majority Black",
                                pct_hispanic > 50 ~ "Majority Hispanic",
                                TRUE              ~ "No majority"),
         tract_type = factor(tract_type,
                             levels = c("Majority white", "Majority Black", "Majority Hispanic", "No majority")))

cat("Tracts by type:\n"); print(table(d$tract_type))

# Unadjusted comparison (this mostly reflects that majority-Black/Hispanic tracts are denser)
raw <- d |> group_by(tract_type) |>
  summarise(tracts = n(), cameras = sum(cameras), cameras_per_sqmi = sum(cameras) / sum(land_sqmi))
cat("\n Unadjusted camera density: \n"); print(as.data.frame(raw), digits = 3)

# Adjusted comparison: same county (factor(county)), same income, same density
mA <- glm(cameras ~ tract_type + linc + lpd + factor(county) + offset(log(land_sqmi)),
          family = poisson, data = d)

cat("\n --- Q1.1: Camera density vs. Majority-white tracts in the same county --- \n")
termsA <- c("tract_typeMajority Black", "tract_typeMajority Hispanic", "tract_typeNo majority")
resA <- t(sapply(termsA, function(t) multiplier(mA, t)))
print(round(resA, 3))
cat("(multiplier below 1 = fewer cameras per square mile than majority-white tracts)\n")

# =====================================================================
# TEST B. Does the race/ethnicity link depend on income or density?
# We split tracts into thirds by income and by density, then ask whether the three race
# slopes differ across the thirds. ONE joint test per question (not a separate test for
# every group), which keeps the number of tests small.
# =====================================================================

d <- d |>
  mutate(income_group  = factor(ntile(inc, 3),         labels = c("Low income", "Middle income", "High income")),
         density_group = factor(ntile(pop_per_sqmi, 3), labels = c("Low density", "Middle density", "High density")))

joint_test <- function(group_var) {
  # Both models include the group itself (e.g., income group). The bigger model ALSO lets the
  # three race slopes differ by group, so the test compares ONLY the slope differences.
  restricted <- paste("cameras ~ pct_black + pct_hispanic + pct_asian +", group_var,
                      "+ linc + lpd + factor(county) + offset(log(land_sqmi))")
  full       <- paste("cameras ~ (pct_black + pct_hispanic + pct_asian) *", group_var,
                      "+ linc + lpd + factor(county) + offset(log(land_sqmi))")
  m0 <- glm(as.formula(restricted), family = poisson, data = d)
  m1 <- glm(as.formula(full),       family = poisson, data = d)
  w  <- waldtest(m0, m1, vcov = function(x) vcovCL(x, cluster = d$county), test = "Chisq")  # smaller model first
  c(df = w$Df[2], chi_square = w$Chisq[2], p_value = w$`Pr(>Chisq)`[2])
}
jt_income  <- joint_test("income_group")
jt_density <- joint_test("density_group")
p_income   <- jt_income["p_value"]
p_density  <- jt_density["p_value"]

cat("\n --- Q1.2: Do race/ethnicity slopes differ across groups? --- \n")
cat("Income groups:  chi-square =", round(jt_income["chi_square"], 2), "on", jt_income["df"], "df, p =", round(p_income, 3), "\n")
cat("Density groups: chi-square =", round(jt_density["chi_square"], 2), "on", jt_density["df"], "df, p =", round(p_density, 3), "\n")

# Descriptive follow-up: the race slopes inside each group (fit separately)
by_group <- function(group_var) {
  out <- list()
  for (g in levels(d[[group_var]])) {
    sub <- d[d[[group_var]] == g, ]
    m <- glm(cameras ~ pct_black + pct_hispanic + pct_asian + linc + lpd + factor(county) + offset(log(land_sqmi)),
             family = poisson, data = sub)
    ct <- coeftest(m, vcov = vcovCL, cluster = sub$county)
    for (t in c("pct_black", "pct_hispanic", "pct_asian")) {
      b <- ct[t, 1]; se <- ct[t, 2]
      out[[length(out) + 1]] <- data.frame(group = g, tracts = nrow(sub), term = t,
                                           per_10pts = round(exp(10 * b), 2), low = round(exp(10 * (b - 1.96 * se)), 2),
                                           high = round(exp(10 * (b + 1.96 * se)), 2), p_value = round(ct[t, 4], 3))
    }
  }
  do.call(rbind, out)
}
cat("\n Race slopes within each income group (times more cameras per +10 points: \n")
print(by_group("income_group"), row.names = FALSE)
cat("\n Race slopes within each density group: \n")
print(by_group("density_group"), row.names = FALSE)

# =====================================================================
# Multiple-testing correction across the 4 planned tests
# If you run several tests, some will look "significant" by chance. The
# Benjamini-Hochberg adjustment accounts for that.
# =====================================================================
planned <- data.frame(
  test = c("Q1.1: majority Black vs majority white", "Q1.1: majority Hispanic vs majority white",
           "Q1.2: race x income groups", "Q1.2: race x density groups"),
  p_value = c(resA["tract_typeMajority Black", "p_value"], resA["tract_typeMajority Hispanic", "p_value"],
              p_income, p_density))
planned$p_adjusted <- p.adjust(planned$p_value, method = "BH")
planned$significant_at_5pct <- planned$p_adjusted < 0.05
cat("\n --- Benjamini-Hochberg Adjustment --- \n")
print(transform(planned, p_value = round(p_value, 3), p_adjusted = round(p_adjusted, 3)), row.names = FALSE)