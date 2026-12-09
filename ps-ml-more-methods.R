## More machine learning methods for propensity score weights
## Run ps-ml-example.R first (it creates simulate_neighborhood(), dat and ps_formula),
## or source it as below.
## Extra packages: dbarts (BART), SuperLearner, ranger (random forest), glmnet (lasso), gbm
## install.packages(c("dbarts", "SuperLearner", "ranger", "glmnet"))
## Tested with R 4.5.3, WeightIt 2.2.0, cobalt 5.1.0, dbarts, SuperLearner 2.0-41,
## ranger 0.18.0, glmnet 5.0

library(WeightIt)
library(cobalt)
library(ggplot2)

if (!exists("simulate_neighborhood")) source("ps-ml-example.R")

fit_all_methods <- function(d, seed = 2026) {
  f <- disadv ~ age + female + educ + wealth + chronic
  out <- list()
  out[["Logistic regression"]] <- weightit(f, data = d, method = "glm", estimand = "ATE")

  set.seed(seed)
  out[["GBM"]] <- weightit(f, data = d, method = "gbm", estimand = "ATE",
                           criterion = "smd.max")

  ## Random forest with ranger. Use the out-of-bag predictions: each person's
  ## probability comes from trees that never saw that person. In-sample
  ## predictions from a forest are overfit and give much worse balance.
  set.seed(seed)
  rf <- ranger::ranger(factor(disadv) ~ age + female + educ + wealth + chronic,
                       data = d, probability = TRUE, num.trees = 1000,
                       min.node.size = 25)
  ps_rf <- rf$predictions[, "1"]
  out[["Random forest"]] <- weightit(f, data = d, ps = ps_rf, estimand = "ATE")

  ## BART (Bayesian additive regression trees), fit with dbarts. The predicted
  ## probabilities go straight into weightit() through the ps argument.
  set.seed(seed)
  x_bart <- d[, c("age", "female", "educ", "wealth", "chronic")]
  bart_fit <- dbarts::bart(x_bart, d$disadv, verbose = FALSE)
  ps_bart  <- colMeans(pnorm(bart_fit$yhat.train))
  out[["BART"]] <- weightit(f, data = d, ps = ps_bart, estimand = "ATE")

  ## Lasso: logistic regression with many candidate terms (splines and
  ## two-way interactions), shrinking the unhelpful ones toward zero
  X <- model.matrix(~ (splines::ns(age, 4) + female + splines::ns(educ, 4) +
                         splines::ns(wealth, 4) + chronic)^2, data = d)[, -1]
  set.seed(seed)
  cv  <- glmnet::cv.glmnet(X, d$disadv, family = "binomial", alpha = 1)
  ps_lasso <- as.numeric(predict(cv, X, s = "lambda.min", type = "response"))
  out[["Lasso"]] <- weightit(f, data = d, ps = ps_lasso, estimand = "ATE")

  ## Super Learner: combines several learners with cross-validation
  set.seed(seed)
  out[["Super Learner"]] <- weightit(f, data = d, method = "super", estimand = "ATE",
                                     SL.library = c("SL.glm", "SL.ranger", "SL.glmnet", "SL.gbm"))
  out
}

summarize_method <- function(w, d, f = disadv ~ age + female + educ + wealth + chronic) {
  b <- bal.tab(f, data = d, weights = w, stats = c("m", "ks"), poly = 2,
               s.d.denom = "pooled", binary = "std")$Balance
  fit <- lm_weightit(cog ~ disadv, data = d, weightit = w)
  c(max_smd   = max(abs(b$Diff.Adj)),
    max_ks    = max(b$KS.Adj),
    ess_ctrl  = ESS(w$weights[d$disadv == 0]),
    ess_treat = ESS(w$weights[d$disadv == 1]),
    estimate  = unname(coef(fit)["disadv"]))
}

## ---------------------------------------------------------------------------
## Compare all six methods on the example data
weights_all <- suppressWarnings(fit_all_methods(dat))
results <- t(sapply(weights_all, summarize_method, d = dat))
round(results, 3)

## Plot: worst remaining imbalance for each method (including squared terms)
bal_long <- data.frame(
  method = factor(rep(rownames(results), 2), levels = rev(rownames(results))),
  stat   = factor(rep(c("Largest standardized mean difference", "Largest KS statistic"),
                      each = nrow(results)),
                  levels = c("Largest standardized mean difference", "Largest KS statistic")),
  value  = c(results[, "max_smd"], results[, "max_ks"]))
p_bal <- ggplot(bal_long, aes(value, method)) +
  geom_vline(xintercept = 0.1, linetype = "dashed", colour = "grey50") +
  geom_point(size = 3.5, colour = "#0072B2") +
  facet_wrap(~ stat, scales = "free_x") +
  theme_minimal(base_size = 13) +
  labs(x = NULL, y = NULL,
       title = "Worst remaining imbalance after weighting, by method",
       subtitle = "Covariates and their squared terms. Dashed line = 0.1")
ggsave("methods-balance.png", p_bal, width = 9, height = 4, dpi = 200)

## ---------------------------------------------------------------------------
## Optional: repeat over many simulated samples. This is slow (a few minutes per
## sample), so the results for 32 samples are saved in sim-all-methods.csv.
run_all_once <- function(seed) {
  set.seed(seed)
  d <- simulate_neighborhood()
  ws <- suppressWarnings(fit_all_methods(d, seed = seed))
  c(Unweighted = unname(coef(lm(cog ~ disadv, data = d))["disadv"]),
    sapply(ws, function(w) unname(coef(lm_weightit(cog ~ disadv, data = d, weightit = w))["disadv"])))
}
## seeds <- c(1001:1014, 1016:1021, 1031:1036, 1046:1051)   # the 32 samples saved
## sims_all <- t(sapply(seeds, run_all_once))
## write.csv(sims_all, "sim-all-methods.csv", row.names = FALSE)

## Plot the estimates from the saved samples
sims_all <- read.csv("sim-all-methods.csv", check.names = FALSE)
est_long <- data.frame(
  method = factor(rep(colnames(sims_all), each = nrow(sims_all)), levels = rev(colnames(sims_all))),
  est    = unlist(sims_all))
est_mean <- aggregate(est ~ method, data = est_long, FUN = mean)
p_est <- ggplot(est_long, aes(est, method)) +
  geom_vline(xintercept = -0.20, linetype = "dashed", colour = "grey30") +
  geom_jitter(height = 0.15, width = 0, alpha = 0.3, colour = "grey45", size = 1.3) +
  geom_point(data = est_mean, size = 4, colour = "#0072B2") +
  geom_text(data = est_mean, aes(label = sprintf("%.2f", est)), nudge_y = 0.38, size = 3.6) +
  theme_minimal(base_size = 13) +
  labs(x = "Estimated effect on cognition (SD)", y = NULL,
       title = paste("Estimates across", nrow(sims_all), "simulated samples, by method"),
       subtitle = "Grey dots = one sample each, blue = average. Dashed line = true effect (-0.20)")
ggsave("methods-estimates.png", p_est, width = 9, height = 5, dpi = 200)
