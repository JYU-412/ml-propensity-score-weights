## Machine learning propensity scores in R: logistic regression vs. GBM weights
## Packages: WeightIt, cobalt, gbm, ggplot2, gridExtra
## install.packages(c("WeightIt", "cobalt", "gbm", "ggplot2", "gridExtra"))
## Tested with R 4.5.3, WeightIt 2.2.0, cobalt 5.1.0, gbm 2.3.1

library(WeightIt)
library(cobalt)

## 1. Simulated data --------------------------------------------------------
## 2,000 older adults. "disadv" = lives in a disadvantaged neighborhood,
## "cog" = cognition score in SD units. The true effect of disadv is -0.20.
## Who lives in a disadvantaged neighborhood depends on a wealth cutoff,
## an interaction between low wealth and schooling, and a curved age pattern.
## None of these shapes is in a main-effects logistic model.
simulate_neighborhood <- function(n = 2000) {
  age     <- runif(n, 65, 95)
  female  <- rbinom(n, 1, 0.55)
  educ    <- pmin(pmax(round(rnorm(n, 13, 3)), 6), 20)
  wealth  <- rnorm(n, 0.15 * (educ - 13), 1)        # standardized household wealth
  chronic <- rpois(n, 0.05 * (age - 65) + 0.5)      # number of chronic conditions
  poor    <- wealth < -0.8
  lp <- -1.2 - 0.3 * wealth + 2.0 * poor + 0.25 * poor * (12 - educ) + 0.006 * (age - 80)^2
  disadv <- rbinom(n, 1, plogis(lp))
  cog <- -0.20 * disadv - 0.04 * (age - 80) - 0.002 * (age - 80)^2 + 0.05 * (educ - 13) +
         0.10 * wealth - 0.40 * poor - 0.06 * poor * (12 - educ) - 0.05 * chronic +
         rnorm(n, 0, 0.8)
  data.frame(disadv, cog, age, female, educ, wealth, chronic)
}

set.seed(2026)
dat <- simulate_neighborhood()
write.csv(dat, "neighborhood_sim.csv", row.names = FALSE)   # same data for Stata users

## The same covariates go into both models
ps_formula <- disadv ~ age + female + educ + wealth + chronic

## 2. Weights from logistic regression ---------------------------------------
w_logit <- weightit(ps_formula, data = dat, method = "glm", estimand = "ATE")

## 3. Weights from generalized boosted models (GBM) ---------------------------
## WeightIt picks the number of trees that gives the best balance.
## criterion = "smd.max" means: make the largest standardized mean difference
## as small as possible. "ks.max" targets whole distributions instead.
set.seed(2026)
w_gbm <- weightit(ps_formula, data = dat, method = "gbm", estimand = "ATE",
                  criterion = "smd.max")

summary(w_gbm)   # weight range and effective sample size

## 4. Check balance -------------------------------------------------------------
## m  = standardized mean difference (aim for < 0.1)
## ks = Kolmogorov-Smirnov statistic, how different the whole distributions are
## poly = 2 also checks the squared terms, which the logistic model never saw
bal.tab(ps_formula, data = dat,
        weights = list(Logistic = w_logit, GBM = w_gbm),
        stats = c("m", "ks"), thresholds = c(m = 0.1),
        poly = 2, un = TRUE, s.d.denom = "pooled", binary = "std")

## One picture of balance before and after weighting (squared terms included)
nice_names <- c(age = "Age", female = "Female", educ = "Education (years)",
                wealth = "Wealth", chronic = "Chronic conditions",
                "age\u00b2" = "Age squared", "educ\u00b2" = "Education squared",
                "wealth\u00b2" = "Wealth squared", "chronic\u00b2" = "Chronic conditions squared")
p <- love.plot(ps_formula, data = dat,
               weights = list(Logistic = w_logit, GBM = w_gbm),
               stats = c("m", "ks"), abs = TRUE, poly = 2,
               thresholds = c(m = 0.1, ks = 0.1),
               s.d.denom = "pooled", binary = "std",
               var.order = "unadjusted", var.names = nice_names,
               sample.names = c("Unweighted", "Logistic regression", "GBM"),
               colors = c("#9E9E9E", "#E69F00", "#0072B2"),
               shapes = c("circle", "triangle", "square"), size = 3.5,
               title = "Covariate balance before and after weighting")
## Mark 0.1 on the x axis of both panels, then put the panels back together
plots <- lapply(attr(p, "plots"), function(g)
  g + ggplot2::scale_x_continuous(breaks = seq(0, 1, by = 0.1)))
plots[[1]] <- plots[[1]] + ggplot2::theme(legend.position = "none")
p <- gridExtra::arrangeGrob(grobs = plots, nrow = 1, widths = c(1, 1.3),
       top = grid::textGrob("Covariate balance before and after weighting",
                            gp = grid::gpar(fontsize = 15)))
ggplot2::ggsave("love-plot.png", p, width = 10, height = 5, dpi = 200)

## 5. Estimate the effect ------------------------------------------------------
## lm_weightit() gives robust standard errors. For logistic weights they also
## account for estimating the propensity score; for GBM weights they are plain robust SEs.
fit_logit <- lm_weightit(cog ~ disadv, data = dat, weightit = w_logit)
fit_gbm   <- lm_weightit(cog ~ disadv, data = dat, weightit = w_gbm)
summary(fit_logit)
summary(fit_gbm)

## 6. Optional: repeat 60 times to see bias on average (takes a few minutes) --
run_once <- function(seed) {
  set.seed(seed)
  d  <- simulate_neighborhood()
  w1 <- weightit(ps_formula, data = d, method = "glm", estimand = "ATE")
  w2 <- suppressWarnings(weightit(ps_formula, data = d, method = "gbm",
                                  estimand = "ATE", criterion = "smd.max"))
  c(unweighted = unname(coef(lm(cog ~ disadv, data = d))["disadv"]),
    logistic   = unname(coef(lm_weightit(cog ~ disadv, data = d, weightit = w1))["disadv"]),
    gbm        = unname(coef(lm_weightit(cog ~ disadv, data = d, weightit = w2))["disadv"]))
}
## sims <- t(sapply(1:60, function(s) run_once(1000 + s)))
## write.csv(sims, "sim-60-estimates.csv", row.names = FALSE)
## round(colMeans(sims), 2)   # compare with the true effect, -0.20

## Plot the estimates from the 60 saved samples
library(ggplot2)
sims <- read.csv("sim-60-estimates.csv", check.names = FALSE)
est_long <- data.frame(
  method = factor(rep(colnames(sims), each = nrow(sims)), levels = rev(colnames(sims))),
  est    = unlist(sims))
est_mean <- aggregate(est ~ method, data = est_long, FUN = mean)
p_sim <- ggplot(est_long, aes(est, method, colour = method)) +
  geom_vline(xintercept = -0.20, linetype = "dashed", colour = "grey30") +
  geom_jitter(height = 0.15, width = 0, alpha = 0.35, size = 1.6) +
  geom_point(data = est_mean, size = 4.5, colour = "black", shape = 21,
             aes(fill = method)) +
  geom_text(data = est_mean, aes(label = sprintf("Average %.2f", est)),
            nudge_y = 0.36, size = 3.8, colour = "grey20") +
  annotate("text", x = -0.205, y = 0.55, label = "True effect = -0.20",
           hjust = 1, size = 3.8, colour = "grey30") +
  scale_colour_manual(values = c("Unweighted" = "#9E9E9E",
                                 "Logistic regression" = "#E69F00", "GBM" = "#0072B2")) +
  scale_fill_manual(values = c("Unweighted" = "#9E9E9E",
                               "Logistic regression" = "#E69F00", "GBM" = "#0072B2")) +
  theme_minimal(base_size = 13) + theme(legend.position = "none") +
  labs(x = "Estimated effect on cognition (SD)", y = NULL,
       title = "Estimates across 60 simulated samples",
       subtitle = "Each small dot is one sample. Large dots are the averages.")
ggsave("sim-60-estimates.png", p_sim, width = 9, height = 4.5, dpi = 200)
