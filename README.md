# Machine learning propensity score weights: R and Stata examples

Code and simulated data for the blog post [Machine learning propensity scores: when they help, and how to check](https://www.jiao-yu.me/post/ml-propensity-scores/).

The example uses simulated data that looks like a neighborhood study: 2,000 older adults, an indicator for living in a disadvantaged neighborhood, and a cognition score in standard deviation units. Because the data are simulated, the true effect is known (-0.20 SD), so you can see how close each set of weights gets.

## Files

| File | What it does |
|---|---|
| [`ps-ml-example.R`](ps-ml-example.R) | Simulates the data, builds logistic regression and GBM weights, checks balance with cobalt, and estimates the effect. Also plots the results of 60 simulated samples. |
| [`ps-ml-more-methods.R`](ps-ml-more-methods.R) | Adds random forest, BART, lasso and Super Learner weights on the same data, and compares balance and estimates across all six methods. |
| [`ps-ml-gbm.do`](ps-ml-gbm.do) | A Stata version with GBM weights through `pystacked`. Shared as an example; it still needs testing and adaptation. |
| [`neighborhood_sim.csv`](neighborhood_sim.csv) | The simulated data (one row per person). |
| [`sim-60-estimates.csv`](sim-60-estimates.csv) | Saved estimates from 60 simulated samples (unweighted, logistic, GBM). |
| [`sim-all-methods.csv`](sim-all-methods.csv) | Saved estimates from 32 simulated samples for all six methods. |

## Variables in `neighborhood_sim.csv`

- `disadv`: 1 if the person lives in a disadvantaged neighborhood, 0 if not (the treatment)
- `cog`: cognition score, in standard deviation units (the outcome)
- `age`: age in years, 65 to 95
- `female`: 1 for women, 0 for men
- `educ`: years of education, 6 to 20
- `wealth`: household wealth, standardized so 0 is about average
- `chronic`: number of chronic conditions

## How to run

Download or clone this repository, set R's working directory to the folder, and run the scripts in order:

```r
install.packages(c("WeightIt", "cobalt", "gbm", "ggplot2", "gridExtra",
                   "ranger", "dbarts", "glmnet", "SuperLearner"))
source("ps-ml-example.R")
source("ps-ml-more-methods.R")
```

`ps-ml-example.R` takes a few seconds and `ps-ml-more-methods.R` takes a minute or two. Each script saves its plots as PNG files in the same folder. The repeated simulations are slow, so they are commented out and the saved results in the CSV files are used for the plots instead.

The Stata do-file needs Stata 16 or later, Python and scikit-learn 0.24 or newer (see `help pystacked`). Run it from the same folder so it can find `neighborhood_sim.csv`.

## Software

Tested with R 4.5.3, WeightIt 2.2.0, cobalt 5.1.0, gbm 2.3.1, ranger 0.18.0, dbarts 0.9.33, glmnet 5.0 and SuperLearner 2.0-41. The Stata code is shared as an example and still needs testing and adaptation. Machine learning weights are much easier to run in R than in Stata.

## References

- McCaffrey DF, Ridgeway G, Morral AR. Propensity score estimation with boosted regression for evaluating causal effects in observational studies. *Psychological Methods*. 2004;9(4):403-425. https://doi.org/10.1037/1082-989X.9.4.403
- Lee BK, Lessler J, Stuart EA. Improving propensity score weighting using machine learning. *Statistics in Medicine*. 2010;29(3):337-346. https://doi.org/10.1002/sim.3782
- Ahrens A, Hansen CB, Schaffer ME. pystacked: Stacking generalization and machine learning in Stata. https://arxiv.org/abs/2208.10896
- Yu J, Cudjoe TKM, Mathis WS, Chen X. Uncovering the biological toll of neighborhood disorder trajectories: a machine learning based weighting analysis of biomarkers in older adults. *Journals of Gerontology: Series B*. 2026;81(2). https://doi.org/10.1093/geronb/gbaf242
