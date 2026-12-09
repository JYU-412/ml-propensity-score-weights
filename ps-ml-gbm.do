* Machine learning propensity score weights in Stata: GBM with pystacked
* Example code: test and adapt it before use. Needs Stata 16 or later, Python, and scikit-learn 0.24 or newer
* (see -help pystacked-). Uses neighborhood_sim.csv, made by ps-ml-example.R.

ssc install pystacked
import delimited using neighborhood_sim.csv, clear

* Gradient boosting propensity score
pystacked disadv age female educ wealth chronic, type(class) methods(gradboost) pyseed(2026)
predict double ps, pr

* ATE weights
generate double w = cond(disadv == 1, 1/ps, 1/(1 - ps))
summarize w, detail

* Standardized mean differences after weighting
foreach v of varlist age female educ wealth chronic {
    quietly summarize `v' if disadv == 1 [aw = w]
    local m1 = r(mean)
    quietly summarize `v' if disadv == 0 [aw = w]
    local m0 = r(mean)
    quietly summarize `v' if disadv == 1
    local v1 = r(Var)
    quietly summarize `v' if disadv == 0
    local v0 = r(Var)
    display "`v'" _col(12) %6.3f (`m1' - `m0') / sqrt((`v1' + `v0') / 2)
}

* Weighted outcome model
regress cog disadv [pw = w], vce(robust)
