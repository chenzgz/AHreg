# AHreg

`AHreg` fits average hazard (AH) regression models for right-censored data, with or without left truncation (delayed entry). Choose a follow-up horizon and estimate **rate ratios**, **rate differences**, or **absolute event rates** over that window. The model does not require proportional hazards.

The average hazard is the probability of an event by the chosen horizon divided by the expected event-free time accumulated up to that horizon. If time is measured in years, multiply the fitted rate by 100 to report events per 100 person-years.

## Installation

Requires R 4.1.0 or later. Run the installation commands once.

```r
install.packages("remotes")
remotes::install_github("chenzgz/AHreg")
install.packages("mstate")  # Only needed for the example data
```

## Choose the right formula

Use one row per person. Code `status` as 1 for an event and 0 for censoring.

| Follow-up design | Response in the formula |
|---|---|
| Everyone is observed from the time origin | `Surv(time, status)` |
| Some participants enter after the time origin | `Surv(entry, time, status)` |

Measure `entry`, `time`, and `tau` from the **same origin** and in the same units. For someone who enters 2 years after infection and dies 8 years after infection, use `entry = 2`, `time = 8`, and `status = 1`. Supply the observed exit time directly. The package applies the horizon internally and counts events at `tau`.

## Walkthrough with HIV data

Run the following sections in order. We will estimate mortality over the first 13 years after HIV infection and compare rates by age at infection and CCR5 genotype.

### 1. Prepare the data

The `aidssi2` dataset records entry and exit in years since infection. Keep complete records for the variables used in the analysis, set WW as the reference genotype, and express age in decades so that one unit represents 10 years.

```r
library(AHreg)
library(survival)
data("aidssi2", package = "mstate")

vars <- c("entry.time", "death.time", "death.stat", "age.inf", "ccr5")
hiv <- na.omit(aidssi2[vars])
hiv$ccr5 <- relevel(factor(hiv$ccr5), ref = "WW")
hiv$age10 <- hiv$age.inf / 10

stopifnot(all(hiv$entry.time < hiv$death.time),
          all(hiv$death.stat %in% c(0, 1)))
```

### 2. Choose the horizon and weighting groups

Use `tau` to specify the end of the window. Here, 13 means 13 years **since infection**, regardless of when a participant entered the study.

If entry or censoring patterns differ by age, estimate observation weights separately by age group. Keep age continuous in the regression so the coefficient still describes a 10-year increase.

```r
tau <- 13
hiv$age_group <- cut(hiv$age.inf, c(-Inf, 30, 40, Inf),
                     right = FALSE, labels = c("<30", "30-39", "40+"))

# Check how many people in each group are still at risk at the horizon.
with(hiv, table(age_group, at_risk = entry.time < tau & death.time >= tau))
```

Inspect the `TRUE` column. Small risk sets can lead to unstable weights. Check support throughout the window, especially near the time origin for delayed-entry data.

### 3. Fit the model

```r
model <- Surv(entry.time, death.time, death.stat) ~ age10 + ccr5
fit <- AHreg(model, tau = tau, data = hiv,
             link = "log", cens_strata = "age_group")

stopifnot(fit$converged)
summary(fit)
```

The formula selects the predictors of mortality. The argument `cens_strata` selects the groups used to estimate weights. It does not add predictors to the formula. Omit it to estimate one set of weights for the whole sample when a common observation mechanism is appropriate.

### 4. Report adjusted rate ratios and confidence intervals

With the log link, `summary(fit)` displays ratios in `exp(beta)`. The confidence limits are on the log scale. Exponentiate both limits to put them on the same scale as the ratios.

```r
b <- coef(fit)
se <- sqrt(diag(vcov(fit)))
z <- qnorm(0.975)
ratios <- exp(cbind(AH_ratio = b, lower_95 = b - z * se,
                    upper_95 = b + z * se))
round(ratios[c("age10", "ccr5WM"), ], 3)
```

- **age10** — At the same genotype, a 10-year increase in age at infection is associated with a 32% higher average mortality rate (AH ratio 1.321, 95% CI 1.083–1.611).
- **ccr5WM** — At the same age at infection, the estimated average mortality rate for WM is about 47% of the rate for WW (AH ratio 0.472, 95% CI 0.308–0.724).

Both comparisons refer to the full 13-year window. They describe rates per person-time, not probabilities of death.

### 5. Calculate absolute rates

Use `fitted(fit)` for participants in the analysis. For new profiles, construct the same design matrix used for fitting and apply the inverse link.

```r
head(100 * fitted(fit))

profiles <- expand.grid(age_years = c(30, 40), ccr5 = levels(hiv$ccr5))
profiles$ccr5 <- factor(profiles$ccr5, levels = levels(hiv$ccr5))
profiles$age10 <- profiles$age_years / 10
Z <- model.matrix(~ age10 + ccr5, profiles)
stopifnot(identical(colnames(Z), names(b)))
profiles$deaths_per_100_py <- round(100 * exp(drop(Z %*% b)), 2)
profiles[c("age_years", "ccr5", "deaths_per_100_py")]
```

For example, at age 30 the fitted rates are approximately 6.70 deaths per 100 person-years for WW and 3.17 for WM.

### 6. Estimate rate differences instead

Use the identity link when the question is how many more or fewer events occur per unit of person-time. Fit a separate model and read the coefficients directly.

```r
diff_fit <- AHreg(model, tau = tau, data = hiv,
                  link = "identity", cens_strata = "age_group")
stopifnot(diff_fit$converged)
100 * coef(diff_fit)[c("age10", "ccr5WM")]
range(fitted(diff_fit))
```

For example, the scaled WM coefficient is −3.89. At the same age at infection, the model estimates 3.89 fewer deaths per 100 person-years for WM than for WW. The identity link can produce negative fitted rates. Check the range before interpreting the model.

## Using your own data

| Argument | How to use it |
|---|---|
| `formula` | Supply a supported `Surv` response and predictors. Use `~ 1` for an intercept-only model. |
| `tau` | Choose a positive, finite horizon with at least one event by that time and adequate follow-up. |
| `data` | Provide a data frame. Handle missing values consistently across model and weighting variables before fitting. |
| `link` | Use `"log"` (default) for ratios or `"identity"` for differences. |
| `conf.int` | Confidence level for Wald intervals, default `0.95`. Match the critical value in Step 4 if you change it. |
| `cens_strata` | Use `NULL` (default) for pooled weights, one column name for a single grouping variable, or a vector of names for joint strata. |

**Before reporting results**, check `fit$converged`, inspect `summary(fit$ipcw)` for extreme weights, and review `fit$variance.method`. Right-censored models account for estimation of censoring weights through an influence function. Delayed-entry models use a sandwich variance that treats estimated weights as fixed.

The analysis requires adequate observation probabilities and appropriate independence assumptions. For right censoring, assess whether independent censoring is plausible within the weighting groups. With delayed entry, assess whether event time is independent of entry and censoring jointly given the covariates, and whether survival can be estimated from the time origin.

Run `?AHreg` for the function reference.
