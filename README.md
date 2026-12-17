# AHreg

**Average hazard regression for left-truncated and right-censored data**

`AHreg` estimates adjusted **average hazard (AH) ratios and differences** over a prespecified time window. It does not require proportional hazards. This package accompanies the manuscript *Average hazard regression for left-truncated and right-censored data*.

[Installation](#installation) · [Methods](#methods) · [Simulation findings](#simulation-findings) · [Breast cancer](#breast-cancer) · [HIV cohort](#hiv-cohort) · [Practical checks](#practical-checks)

## Installation

```r
install.packages("remotes")  # Once, if needed
remotes::install_github("chenzgz/AHreg")
install.packages("mstate")   # Only for the HIV example
```

Run the examples in order. Both datasets are publicly available through R packages.

## Methods

### What does the model estimate?

For event time $T$, covariates $Z$, and horizon $\tau$, the average hazard with survival weight is

$$
\mathrm{AH}(\tau\mid Z)
= \frac{\Pr(T\leq\tau\mid Z)}{E[\min(T,\tau)\mid Z]}
= \frac{1-S(\tau\mid Z)}{\int_0^\tau S(t\mid Z)\,dt}.
$$

The numerator is the probability of an event by the horizon. The denominator is restricted mean survival time. Their ratio is the event rate per unit of person-time that would be observed without random censoring. For example, an event probability of 0.20 and a restricted mean survival time of 4 years give 5 events per 100 person-years.

The regression model relates this rate to covariates through a link function. For a one-unit increase in a covariate, holding the others fixed and assuming no interactions:

| Argument | Interpretation | Example |
|---|---|---|
| `link = "log"` (default) | Exponentiate the coefficient to obtain an AH ratio. | A ratio of 0.70 means a 30% lower average rate over the window. |
| `link = "identity"` | The coefficient is an AH difference. | With time in years, −0.02 means 2 fewer events per 100 person-years. |

An AH ratio describes a specified window. It need not equal the instantaneous hazard ratio at any particular time. Changing `tau` changes the question.

### Why does the observation process matter?

The paper addresses three related problems. The response in the formula selects the observation model. The argument `cens_strata` controls how the weights are estimated.

| Problem | Model specification | What AHreg does |
|---|---|---|
| Follow-up may end before the outcome is known. | `Surv(time, status)` | Estimates censoring survival by reverse Kaplan–Meier and uses inverse probability of censoring weights (IPCW). |
| Participants must survive long enough to enter the study. | `Surv(entry, time, status)` | Estimates observation weights using delayed-entry risk sets and product-limit survival estimates. |
| Entry or censoring patterns differ across groups. | Add `cens_strata = "group"` to either model. | Estimates weights separately within each group, then fits a common regression model. |

**Right censoring and precision.** The paper rederives the contribution of estimated censoring weights to the influence function. In Web Appendix A.3, equation (S10), this contribution enters with a **plus sign**. The implementation evaluates the jumps of the empirical score process at `pmin(time, tau)`, including the mass at the horizon. The resulting sandwich variance accounts for estimation of the censoring distribution.

**Left truncation and selection.** At time $t$, the risk set contains individuals with $L_i < t \leq X_i$, where $L_i$ is entry time and $X_i$ is observed exit time. This keeps the original time origin and adjusts for who could be observed. Under the paper's identification conditions, entry and censoring may be dependent, and the onset process need not be stationary. For this model, version 0.1.0 uses a **simple sandwich variance treating estimated weights as fixed**.

**Group-specific weights.** A predictor in the regression formula describes how the event rate varies. A variable in `cens_strata` describes how observation varies. The same variable can serve both purposes, possibly on different scales. The HIV example illustrates this distinction.

## Simulation findings

The manuscript first examines precision under right censoring, then asks how delayed entry and group-specific observation affect bias.

- **Right censoring (Table 1).** In setting (c), with 300 participants, Weibull shape 1 and a 7-year horizon, the ratio of mean estimated SE to empirical SD for the age coefficient improved from 0.91 to 0.97. Coverage of nominal 95% Wald intervals increased from 92.14% to 93.76%. Some undercoverage remained at this sample size.
- **Delayed entry (Section 4.3).** Accounting for delayed entry reduced bias. When observation varied by group, pooled weights could leave appreciable bias even in larger samples. Estimating weights within the relevant groups reduced that bias in the scenarios studied.

These are manuscript results. The examples below illustrate the analyses with the package.

## Breast cancer

### 1. Estimate a treatment association under right censoring

The `survival::gbsg` data include 686 patients with node-positive breast cancer. The event is recurrence or death. Following Section 5.1, use a 5.5-year horizon, adjust for positive lymph nodes and progesterone receptor level, and estimate censoring weights separately by hormone therapy status.

```r
library(AHreg)
library(survival)

bc <- transform(gbsg, years = rfstime / 365, log_pgr = log1p(pgr))
rc <- AHreg(
  Surv(years, status) ~ nodes + log_pgr + hormon,
  tau = 5.5, data = bc, cens_strata = "hormon"
)
summary(rc)

# Convert the coefficient and its Wald limits to the AH ratio scale.
exp(coef(rc)["hormon"] + c(0, -1, 1) * qnorm(0.975) *
      sqrt(vcov(rc)["hormon", "hormon"]))
```

The adjusted AH ratio for hormone therapy is **0.686** (95% CI **0.522–0.901**). Over 5.5 years, the estimated average event rate was about 31% lower in the treated group at the same covariate values. This is an adjusted association.

> **Reproducibility note.** Section 5.1 reports 0.686 (0.521–0.904) using the original analysis code. Version 0.1.0 places all score contributions beyond the horizon at the horizon when computing the variance. This changes the interval slightly for these untruncated follow-up times while preserving the point estimate.

### 2. Introduce delayed entry and compare three analyses

The original cohort provides a reference. Assign half the patients, in expectation, a random entry time between 0 and 4 years. Keep only those whose observed follow-up extends beyond entry. Fit two models to **the same retained patients** to isolate the effect of accounting for entry.

```r
set.seed(20260905)
n <- nrow(bc)
bc$entry <- rbinom(n, 1, 0.5) * runif(n, 0, 4)
observed <- subset(bc, entry < years)

naive <- AHreg(
  Surv(years, status) ~ nodes + log_pgr + hormon,
  tau = 5.5, data = observed, cens_strata = "hormon"
)
delayed <- AHreg(
  Surv(entry, years, status) ~ nodes + log_pgr + hormon,
  tau = 5.5, data = observed, cens_strata = "hormon"
)
round(exp(rbind(original = coef(rc), ignoring_entry = coef(naive),
                accounting_for_entry = coef(delayed))[, -1]), 3)
```

| Analysis | Adjusted AH ratio for hormone therapy |
|---|---:|
| Original cohort | 0.686 |
| Retained patients, ignoring entry | 0.731 |
| Retained patients, accounting for entry | 0.710 |

In this draw, accounting for entry moved the estimate closer to the original cohort value. The manuscript repeated the experiment 200 times at each of three probabilities of delayed entry (0.3, 0.5 and 0.7). A single draw illustrates the design but cannot establish bias.

## HIV cohort

### 3. Allow observation probabilities to vary by age

In Section 5.2, follow-up starts at HIV infection and some participants enter later. The outcome is death within 13 years of infection. Age at infection enters the regression continuously, in decades. The weights are estimated separately for ages below 30, 30 to under 40, and 40 or older.

```r
data("aidssi2", package = "mstate")
hiv <- na.omit(aidssi2[c("entry.time", "death.time", "death.stat",
                         "age.inf", "ccr5")])
hiv$ccr5 <- relevel(factor(hiv$ccr5), ref = "WW")
hiv$age10 <- hiv$age.inf / 10
hiv$age_group <- cut(hiv$age.inf, c(-Inf, 30, 40, Inf), right = FALSE)

fit <- AHreg(
  Surv(entry.time, death.time, death.stat) ~ age10 + ccr5,
  tau = 13, data = hiv, cens_strata = "age_group"
)
exp(coef(fit))

profiles <- expand.grid(age10 = c(3, 4), ccr5 = levels(hiv$ccr5))
Z <- model.matrix(~ age10 + ccr5, profiles)
profiles$deaths_per_100_py <- round(100 * exp(drop(Z %*% coef(fit))), 2)
profiles
```

| Age at infection | WW | WM |
|---|---:|---:|
| 30 years | 6.70 | 3.17 |
| 40 years | 8.85 | 4.18 |

Values are fitted deaths per 100 person-years over the first 13 years after infection, calculated with the fitted coefficients at full precision. The manuscript reports 3.16 for WM at age 30. The model estimates an AH ratio of **1.32 per decade** at a fixed genotype and **0.47 for WM versus WW** at a fixed age. The table translates those relative associations into absolute rates.

## Practical checks

- **Time scale.** Supply one row per person. Use a common origin and unit for entry, exit and `tau`. For delayed entry, supply the exit time measured from the origin, without subtracting entry. Require `entry < time`. Code events as 1 and censoring as 0. Events at `tau` count.
- **Identification.** For right censoring, check whether independent censoring is plausible within the chosen groups. For delayed entry, the paper assumes conditional independence of event time from the pair of entry and censoring times given the covariates, with enough support to estimate survival from the origin. See Section 2 and Web Appendices A and B.
- **Support.** Choose the horizon in advance and inspect risk sets within each stratum. Sparse risk sets can produce large weights. Multiple names in `cens_strata` define joint strata, which can quickly become small.
- **Output.** Check `fit$converged` and inspect `fit$ipcw`. Use `coef(fit)` and `vcov(fit)` for coefficients and their covariance matrix. The confidence limits in `summary(fit)` are on the coefficient scale. For a log link, exponentiate both limits to report ratios. `fitted(fit)` gives individual fitted rates.
- **Further help.** Run `?AHreg` for arguments and return values. The package supports right-censored and counting-process responses for the designs above. It does not fit recurrent-event models.

