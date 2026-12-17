# AHreg

## Install from GitHub

```r
install.packages("remotes")  # Run once
remotes::install_github("chenzgz/AHreg")
```

## Examples

```r
library(AHreg)
library(survival)

d <- data.frame(
  entry = c(0, .2, .5, .7, 1, 1.2, 1.5, 1.8, 2, 2.2),
  time = c(2, 3, 4, 5, 6, 3.5, 4.5, 5.5, 6.5, 7),
  status = c(1, 0, 1, 1, 0, 1, 0, 1, 1, 0),
  arm = factor(rep(c("A", "B"), each = 5))
)

# Right censoring
summary(AHreg(Surv(time, status) ~ arm, tau = 5, data = d))

# Left truncation and right censoring
summary(AHreg(Surv(entry, time, status) ~ 1, tau = 4, data = d,
              cens_strata = "arm"))
```
