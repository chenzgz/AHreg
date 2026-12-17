library(AHreg)

# Right censoring: retain the supplied event/exposure estimating equation.
d1 <- data.frame(
  time = c(1, 2, 3, 4, 5, 6, 2.5, 3.5, 5.5, 7),
  status = c(1, 1, 0, 1, 0, 1, 1, 0, 1, 0),
  arm = factor(rep(c("A", "B"), each = 5))
)
fit1 <- AHreg(
  survival::Surv(time, status) ~ arm,
  tau = 5, data = d1, cens_strata = "arm"
)
weighted_events <- fit1$ipcw * (d1$time <= 5 & d1$status == 1)
weighted_time <- fit1$ipcw * pmin(d1$time, 5)
arm_hazards <- tapply(weighted_events, d1$arm, sum) /
  tapply(weighted_time, d1$arm, sum)
expected <- c(arm_hazards[["A"]], arm_hazards[["B"]] / arm_hazards[["A"]])
stopifnot(
  inherits(fit1, "AHreg"),
  inherits(summary(fit1), "summary.AHreg"),
  length(fitted(fit1)) == nrow(d1),
  any(grepl("exp(beta)", capture.output(print(fit1)), fixed = TRUE)),
  any(grepl("exp(beta)", capture.output(print(summary(fit1))), fixed = TRUE)),
  identical(summary(fit1)$coefficients, fit1$result),
  identical(fit1$result$Est, unname(coef(fit1))),
  identical(fit1$result[["exp(beta)"]], unname(exp(coef(fit1)))),
  isTRUE(all.equal(unname(exp(coef(fit1))), expected, tolerance = 1e-8)),
  identical(fit1$variance.method, "influence variance"),
  fit1$nstrata == 2L,
  is.finite(vcov(fit1)[1, 1])
)

# Left truncation: directly calculated simple sandwich without a GEE dependency.
d2 <- data.frame(
  entry = c(0, .2, .5, .7, 1, 1.2, 1.5, 1.8, 2, 2.2),
  time = c(2, 3, 4, 5, 6, 3.5, 4.5, 5.5, 6.5, 7),
  status = c(1, 0, 1, 1, 0, 1, 0, 1, 1, 0),
  arm = factor(rep(c("A", "B"), each = 5))
)
fit2 <- AHreg(
  survival::Surv(entry, time, status) ~ 1,
  tau = 4, data = d2, cens_strata = "arm"
)
stopifnot(
  inherits(fit2, "AHreg"),
  identical(fit2$result$Est, unname(coef(fit2))),
  identical(fit2$result[["exp(beta)"]], unname(exp(coef(fit2)))),
  identical(fit2$variance.method, "simple sandwich"),
  fit2$nstrata == 2L,
  all(is.finite(fit2$result$SE))
)

fit_identity <- AHreg(
  survival::Surv(time, status) ~ arm,
  tau = 5, data = d1, link = "identity", cens_strata = "arm"
)
stopifnot(
  identical(fit_identity$result$Est, unname(coef(fit_identity))),
  identical(names(fit_identity$result), setdiff(names(fit1$result), "exp(beta)"))
)
