library(AHreg)
library(survival)
d <- data.frame(t = 1:6, s = c(1,0,1,1,0,1))
fit <- function(a) AHreg(Surv(t,s) ~ 1, a, d)
m <- fit(4.5)
d$s[5] <- 1
stopifnot(identical(vcov(m), vcov(fit(4.5))), is.finite(vcov(fit(7))))
# Direct evaluation of S10 with one censoring jump at 2.
x <- pmin(d$t, 4.5)
w <- c(1,0,rep(5/4,4))
score <- w * ((d$t <= 4.5 & d$s == 1) - x/6)
psi <- 6/5 * ((d$t == 2) - (d$t >= 2)/5)
q <- score + psi * mean(score * (x >= 2))
v <- sum(q^2) / sum(w*x/6)^2
stopifnot(abs(vcov(m)[1] - v) < 1e-10)
fails <- function(expr) inherits(try(expr, silent = TRUE), "try-error")
stopifnot(fails(fit(0)), fails(fit(-1)), fails(fit(.5)),
          fails(AHreg(Surv(t,s,type="left") ~ 1, 4, d)),
          fails(AHreg(Surv(t,s) ~ offset(t), 4, d)))
d$s[4] <- 0
stopifnot(is.finite(vcov(fit(4))), fit(4)$ipcw[4] == 1.25)
