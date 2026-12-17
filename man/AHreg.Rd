\name{AHreg}
\alias{AHreg}
\title{Average Hazard Regression}
\usage{
AHreg(formula, tau, data, link = "log",
      conf.int = 0.95, cens_strata = NULL)
}
\arguments{
  \item{formula}{A formula with a \code{survival::Surv} response. Use
  \code{Surv(time, status)} for right censoring or
  \code{Surv(entry, time, status)} for left truncation and right censoring.}
  \item{tau}{A finite positive truncation time.}
  \item{data}{A data frame.}
  \item{link}{The \code{"log"} or \code{"identity"} link.}
  \item{conf.int}{Confidence level in \code{(0, 1)}.}
  \item{cens_strata}{Optional grouping columns supplied as a character vector.
  Multiple columns define joint strata.}
}
\description{
Fits average hazard regression to right-censored or left-truncated,
right-censored data through a single interface.
}
\details{
Right-censored inference uses the influence function in Appendix A.3 (S10),
with the censoring-weight contribution added to the direct contribution.
Left-truncated inference uses a directly calculated simple sandwich variance
that treats the estimated weights as fixed. In both cases, weights are
estimated separately within groups specified by \code{cens_strata}. The
right-censoring correction uses jumps at \code{pmin(time, tau)}.
Events at \code{tau} count. At least one event at or before \code{tau}
is required. Offsets are unsupported.
}
\value{
An object of class \code{AHreg}. The \code{result} component contains coefficient
point estimates (\code{Est}), standard errors, confidence limits, z statistics,
and two-sided p values. With the log link, it also contains \code{exp(beta)}, the
exponentiated point estimates. The same table is displayed by \code{print()} and
\code{summary()}. Standard errors, confidence limits, and z statistics use
the coefficient scale.
}
\references{
Uno H, Tian L, Horiguchi M, Hattori S, Kehl KL (2024). Regression models for
average hazard. \emph{Biometrics}, 80(2), ujae037.
\doi{10.1093/biomtc/ujae037}
}
\examples{
# Right-censored data with group-dependent censoring
d_rc <- data.frame(
  time = c(1, 2, 3, 5, 6, 1.5, 2.5, 4, 5.5, 7),
  status = c(1, 1, 0, 1, 0, 1, 0, 1, 1, 0),
  arm = factor(rep(c("A", "B"), each = 5))
)
fit_rc <- AHreg(survival::Surv(time, status) ~ arm, tau = 5,
                data = d_rc, cens_strata = "arm")

# Left-truncated and right-censored data
d_lt <- data.frame(
  entry = c(0, .2, .5, .7, 1, 1.2, 1.5, 1.8, 2, 2.2),
  time = c(2, 3, 4, 5, 6, 3.5, 4.5, 5.5, 6.5, 7),
  status = c(1, 0, 1, 1, 0, 1, 0, 1, 1, 0),
  arm = factor(rep(c("A", "B"), each = 5))
)
fit_lt <- AHreg(survival::Surv(entry, time, status) ~ 1, tau = 4,
                data = d_lt, cens_strata = "arm")

# Methods for AHreg fits
print(fit_rc)
summary(fit_lt)
coef(fit_rc)
vcov(fit_rc)
fitted(fit_lt)
}
