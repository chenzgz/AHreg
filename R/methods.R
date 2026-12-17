coef.AHreg <- function(object, ...) object$beta

vcov.AHreg <- function(object, ...) object$beta.var

fitted.AHreg <- function(object, ...) object$predicted

print.AHreg <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("Average hazard regression\n")
  cat("Response:", if (all(x$entry == 0)) "right-censored" else
        "left-truncated and right-censored", "\n")
  cat("Link:", x$link, " | tau:", x$tau,
      " | censoring strata:", x$nstrata, "\n")
  cat("Variance:", x$variance.method, "\n\n")
  print(x$result, digits = digits)
  invisible(x)
}

summary.AHreg <- function(object, ...) {
  ans <- list(
    call = object$formula,
    coefficients = object$result,
    link = object$link,
    tau = object$tau,
    n = length(object$time),
    nstrata = object$nstrata,
    variance.method = object$variance.method
  )
  class(ans) <- "summary.AHreg"
  ans
}

print.summary.AHreg <- function(x,
                                digits = max(3L, getOption("digits") - 3L),
                                ...) {
  cat("Formula:\n")
  print(x$call)
  cat("\nLink:", x$link, " | tau:", x$tau,
      " | n:", x$n, " | censoring strata:", x$nstrata, "\n")
  cat("Variance:", x$variance.method, "\n\n")
  print(x$coefficients, digits = digits)
  invisible(x)
}
