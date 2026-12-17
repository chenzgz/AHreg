#' Average hazard regression
#'
#' Combines the supplied AH regression implementations. It automatically uses
#' the right-censoring implementation for `Surv(time, status)` and the
#' left-truncation/right-censoring implementation for
#' `Surv(entry, time, status)`.
#'
#' @param formula A model formula with a `survival::Surv` response.
#' @param tau The positive finite restriction time used to define the average hazard.
#' @param data A data frame containing all variables.
#' @param link Either `"log"` or `"identity"`.
#' @param conf.int Confidence coefficient for Wald confidence intervals.
#' @param cens_strata Optional name or names of categorical variables defining
#'   groups with different censoring/truncation distributions. Multiple names
#'   are combined into one interaction factor.
#'
#' @details
#' For a two-column `Surv` response, variance is calculated from the corrected
#' influence function in Appendix A.3; the censoring-weight contribution
#' is added to the direct score contribution.
#'
#' For a three-column counting-process `Surv` response, the same estimating
#' equation is solved directly and a simple sandwich variance is calculated
#' while treating the estimated weights as fixed.
#'
#' Right-censored inference uses the positive correction in Appendix A.3
#' (S10), with jumps at min(time, tau). Events at tau are included.
#'
#' @return An object of class `AHreg`. The `result` table gives coefficient
#'   point estimates in `Est` and, for the log link, their exponentiated
#'   values in `exp(beta)`.
#' @examples
#' # Right-censored data with group-dependent censoring
#' d_rc <- data.frame(
#'   time = c(1, 2, 3, 5, 6, 1.5, 2.5, 4, 5.5, 7),
#'   status = c(1, 1, 0, 1, 0, 1, 0, 1, 1, 0),
#'   arm = factor(rep(c("A", "B"), each = 5))
#' )
#' fit_rc <- AHreg(survival::Surv(time, status) ~ arm, tau = 5,
#'                 data = d_rc, cens_strata = "arm")
#'
#' # Left-truncated and right-censored data
#' d_lt <- data.frame(
#'   entry = c(0, .2, .5, .7, 1, 1.2, 1.5, 1.8, 2, 2.2),
#'   time = c(2, 3, 4, 5, 6, 3.5, 4.5, 5.5, 6.5, 7),
#'   status = c(1, 0, 1, 1, 0, 1, 0, 1, 1, 0),
#'   arm = factor(rep(c("A", "B"), each = 5))
#' )
#' fit_lt <- AHreg(survival::Surv(entry, time, status) ~ 1, tau = 4,
#'                 data = d_lt, cens_strata = "arm")
#'
#' # Methods for AHreg fits
#' print(fit_rc)
#' summary(fit_lt)
#' coef(fit_rc)
#' vcov(fit_rc)
#' fitted(fit_lt)
#' @export
AHreg <- function(formula, tau, data, link = "log", conf.int = 0.95,
                  cens_strata = NULL) {
  fmla <- stats::as.formula(formula)
  if (length(attr(stats::terms(fmla, data = data), "offset"))) {
    stop("offset() is not supported.", call. = FALSE)
  }
  mf <- stats::model.frame(fmla, data)
  response <- stats::model.response(mf)

  if (!inherits(response, "Surv")) {
    stop("Response must be a Surv object.", call. = FALSE)
  }
  if (!(link %in% c("log", "identity"))) {
    stop("Link must be 'log' or 'identity'.", call. = FALSE)
  }
  if (!is.numeric(tau) || length(tau) != 1L || !is.finite(tau) || tau <= 0) {
    stop("`tau` must be one positive finite number.", call. = FALSE)
  }
  if (length(conf.int) != 1L || !is.finite(conf.int) ||
      conf.int <= 0 || conf.int >= 1) {
    stop("`conf.int` must be strictly between 0 and 1.", call. = FALSE)
  }

  type <- attr(response, "type")
  if (!type %in% c("right", "counting")) {
    stop("Only right and counting Surv responses are supported.", call. = FALSE)
  }
  if (!any(response[, ncol(response)] == 1 &
           response[, ncol(response) - 1L] <= tau, na.rm = TRUE)) {
    stop("No events at or before tau.", call. = FALSE)
  }
  fit_model <- if (type == "right") .AHreg_right else .AHreg_left
  fit_model(fmla, response, tau, data, link, conf.int, cens_strata)
}

.AHreg_strata <- function(data, cens_strata, n) {
  if (is.null(cens_strata)) {
    return(factor(rep(1, n)))
  }
  if (!is.character(cens_strata) || length(cens_strata) < 1L) {
    stop("`cens_strata` must be NULL or one or more column names.",
         call. = FALSE)
  }
  missing_names <- setdiff(cens_strata, names(data))
  if (length(missing_names)) {
    stop("Unknown `cens_strata` column(s): ",
         paste(missing_names, collapse = ", "), call. = FALSE)
  }
  strata_data <- data[, cens_strata, drop = FALSE]
  if (anyNA(strata_data)) {
    stop("Missing values are not allowed in `cens_strata`.", call. = FALSE)
  }
  if (nrow(strata_data) != n) {
    stop("Rows used by `formula` and `cens_strata` do not match.",
         call. = FALSE)
  }
  do.call(
    interaction,
    c(unname(strata_data), list(drop = TRUE, lex.order = TRUE))
  )
}

.AHreg_right <- function(fmla, response, tau, data, link, conf.int,
                         cens_strata) {
  time <- response[, 1]
  status <- response[, 2]
  design_mat <- stats::model.matrix(fmla, data)
  n <- nrow(design_mat)
  p <- ncol(design_mat)

  kmcens2 <- function(time, status, tau) {
    # Only evaluate the censoring process on the support of min(X, tau).
    x <- pmin(time, tau)
    distinct <- sort(unique(x))
    t_len <- length(distinct)
    n_obs <- length(time)
    pos <- match(x, distinct)
    risk <- rev(cumsum(rev(tabulate(pos, nbins = t_len))))
    cens <- tabulate(pos[status == 0 & time <= tau], nbins = t_len)
    nel.wk <- cens / risk
    # G(x-) excludes censoring jumps at x.
    surv <- cumprod(c(1, 1 - nel.wk[-t_len]))
    pi_0 <- risk / n_obs
    psii <- matrix(0, n_obs, t_len)

    for (i in seq_len(n_obs)) {
      wk1_i <- as.numeric(time[i] == distinct & status[i] == 0)
      wk2_i <- as.numeric(time[i] >= distinct)
      psii[i, ] <- cumsum(wk1_i / pi_0) -
        cumsum(nel.wk * wk2_i / pi_0)
    }

    observed <- time >= tau | status == 1
    ipcw <- numeric(n_obs)
    ipcw[observed] <- 1 / surv[pos[observed]]

    list(ipcw = ipcw, psii = psii, distinct = distinct)
  }

  strata <- .AHreg_strata(data, cens_strata, n)
  unique_strata <- levels(strata)
  nstrata <- length(unique_strata)
  wt <- rep(0, n)
  kmc_list <- vector("list", nstrata)
  names(kmc_list) <- unique_strata

  for (s in seq_len(nstrata)) {
    idx <- which(strata == unique_strata[s])
    kmc <- kmcens2(time[idx], status[idx], tau)
    wt[idx] <- kmc$ipcw
    kmc_list[[s]] <- kmc
  }

  ah_rs <- sum(status * (time <= tau)) / sum(pmin(time, tau))
  beta <- if (link == "log") {
    c(log(ah_rs), rep(0, p - 1))
  } else {
    c(ah_rs, rep(0, p - 1))
  }

  max_iter <- 20
  criterion <- 1e-15
  converged <- FALSE

  for (ii in seq_len(max_iter)) {
    if (link == "log") {
      gbeta <- exp(as.vector(design_mat %*% beta))
      zz <- gbeta * pmin(time, tau) * wt
    } else {
      gbeta <- as.vector(design_mat %*% beta)
      zz <- pmin(time, tau) * wt
    }

    yy <- (as.numeric(time <= tau) * (status == 1) -
             gbeta * pmin(time, tau)) * wt
    S_beta <- colMeans(design_mat * yy)
    A <- -t(design_mat) %*% (design_mat * zz) / n
    A_inv <- solve(A)
    diff_beta <- A_inv %*% S_beta
    beta <- beta - diff_beta

    if (sum(diff_beta^2) <= criterion) {
      converged <- TRUE
      break
    }
  }

  gbeta <- if (link == "log") {
    exp(as.vector(design_mat %*% beta))
  } else {
    as.vector(design_mat %*% beta)
  }
  yy <- (as.numeric(time <= tau) * (status == 1) -
           gbeta * pmin(time, tau)) * wt

  psii_ks <- matrix(0, nrow = n, ncol = p)
  for (s in seq_len(nstrata)) {
    idx <- which(strata == unique_strata[s])
    psii <- kmc_list[[s]]$psii
    distinct <- kmc_list[[s]]$distinct
    # Appendix A.3 (S10): dK is the within-stratum mean score
    # concentrated at each X_i min tau, including the endpoint mass.
    pos <- match(pmin(time[idx], tau), distinct)
    score <- design_mat[idx, , drop = FALSE] * yy[idx]
    dK <- rowsum(score, pos, reorder = TRUE) / length(idx)
    psii_ks[idx, ] <- psii %*% dK
  }

  Ui <- (design_mat * yy) + psii_ks
  B <- t(Ui) %*% Ui / n
  V <- A_inv %*% B %*% A_inv
  beta.var <- V / n

  .AHreg_output(
    beta, beta.var, gbeta, time, status, rep(0, n), design_mat,
    link, tau, conf.int, wt, fmla, cens_strata, strata,
    kmc_list, nstrata, "influence variance",
    A_inv, B, NULL, converged
  )
}

.AHreg_left <- function(fmla, response, tau, data, link, conf.int,
                        cens_strata) {
  L <- response[, 1]
  time <- response[, 2]
  status <- response[, 3]
  design_mat <- stats::model.matrix(fmla, data)
  orig_colnames <- colnames(design_mat)
  n <- nrow(design_mat)
  p <- ncol(design_mat)

  ipw_SR <- function(L, time, status, tau) {
    n_obs <- length(time)
    distinct_S <- unique(sort(c(time, tau)))
    t_len_S <- length(distinct_S)
    nel.wk_S <- rep(0, t_len_S)
    R_at <- rep(0, t_len_S)

    for (j in seq_len(t_len_S)) {
      d <- distinct_S[j]
      Rj <- sum(L < d & time >= d)
      dj <- sum(time == d & status == 1)
      R_at[j] <- Rj
      nel.wk_S[j] <- ifelse(Rj > 0, dj / Rj, 0)
    }

    surv_S <- rep(1, t_len_S)
    for (j in seq_len(t_len_S)) {
      surv_S[j] <- if (j == 1L) {
        1 - nel.wk_S[j]
      } else {
        surv_S[j - 1] * (1 - nel.wk_S[j])
      }
    }

    S_minus <- c(1, surv_S[-t_len_S])
    Smin_i <- rep(1, n_obs)
    Ri_i <- rep(0, n_obs)

    for (i in seq_len(n_obs)) {
      t_min <- min(time[i], tau)
      idx <- match(t_min, distinct_S)
      Smin_i[i] <- S_minus[idx]
      Ri_i[i] <- R_at[idx]
    }

    vit <- as.numeric(time < tau) * status + as.numeric(time >= tau)
    ipcw <- rep(0, n_obs)
    valid_mask <- vit == 1
    ipcw[valid_mask] <- ifelse(
      Ri_i[valid_mask] > 0,
      n_obs * Smin_i[valid_mask] / Ri_i[valid_mask],
      0
    )
    list(
      ipcw = ipcw, S_minus = S_minus, R_at = R_at,
      distinct_S = distinct_S
    )
  }

  strata <- .AHreg_strata(data, cens_strata, n)
  unique_strata <- levels(strata)
  nstrata <- length(unique_strata)
  wt <- rep(0, n)
  ipw_list <- vector("list", nstrata)
  names(ipw_list) <- unique_strata

  for (s in seq_len(nstrata)) {
    idx <- which(strata == unique_strata[s])
    ipw_s <- ipw_SR(L[idx], time[idx], status[idx], tau = tau)
    wt[idx] <- ipw_s$ipcw
    ipw_list[[s]] <- ipw_s
  }

  event <- as.numeric(time <= tau & status == 1)
  obs_time <- pmin(time, tau)

  ah_rs <- sum(status * (time <= tau)) / sum(obs_time)
  beta <- if (link == "log") {
    c(log(ah_rs), rep(0, p - 1))
  } else {
    c(ah_rs, rep(0, p - 1))
  }

  max_iter <- 20
  criterion <- 1e-15
  converged <- FALSE

  for (ii in seq_len(max_iter)) {
    if (link == "log") {
      gbeta <- exp(as.vector(design_mat %*% beta))
      zz <- gbeta * obs_time * wt
    } else {
      gbeta <- as.vector(design_mat %*% beta)
      zz <- obs_time * wt
    }

    yy <- (event - gbeta * obs_time) * wt
    S_beta <- colMeans(design_mat * yy)
    A <- -t(design_mat) %*% (design_mat * zz) / n
    A_inv <- solve(A)
    diff_beta <- A_inv %*% S_beta
    beta <- beta - diff_beta

    if (sum(diff_beta^2) <= criterion) {
      converged <- TRUE
      break
    }
  }

  gbeta <- if (link == "log") {
    exp(as.vector(design_mat %*% beta))
  } else {
    as.vector(design_mat %*% beta)
  }
  yy <- (event - gbeta * obs_time) * wt

  # Simple sandwich variance: estimated IPW weights are treated as fixed.
  Ui <- design_mat * yy
  B <- t(Ui) %*% Ui / n
  V <- A_inv %*% B %*% A_inv
  beta.var <- V / n
  dimnames(beta.var) <- list(orig_colnames, orig_colnames)

  .AHreg_output(
    beta, beta.var, gbeta, time, status, L, design_mat,
    link, tau, conf.int, wt, fmla, cens_strata, strata,
    ipw_list, nstrata, "simple sandwich",
    A_inv, B, NULL, converged
  )
}

.AHreg_output <- function(beta, beta.var, gbeta, time, status, entry,
                          design_mat, link, tau, conf.int, wt, fmla,
                          cens_strata, strata, ipw_detail, nstrata,
                          variance_method, Ainv, B, fit, converged) {
  if (!converged) warning("AHreg did not converge.", call. = FALSE)
  beta <- drop(beta)
  se <- sqrt(diag(beta.var))
  crit <- abs(stats::qnorm((1 - conf.int) / 2))
  low <- beta - crit * se
  upp <- beta + crit * se
  zstat <- beta / se
  pval <- 2 * (1 - stats::pnorm(abs(zstat)))

  result <- data.frame(
    Est = beta, SE = se, Lower = low, Upper = upp,
    Z = zstat, p = pval
  )
  colnames(result)[3:4] <- c(
    paste0("low_", conf.int), paste0("upp_", conf.int)
  )
  if (link == "log") {
    result[["exp(beta)"]] <- exp(beta)
  }
  rownames(result) <- colnames(design_mat)
  names(beta) <- colnames(design_mat)

  out <- list(
    result = result,
    beta = beta,
    beta.var = beta.var,
    Ainv = Ainv,
    B = B,
    predicted = gbeta,
    time = time,
    status = status,
    entry = entry,
    design_mat = design_mat,
    link = link,
    tau = tau,
    ipcw = wt,
    formula = fmla,
    cens_strata = cens_strata,
    strata = strata,
    nstrata = nstrata,
    ipw_detail = ipw_detail,
    variance.method = variance_method,
    fit = fit,
    converged = converged
  )
  class(out) <- "AHreg"
  out
}
