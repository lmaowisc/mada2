#' Summary ROC curve
#'
#' Sensitivity on the summary receiver operating characteristic (ROC) curve at
#' given false positive rates, with pointwise confidence intervals.
#'
#' @param fit a fit of class `"mada2"`.
#' @param fpr false positive rates (one minus specificity) strictly between 0
#'   and 1.
#' @param level confidence level.
#' @param ... further arguments passed to methods.
#'
#' @details
#' The curve is that of the hierarchical summary ROC model (Rutter and
#' Gatsonis, 2001; Harbord et al., 2007),
#' \deqn{\mathrm{ROC}(x) = \mathrm{expit}\left[\mu +
#' \frac{\tau_\mu}{\tau_\nu}\{\mathrm{logit}(x) + \nu\}\right],}
#' which passes through the median false positive rate and sensitivity and does
#' not depend on the correlation. Intervals are computed on the logit scale by
#' the delta method. The curve is not determined when a scale is estimated at
#' zero, in which case `NA` is returned with a warning.
#'
#' @return A data frame with columns `fpr`, `sens`, `conf.low`, `conf.high`
#'   and `std.error` (of the logit of `sens`).
#' @references
#' Rutter CM, Gatsonis CA (2001). A hierarchical regression approach to
#' meta-analysis of diagnostic test accuracy evaluations. *Statistics in
#' Medicine*, 20, 2865-2884. \doi{10.1002/sim.942}
#'
#' Harbord RM, Deeks JJ, Egger M, Whiting P, Sterne JAC (2007). A unification
#' of models for meta-analysis of diagnostic accuracy studies. *Biostatistics*,
#' 8, 239-251. \doi{10.1093/biostatistics/kxl004}
#' @seealso [AUC()], [plot.mada2()]
#' @examples
#' fit <- mada2(subset(breastimaging, modality == "Ultrasound"))
#' # sensitivity at 95% and 90% specificity
#' sroc(fit, fpr = c(0.05, 0.10))
#' @export
sroc <- function(fit, ...) UseMethod("sroc")

#' @rdname sroc
#' @export
sroc.mada2 <- function(fit, fpr = seq(0.01, 0.99, by = 0.01), level = 0.95, ...) {
  stopifnot(is.numeric(fpr), all(fpr > 0), all(fpr < 1))
  p <- fit$par
  if (any(at_boundary(fit)[c("tau.sens", "tau.spec")])) {
    warning("A scale is estimated at zero, so the summary ROC curve is not determined.", call. = FALSE)
    return(data.frame(fpr = fpr, sens = NA_real_, conf.low = NA_real_, conf.high = NA_real_,
                      std.error = NA_real_))
  }
  r <- exp(p[[3]] - p[[4]])
  c0 <- logit(fpr) + p[[2]]
  val <- p[[1]] + r * c0
  G <- cbind(1, r, r * c0, -r * c0, 0)          # gradient in the working parameters
  se <- sqrt(rowSums((G %*% fit$vcov) * G))
  q <- tq(level, fit$df[["joint"]])
  data.frame(fpr = fpr, sens = expit(val), conf.low = expit(val - q * se),
             conf.high = expit(val + q * se), std.error = se)
}

#' Area under the summary ROC curve
#'
#' Area under the summary ROC curve of a bivariate meta-analysis, with a
#' confidence interval computed on the logit scale by the delta method.
#'
#' @param x a fit of class `"mada2"`.
#' @param level confidence level.
#' @param ... further arguments passed to methods.
#' @return A data frame with one row and columns `estimate`, `conf.low`,
#'   `conf.high`, `std.error` (of the logit of the area) and `df`.
#' @seealso [sroc()]
#' @examples
#' fit <- mada2(subset(breastimaging, modality == "Ultrasound"))
#' AUC(fit)
#' @export
AUC <- function(x, ...) UseMethod("AUC")

#' @rdname AUC
#' @export
AUC.mada2 <- function(x, level = 0.95, ...) {
  a <- auc_logit(x)
  q <- tq(level, x$df[["joint"]])
  data.frame(estimate = expit(a[[1]]), conf.low = expit(a[[1]] - q * a[[2]]),
             conf.high = expit(a[[1]] + q * a[[2]]), std.error = a[[2]], df = x$df[["joint"]])
}

# Area under the curve by the trapezoidal rule after the substitution
# x = expit(z), with its gradient in the working parameters.
.auc_grid <- local({
  z <- seq(-40, 40, by = 0.02)
  w <- stats::dlogis(z)
  list(z = z, w = w / sum(w))
})

auc_value <- function(mu, nu, t1, t0) {
  sum(.auc_grid$w * expit(mu + t1 / t0 * (.auc_grid$z + nu)))
}

# Logit of the area and its standard error.
auc_logit <- function(object) {
  p <- object$par
  if (any(at_boundary(object)[c("tau.sens", "tau.spec")])) return(c(NA_real_, NA_real_))
  z <- .auc_grid$z; w <- .auc_grid$w
  r <- exp(p[[3]] - p[[4]])
  c0 <- z + p[[2]]
  R <- expit(p[[1]] + r * c0)
  A <- sum(w * R)
  qd <- w * R * (1 - R)
  g <- c(sum(qd), r * sum(qd), r * sum(qd * c0), -r * sum(qd * c0), 0) / (A * (1 - A))
  V <- object$vcov
  c(logit(A), if (anyNA(V)) NA_real_ else sqrt(drop(t(g) %*% V %*% g)))
}
