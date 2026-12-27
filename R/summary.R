#' Summary measures of a bivariate meta-analysis
#'
#' Estimates and confidence intervals for the median sensitivity and
#' specificity, the heterogeneity between studies, the area under the summary
#' ROC curve and the likelihood ratios, returned as a data frame that is easy
#' to use in further computation.
#'
#' @param object a fit of class `"mada2"`.
#' @param level confidence level.
#' @param ... not used.
#'
#' @details
#' The rows of `estimates` are
#' \describe{
#'   \item{`sens`, `spec`}{median sensitivity and specificity,
#'     \eqn{\mathrm{expit}(\mu)} and \eqn{\mathrm{expit}(\nu)};}
#'   \item{`tau.sens`, `tau.spec`}{between-study standard deviations of the
#'     logit sensitivity and specificity;}
#'   \item{`rho`}{correlation between the two logits;}
#'   \item{`MOR.sens`, `MOR.spec`}{median odds ratios between two randomly
#'     chosen studies, \eqn{\exp\{2^{1/2}\Phi^{-1}(0.75)\tau\}};}
#'   \item{`I2.sens`, `I2.spec`}{proportion of the total variance of the
#'     observed logits that is due to heterogeneity, with the average binomial
#'     variance computed under the model (no interval);}
#'   \item{`AUC`}{area under the summary ROC curve, see [AUC()];}
#'   \item{`DOR`, `LRpos`, `LRneg`}{diagnostic odds ratio and positive and
#'     negative likelihood ratios at the median sensitivity and specificity.}
#' }
#' Intervals are computed on the scale given in the column `scale` with the
#' standard error `std.error` and a \eqn{t} quantile with `df` degrees of
#' freedom, and then transformed back. A scale estimated at zero or a
#' correlation estimated at \eqn{\pm1} has no interval, and the summary ROC
#' curve and its area are not determined when a scale is estimated at zero.
#'
#' @return An object of class `"summary.mada2"`: a list with the data frame
#'   `estimates` (columns `measure`, `estimate`, `conf.low`, `conf.high`,
#'   `std.error`, `scale` and `df`), the log likelihood, AIC and BIC, the
#'   numbers of studies and the call. `as.data.frame()` extracts `estimates`.
#' @examples
#' fit <- mada2(subset(breastimaging, modality == "Ultrasound"))
#' s <- summary(fit)
#' s
#'
#' # use the numbers in a program
#' est <- s$estimates
#' est[est$measure == "sens", c("estimate", "conf.low", "conf.high")]
#' @export
summary.mada2 <- function(object, level = 0.95, ...) {
  stopifnot(is.numeric(level), length(level) == 1L, level > 0, level < 1)
  p <- object$par
  V <- object$vcov
  est <- object$estimated
  df <- object$df
  bd <- at_boundary(object)
  t1 <- exp(p[[3]]); t0 <- exp(p[[4]])
  row <- function(measure, value, se, scale, dfm, back) {
    q <- tq(level, dfm)
    data.frame(measure = measure, estimate = back(value), conf.low = back(value - q * se),
               conf.high = back(value + q * se), std.error = se, scale = scale, df = dfm,
               stringsAsFactors = FALSE)
  }
  se <- sqrt(diag(V))
  se[!est] <- NA
  mor <- sqrt(2) * stats::qnorm(0.75)
  rows <- list(
    row("sens", p[[1]], se[[1]], "logit", df[["sens"]], expit),
    row("spec", p[[2]], se[[2]], "logit", df[["spec"]], expit),
    row("tau.sens", p[[3]], se[[3]], "log", df[["sens"]], exp),
    row("tau.spec", p[[4]], se[[4]], "log", df[["spec"]], exp),
    row("rho", p[[5]], se[[5]], "atanh", df[["joint"]], tanh),
    row("MOR.sens", p[[3]], se[[3]], "log", df[["sens"]], function(l) exp(mor * exp(l))),
    row("MOR.spec", p[[4]], se[[4]], "log", df[["spec"]], function(l) exp(mor * exp(l))))
  if (bd[["tau.sens"]]) rows[[3]]$estimate <- 0
  if (bd[["tau.spec"]]) rows[[4]]$estimate <- 0
  if (bd[["tau.sens"]]) rows[[6]]$estimate <- 1
  if (bd[["tau.spec"]]) rows[[7]]$estimate <- 1
  if (object$n[["complete"]] == 0L) rows[[5]]$estimate <- NA_real_
  # I-squared with the average binomial variance under the model
  d <- object$data
  within <- function(m, t, n) (exp(t^2 / 2 + m) + exp(t^2 / 2 - m) + 2) * mean(1 / n)
  i2 <- function(m, t, n) t^2 / (t^2 + within(m, t, n))
  na <- function(measure, value, scale = "identity")
    data.frame(measure = measure, estimate = value, conf.low = NA_real_, conf.high = NA_real_,
               std.error = NA_real_, scale = scale, df = NA_real_, stringsAsFactors = FALSE)
  rows <- c(rows, list(
    na("I2.sens", if (bd[["tau.sens"]]) 0 else i2(p[[1]], t1, d$n1[d$n1 > 0])),
    na("I2.spec", if (bd[["tau.spec"]]) 0 else i2(p[[2]], t0, d$n0[d$n0 > 0]))))
  # area under the summary ROC curve
  a <- auc_logit(object)
  rows <- c(rows, list(row("AUC", a[[1]], a[[2]], "logit", df[["joint"]], expit)))
  # diagnostic odds ratio and likelihood ratios at the medians (delta method, log scale)
  se1 <- expit(p[[1]]); sp1 <- expit(p[[2]])
  V2 <- V[1:2, 1:2]
  lin <- function(g) if (anyNA(V2)) NA_real_ else sqrt(drop(t(g) %*% V2 %*% g))
  rows <- c(rows, list(
    row("DOR", p[[1]] + p[[2]], lin(c(1, 1)), "log", df[["joint"]], exp),
    row("LRpos", log(se1) - log1p(-sp1), lin(c(1 - se1, sp1)), "log", df[["joint"]], exp),
    row("LRneg", log1p(-se1) - log(sp1), lin(c(-se1, -(1 - sp1))), "log", df[["joint"]], exp)))
  tab <- do.call(rbind, rows)
  rownames(tab) <- NULL
  ll <- stats::logLik(object)
  structure(list(estimates = tab, level = level, logLik = as.numeric(ll),
                 AIC = stats::AIC(ll), BIC = stats::BIC(ll), n = object$n, df = object$df,
                 boundary = bd, header = describe_fit(object), call = object$call),
            class = "summary.mada2")
}

#' @export
print.summary.mada2 <- function(x, digits = 3, ...) {
  cat("Call:  ", paste(deparse(x$call), collapse = "\n"), "\n\n", sep = "")
  cat(x$header, "\n\n", sep = "")
  tab <- x$estimates
  grp <- list("Summary accuracy" = c("sens", "spec", "AUC", "DOR", "LRpos", "LRneg"),
              "Heterogeneity between studies" = c("tau.sens", "tau.spec", "rho", "MOR.sens",
                                                  "MOR.spec", "I2.sens", "I2.spec"))
  for (g in names(grp)) {
    cat(g, ":\n", sep = "")
    print_estimates(tab[match(grp[[g]], tab$measure), ], x$level, digits)
    cat("\n")
  }
  if (any(x$boundary)) {
    lab <- c(tau.sens = "the SD of logit sensitivity at zero",
             tau.spec = "the SD of logit specificity at zero",
             rho = "the correlation at -1 or 1")
    cat("Note: ", paste(lab[x$boundary], collapse = ", "),
        " (treated as known in the standard errors).\n\n", sep = "")
  }
  v <- formatC(c(logLik = x$logLik, AIC = x$AIC, BIC = x$BIC), digits = digits, format = "f")
  print(v, quote = FALSE)
  invisible(x)
}

#' @export
as.data.frame.summary.mada2 <- function(x, ...) x$estimates
