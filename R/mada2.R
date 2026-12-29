#' Bivariate meta-analysis of diagnostic accuracy with incomplete studies
#'
#' Fits the bivariate binomial-normal random-effects model for sensitivity and
#' specificity by maximum likelihood to all studies, whether or not they report
#' both measures. A study that reports only sensitivity (for example, a case
#' series) or only specificity contributes the likelihood of the counts that it
#' reports. With complete studies only, the fit is that of the standard
#' bivariate model with binomial counts.
#'
#' @param data a data frame (or an object that can be converted to one) with
#'   one row per study and the numbers of true positives, false negatives,
#'   false positives and true negatives. May be omitted if `TP`, `FN`, `FP` and
#'   `TN` are vectors of counts.
#' @param TP,FN,FP,TN names of the columns of `data` with the counts, or
#'   vectors of counts. A study that does not report specificity has `NA` (or
#'   zero) in both `FP` and `TN`; a study that does not report sensitivity has
#'   `NA` (or zero) in both `TP` and `FN`.
#' @param names study labels: a vector, or the name of a column of `data`. By
#'   default a column called `names` or `study` is used if present.
#' @param studies `"all"` (the default) for the analysis of all studies, or
#'   `"complete"` for the standard analysis restricted to the studies that
#'   report both measures.
#' @param bias design bias of the incomplete studies, as the odds ratio by
#'   which they overstate the measure that they report. The default, 1, is no
#'   bias (results missing at random). A single number applies to both kinds of
#'   incomplete studies; a named vector `c(sens = , spec = )` sets the odds
#'   ratio for the studies that report sensitivity only and specificity only.
#'   See [designbias()] for an analysis over a range of values.
#' @param level confidence level used by the print method. Other levels can be
#'   requested in [summary()][summary.mada2] and [confint()][confint.mada2].
#' @param control a list of control parameters: `maxit`, `factr` and `pgtol`
#'   are passed to the L-BFGS-B method of [stats::optim()], and `step`
#'   multiplies the spacing of the quadrature lattice (1 by default; a smaller
#'   value gives a finer lattice and can be used to check the accuracy).
#'
#' @details
#' For study \eqn{i}, the number of true positives is binomial with the
#' study-specific sensitivity \eqn{U_i}, and the number of true negatives is
#' binomial with the study-specific specificity \eqn{V_i}, where
#' \deqn{\mathrm{logit}(U_i) = \mu + \varepsilon_{\mu i}, \qquad
#' \mathrm{logit}(V_i) = \nu + \varepsilon_{\nu i},}
#' and the errors are bivariate normal with mean zero, standard deviations
#' \eqn{\tau_\mu} and \eqn{\tau_\nu} and correlation \eqn{\rho}. The median
#' sensitivity and specificity across studies are \eqn{\mathrm{expit}(\mu)} and
#' \eqn{\mathrm{expit}(\nu)}.
#'
#' The analysis of all studies is valid when the unreported results are missing
#' at random, that is, when completeness depends on accuracy only through the
#' reported results. The analysis of the complete studies requires that they be
#' missing completely at random, and discards the data of the incomplete
#' studies.
#'
#' The integrals in the likelihood are computed by an adaptive trapezoidal
#' rule, centred and scaled at the mode of the integrand of each study, and
#' the likelihood is maximized by a quasi-Newton method with
#' analytic gradients from several starting values. Standard errors are from
#' the observed information. A scale estimated at zero, or a correlation
#' estimated at \eqn{\pm 1}, is treated as known.
#'
#' Confidence intervals use quantiles of the \eqn{t} distribution, with
#' degrees of freedom equal to the number of studies that report the measure
#' minus one. Quantities that involve both measures, such as the summary ROC
#' curve, use the smaller of the two.
#'
#' @return An object of class `"mada2"`, a list with elements
#' \describe{
#'   \item{`coefficients`}{estimates of the logit median sensitivity and
#'     specificity, the two scales and the correlation;}
#'   \item{`vcov`}{covariance matrix of the working parameters (the logits,
#'     the log scales and the inverse hyperbolic tangent of the correlation);}
#'   \item{`logLik`}{maximized log likelihood;}
#'   \item{`data`}{the counts by study, with the type of each study;}
#'   \item{`n`}{numbers of studies: total, complete, reporting sensitivity and
#'     reporting specificity;}
#'   \item{`df`}{degrees of freedom of the \eqn{t} intervals;}
#'   \item{`studies`, `bias`, `level`, `control`, `convergence`, `call`}{as
#'     supplied or returned by the optimizer.}
#' }
#' Methods are available for [print()], [summary()][summary.mada2], [coef()],
#' [vcov()], [confint()][confint.mada2], [logLik()], [nobs()],
#' [predict()][predict.mada2], [plot()][plot.mada2], [forest()], [sroc()] and
#' [AUC()].
#'
#' @references
#' Mao L, Fowler AM, Weber BW. Meta-analysis of diagnostic accuracy with
#' incomplete study-level data. Manuscript.
#'
#' Reitsma JB, Glas AS, Rutjes AWS, Scholten RJPM, Bossuyt PM, Zwinderman AH
#' (2005). Bivariate analysis of sensitivity and specificity produces
#' informative summary measures in diagnostic reviews. *Journal of Clinical
#' Epidemiology*, 58, 982-990. \doi{10.1016/j.jclinepi.2005.02.022}
#'
#' Chu H, Cole SR (2006). Bivariate meta-analysis of sensitivity and
#' specificity with sparse data: a generalized linear mixed model approach.
#' *Journal of Clinical Epidemiology*, 59, 1331-1332.
#' \doi{10.1016/j.jclinepi.2006.06.011}
#'
#' @seealso [summary.mada2()], [sroc()], [AUC()], [predict.mada2()],
#'   [designbias()], [descriptives()]
#' @examples
#' us <- subset(breastimaging, modality == "Ultrasound")
#'
#' # all studies: 7 complete studies and 16 case series
#' fit <- mada2(us)
#' fit
#'
#' # the standard analysis of the complete studies
#' fit0 <- mada2(us, studies = "complete")
#' summary(fit0)$estimates
#' @export
mada2 <- function(data = NULL, TP = "TP", FN = "FN", FP = "FP", TN = "TN",
                  names = NULL, studies = c("all", "complete"), bias = 1,
                  level = 0.95, control = list()) {
  call <- match.call()
  studies <- match.arg(studies)
  stopifnot(is.numeric(level), length(level) == 1L, level > 0, level < 1, is.list(control))
  ctrl <- utils::modifyList(list(maxit = 500, factr = 1e4, pgtol = 1e-8, step = 1, screen = 2), control)
  stopifnot(is.numeric(ctrl$step), length(ctrl$step) == 1L, ctrl$step > 0, ctrl$step <= 2)
  d <- get_counts(data, TP, FN, FP, TN, names)
  if (studies == "complete") d <- d[d$type == "complete", , drop = FALSE]
  if (nrow(d) == 0L) stop("There are no complete studies.", call. = FALSE)
  if (!any(d$n1 > 0)) stop("No study reports sensitivity.", call. = FALSE)
  if (!any(d$n0 > 0)) stop("No study reports specificity.", call. = FALSE)
  rownames(d) <- NULL
  bias <- check_bias(bias)
  sh <- shifts(d, bias)
  fit <- fit_bivariate(d, sh$sh1, sh$sh0, ctrl$step, ctrl)
  if (fit$convergence != 0)
    warning("The optimizer did not report convergence (code ", fit$convergence, ").", call. = FALSE)
  if (sum(d$type == "complete") == 0L)
    warning("No study is complete, so the correlation is not identified; the two measures are analyzed separately.", call. = FALSE)
  new_mada2(fit, d, bias, studies, level, ctrl, call)
}

check_bias <- function(bias) {
  if (!is.numeric(bias) || anyNA(bias) || any(bias <= 0) || !length(bias) %in% 1:2)
    stop("'bias' must be one or two positive odds ratios.", call. = FALSE)
  if (length(bias) == 1L && is.null(names(bias))) return(c(sens = bias, spec = bias))
  out <- c(sens = 1, spec = 1)
  if (is.null(names(bias)) || !all(names(bias) %in% names(out)))
    stop("A vector 'bias' must be named: c(sens = , spec = ).", call. = FALSE)
  out[names(bias)] <- bias
  out
}

shifts <- function(d, bias) {
  list(sh1 = ifelse(d$type == "sens only", log(bias[["sens"]]), 0),
       sh0 = ifelse(d$type == "spec only", log(bias[["spec"]]), 0))
}

new_mada2 <- function(fit, d, bias, studies, level, control, call) {
  p <- fit$par
  est <- attr(fit$vcov, "estimated")
  n <- c(studies = nrow(d), complete = sum(d$type == "complete"),
         sens = sum(d$n1 > 0), spec = sum(d$n0 > 0))
  structure(list(
    coefficients = c(logit.sens = p[1], logit.spec = p[2], tau.sens = exp(p[3]),
                     tau.spec = exp(p[4]), rho = if (fit$free[5]) tanh(p[5]) else NA_real_),
    par = stats::setNames(p, rownames(fit$vcov)),
    vcov = fit$vcov, estimated = stats::setNames(est, rownames(fit$vcov)),
    logLik = fit$logLik, data = d, n = n,
    df = c(sens = n[["sens"]] - 1, spec = n[["spec"]] - 1,
           joint = min(n[["sens"]], n[["spec"]]) - 1),
    studies = studies, bias = bias, level = level, control = control,
    convergence = fit$convergence, call = call), class = "mada2")
}

# Is a scale estimated at zero, or the correlation at -1 or 1?
at_boundary <- function(object) {
  p <- object$par
  c(tau.sens = p[[3]] <= .LT[1] + 1e-3, tau.spec = p[[4]] <= .LT[1] + 1e-3,
    rho = abs(p[[5]]) >= .ZR - 0.01)
}

#' @export
print.mada2 <- function(x, digits = 3, ...) {
  cat("Call:  ", paste(deparse(x$call), collapse = "\n"), "\n\n", sep = "")
  cat(describe_fit(x), "\n\n", sep = "")
  s <- summary(x, level = x$level)
  tab <- s$estimates[s$estimates$measure %in% c("sens", "spec", "AUC"), ]
  print_estimates(tab, x$level, digits)
  co <- x$coefficients
  cat("\nBetween-study SD (logit scale): sensitivity ", fmt(co[["tau.sens"]], digits),
      ", specificity ", fmt(co[["tau.spec"]], digits), "; correlation ",
      if (x$n[["complete"]] == 0L) "not identified" else fmt(co[["rho"]], digits), "\n", sep = "")
  invisible(x)
}

fmt <- function(x, digits = 3) formatC(x, digits = digits, format = "f")

describe_fit <- function(x) {
  n <- x$n
  kinds <- table(x$data$type)
  part <- c(if (kinds[["sens only"]] > 0) paste(kinds[["sens only"]], "with sensitivity only"),
            if (kinds[["spec only"]] > 0) paste(kinds[["spec only"]], "with specificity only"))
  txt <- paste0("Bivariate binomial-normal model, ",
                if (x$studies == "complete") "complete studies" else "all studies", "\n",
                n[["studies"]], " studies: ", n[["complete"]], " complete",
                if (length(part)) paste0(", ", paste(part, collapse = ", ")) else "")
  b <- x$bias
  inc <- c(sens = kinds[["sens only"]] > 0, spec = kinds[["spec only"]] > 0)
  if (any(b[inc] != 1))
    txt <- paste0(txt, "\nDesign bias of the incomplete studies (odds ratio): ",
                  paste(names(b)[inc], format(b[inc]), sep = " ", collapse = ", "))
  txt
}

print_estimates <- function(tab, level, digits = 3) {
  lab <- c(sens = "Median sensitivity", spec = "Median specificity", fpr = "Median false positive rate",
           tau.sens = "SD of logit sensitivity", tau.spec = "SD of logit specificity",
           rho = "Correlation", MOR.sens = "Median odds ratio, sensitivity",
           MOR.spec = "Median odds ratio, specificity", I2.sens = "I-squared, sensitivity",
           I2.spec = "I-squared, specificity", AUC = "Area under the SROC curve",
           DOR = "Diagnostic odds ratio", LRpos = "Positive likelihood ratio",
           LRneg = "Negative likelihood ratio")
  m <- cbind(Estimate = tab$estimate, tab$conf.low, tab$conf.high)
  colnames(m)[2:3] <- paste0(format(100 * level), "% ", c("lower", "upper"))
  nm <- ifelse(tab$measure %in% names(lab), lab[tab$measure], tab$measure)
  out <- formatC(m, digits = digits, format = "f")
  out[is.na(m)] <- "-"
  rownames(out) <- nm
  print(out, quote = FALSE, right = TRUE)
}

#' Methods for fitted models of class mada2
#'
#' Extract the estimates, their covariance matrix, confidence intervals, the
#' log likelihood and the number of studies from a fit by [mada2()].
#'
#' @param object a fit of class `"mada2"`.
#' @param parm names of the parameters; all by default.
#' @param level confidence level.
#' @param ... not used.
#' @return `coef()` returns the estimates of the logit median sensitivity and
#'   specificity (`logit.sens`, `logit.spec`), the between-study standard
#'   deviations of the two logits (`tau.sens`, `tau.spec`) and their
#'   correlation (`rho`). `vcov()` returns the covariance matrix of the working
#'   parameters, in which the scales are on the log scale and the correlation
#'   is transformed by the inverse hyperbolic tangent; rows and columns of
#'   parameters estimated on the boundary are zero. `confint()` returns
#'   intervals for the parameters of `coef()`, based on the \eqn{t}
#'   distribution. `logLik()` returns the maximized log likelihood and
#'   `nobs()` the number of studies.
#' @examples
#' fit <- mada2(subset(breastimaging, modality == "Ultrasound"))
#' coef(fit)
#' confint(fit)
#' logLik(fit)
#' @name mada2-methods
NULL

#' @rdname mada2-methods
#' @export
coef.mada2 <- function(object, ...) object$coefficients

#' @rdname mada2-methods
#' @export
vcov.mada2 <- function(object, ...) {
  v <- object$vcov
  attr(v, "estimated") <- NULL
  v
}

#' @rdname mada2-methods
#' @export
logLik.mada2 <- function(object, ...) {
  structure(object$logLik, df = sum(object$estimated), nobs = object$n[["studies"]],
            class = "logLik")
}

#' @rdname mada2-methods
#' @importFrom stats nobs
#' @export
nobs.mada2 <- function(object, ...) object$n[["studies"]]

#' @rdname mada2-methods
#' @export
confint.mada2 <- function(object, parm, level = 0.95, ...) {
  p <- object$par
  se <- sqrt(diag(object$vcov))
  se[!object$estimated] <- NA
  df <- object$df[c("sens", "spec", "sens", "spec", "joint")]
  q <- tq(level, df)
  lo <- p - q * se
  hi <- p + q * se
  tr <- list(identity, identity, exp, exp, tanh)
  ci <- cbind(mapply(function(f, v) f(v), tr, lo), mapply(function(f, v) f(v), tr, hi))
  a <- (1 - level) / 2
  dimnames(ci) <- list(names(object$coefficients),
                       paste(format(100 * c(a, 1 - a), trim = TRUE, digits = 3), "%"))
  if (!missing(parm)) ci <- ci[parm, , drop = FALSE]
  ci
}
