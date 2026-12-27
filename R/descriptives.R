#' Descriptive statistics of the primary studies
#'
#' Observed sensitivity and specificity of each study with confidence
#' intervals, and the numbers of studies and patients by completeness. Studies
#' that do not report a measure have `NA` for it.
#'
#' @inheritParams mada2
#' @param level confidence level.
#' @param method `"exact"` for Clopper-Pearson intervals (the default) or
#'   `"wilson"` for Wilson score intervals.
#' @param x an object of class `"descriptives"`.
#' @param digits number of decimal places to print.
#' @param ... not used.
#' @return An object of class `"descriptives"`: a list with the data frame
#'   `studies` (columns `study`, `type`, the counts `TP`, `FN`, `FP`, `TN`,
#'   and `sens`, `sens.low`, `sens.high`, `spec`, `spec.low`, `spec.high`) and
#'   the data frame `counts` with the numbers of studies, patients with the
#'   disease and patients without it by type of study. `as.data.frame()`
#'   extracts `studies`.
#' @seealso [mada2()], [forest()]
#' @examples
#' descriptives(subset(breastimaging, modality == "MRI"))
#' @export
descriptives <- function(data = NULL, TP = "TP", FN = "FN", FP = "FP", TN = "TN",
                         names = NULL, level = 0.95, method = c("exact", "wilson")) {
  method <- match.arg(method)
  d <- get_counts(data, TP, FN, FP, TN, names)
  has1 <- d$n1 > 0
  has0 <- d$n0 > 0
  s <- data.frame(study = d$study, type = d$type, TP = d$TP, FN = d$FN, FP = d$FP, TN = d$TN,
                  sens = NA_real_, sens.low = NA_real_, sens.high = NA_real_,
                  spec = NA_real_, spec.low = NA_real_, spec.high = NA_real_,
                  stringsAsFactors = FALSE)
  s[!has1, c("TP", "FN")] <- NA
  s[!has0, c("FP", "TN")] <- NA
  ci1 <- binom_ci(d$TP[has1], d$n1[has1], level, method)
  ci0 <- binom_ci(d$TN[has0], d$n0[has0], level, method)
  s$sens[has1] <- d$TP[has1] / d$n1[has1]
  s$sens.low[has1] <- ci1[, 1]; s$sens.high[has1] <- ci1[, 2]
  s$spec[has0] <- d$TN[has0] / d$n0[has0]
  s$spec.low[has0] <- ci0[, 1]; s$spec.high[has0] <- ci0[, 2]
  cnt <- data.frame(type = levels(d$type),
                    studies = as.vector(table(d$type)),
                    cases = as.vector(tapply(d$n1, d$type, sum)),
                    noncases = as.vector(tapply(d$n0, d$type, sum)),
                    stringsAsFactors = FALSE)
  cnt[is.na(cnt)] <- 0
  structure(list(studies = s, counts = cnt, level = level, method = method),
            class = "descriptives")
}

#' @rdname descriptives
#' @export
print.descriptives <- function(x, digits = 3, ...) {
  cat("Studies and patients by type of study:\n")
  print(x$counts[x$counts$studies > 0, ], row.names = FALSE)
  cat("\nObserved sensitivity and specificity (", format(100 * x$level), "% ",
      if (x$method == "exact") "exact" else "Wilson", " intervals):\n", sep = "")
  s <- x$studies
  f <- function(e, lo, hi) ifelse(is.na(e), "-", paste0(fmt(e, digits), " (", fmt(lo, digits), ", ", fmt(hi, digits), ")"))
  out <- data.frame(study = s$study, type = s$type,
                    sensitivity = f(s$sens, s$sens.low, s$sens.high),
                    specificity = f(s$spec, s$spec.low, s$spec.high))
  print(out, row.names = FALSE)
  invisible(x)
}

#' @export
as.data.frame.descriptives <- function(x, ...) x$studies
