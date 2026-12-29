#' Analysis of design bias in the incomplete studies
#'
#' Assesses how the summaries change if the incomplete studies overstate the
#' measure that they report, for example because the patients of a case series
#' have more advanced disease. The model is refitted with the design bias fixed
#' at each value of a grid from no bias to a bound, and the range of the
#' estimates is reported with a confidence interval that covers the intervals
#' at all values on the grid.
#'
#' @param object a fit of class `"mada2"` to all studies.
#' @param bound largest plausible design bias, as an odds ratio. A single
#'   number applies to each kind of incomplete study that is present; a named
#'   vector `c(sens = , spec = )` gives separate bounds for the studies that
#'   report sensitivity only and specificity only. A bound below 1 allows for
#'   understatement.
#' @param n number of equally spaced values of the log odds ratio between 0
#'   and the log of the bound.
#' @param fpr optional false positive rates at which the sensitivity on the
#'   summary ROC curve is also examined.
#' @param level confidence level.
#' @param x an object of class `"designbias"`.
#' @param measure for the plot, the summary to be drawn.
#' @param digits number of decimal places to print.
#' @param xlab,ylab,ylim,... graphical parameters.
#'
#' @details
#' With design bias \eqn{\delta} on the log odds scale, the count of an
#' incomplete study that reports sensitivity is binomial with probability
#' \eqn{\mathrm{expit}\{\mathrm{logit}(U_i) + \delta\}}, so that
#' \eqn{\exp(\delta)} is the odds ratio of detection between an incomplete and
#' a complete study of the same setting. The data cannot identify
#' \eqn{\delta}. A bound can be taken from published ratios of diagnostic odds
#' ratios between study designs: the ratio itself if the bias falls on one
#' measure, or its square root if it falls equally on both.
#'
#' For each summary, the interval runs from the lowest lower limit to the
#' highest upper limit over the grid. If the actual bias lies within the bound,
#' its coverage in large samples is at least the nominal level. When both
#' kinds of incomplete studies are present, the grid is two-dimensional.
#'
#' @return An object of class `"designbias"`: a list with
#' \describe{
#'   \item{`range`}{a data frame with one row per summary and columns
#'     `measure`, `lower` and `upper` (range of the estimates), `conf.low` and
#'     `conf.high`;}
#'   \item{`path`}{a data frame with the estimate and interval of each summary
#'     at each value on the grid (columns `bias.sens`, `bias.spec`, `measure`,
#'     `estimate`, `conf.low`, `conf.high`);}
#'   \item{`bound`, `level`}{as supplied.}
#' }
#' `as.data.frame()` extracts `range`.
#' @references
#' Mao L, Fowler AM, Weber BW. Meta-analysis of diagnostic accuracy with
#' incomplete study-level data. Manuscript.
#'
#' Lijmer JG, Mol BW, Heisterkamp S, et al. (1999). Empirical evidence of
#' design-related bias in studies of diagnostic tests. *JAMA*, 282, 1061-1066.
#' \doi{10.1001/jama.282.11.1061}
#' @examples
#' fit <- mada2(subset(breastimaging, modality == "Ultrasound"))
#' db <- designbias(fit, bound = 2, n = 5)
#' db
#' plot(db)
#' @export
designbias <- function(object, bound = 2, n = 11, fpr = NULL, level = 0.95) {
  if (!inherits(object, "mada2")) stop("'object' must be a fit by mada2().", call. = FALSE)
  if (object$studies != "all") stop("The analysis of design bias requires a fit to all studies.", call. = FALSE)
  d <- object$data
  present <- c(sens = any(d$type == "sens only"), spec = any(d$type == "spec only"))
  if (!any(present)) stop("There are no incomplete studies.", call. = FALSE)
  bound <- check_bias(bound)
  stopifnot(is.numeric(n), length(n) == 1L, n >= 2)
  bound[!present] <- 1
  g <- lapply(bound, function(b) if (b == 1) 0 else seq(0, log(b), length.out = n))
  grid <- expand.grid(sens = g$sens, spec = g$spec)
  q <- object$control$step
  ctrl <- object$control
  start <- NULL
  path <- vector("list", nrow(grid))
  for (i in seq_len(nrow(grid))) {
    b <- c(sens = exp(grid$sens[i]), spec = exp(grid$spec[i]))
    sh <- shifts(d, b)
    f <- fit_bivariate(d, sh$sh1, sh$sh0, q, ctrl, start = start)
    start <- f$par
    o <- new_mada2(f, d, b, "all", level, ctrl, object$call)
    e <- summary(o, level = level)$estimates
    e <- e[e$measure %in% c("sens", "spec", "AUC"), c("measure", "estimate", "conf.low", "conf.high")]
    if (!is.null(fpr)) {
      s <- suppressWarnings(sroc(o, fpr = fpr, level = level))
      e <- rbind(e, data.frame(measure = paste0("ROC(", format(fpr), ")"), estimate = s$sens,
                               conf.low = s$conf.low, conf.high = s$conf.high))
    }
    path[[i]] <- cbind(bias.sens = b[["sens"]], bias.spec = b[["spec"]], e, row.names = NULL)
  }
  path <- do.call(rbind, path)
  ms <- unique(path$measure)
  rng <- do.call(rbind, lapply(ms, function(m) {
    p <- path[path$measure == m, ]
    data.frame(measure = m, lower = min(p$estimate), upper = max(p$estimate),
               conf.low = min(p$conf.low), conf.high = max(p$conf.high), stringsAsFactors = FALSE)
  }))
  structure(list(range = rng, path = path, bound = bound[present], level = level,
                 call = match.call()), class = "designbias")
}

#' @rdname designbias
#' @export
print.designbias <- function(x, digits = 3, ...) {
  cat("Analysis of design bias in the incomplete studies\n")
  cat("Odds ratio from 1 to ", paste(names(x$bound), format(x$bound), collapse = ", "),
      "\n\n", sep = "")
  r <- x$range
  lab <- c(sens = "Median sensitivity", spec = "Median specificity", AUC = "Area under the SROC curve")
  m <- cbind(r$lower, r$upper, r$conf.low, r$conf.high)
  out <- formatC(m, digits = digits, format = "f")
  out[is.na(m)] <- "-"
  dimnames(out) <- list(ifelse(r$measure %in% names(lab), lab[r$measure], r$measure),
                        c("Lowest", "Highest", paste0(format(100 * x$level), "% ", c("lower", "upper"))))
  print(out, quote = FALSE, right = TRUE)
  invisible(x)
}

#' @export
as.data.frame.designbias <- function(x, ...) x$range

#' @rdname designbias
#' @export
plot.designbias <- function(x, measure = "sens", xlab = "Design bias (odds ratio)",
                            ylab = NULL, ylim = NULL, ...) {
  p <- x$path[x$path$measure == measure, ]
  if (nrow(p) == 0L) stop("No such measure: ", measure, call. = FALSE)
  if (length(unique(p$bias.sens)) > 1L && length(unique(p$bias.spec)) > 1L)
    stop("The plot is available when only one kind of design bias varies.", call. = FALSE)
  b <- if (length(unique(p$bias.sens)) > 1L) p$bias.sens else p$bias.spec
  lab <- c(sens = "Median sensitivity", spec = "Median specificity", AUC = "Area under the SROC curve")
  if (is.null(ylab)) ylab <- if (measure %in% names(lab)) lab[[measure]] else measure
  if (is.null(ylim)) ylim <- range(p$conf.low, p$conf.high, na.rm = TRUE)
  graphics::plot(b, p$estimate, type = "l", log = "x", xlab = xlab, ylab = ylab, ylim = ylim, ...)
  graphics::lines(b, p$conf.low, lty = 2)
  graphics::lines(b, p$conf.high, lty = 2)
  invisible(x)
}
