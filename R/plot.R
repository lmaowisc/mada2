#' Plot the summary ROC curve of a bivariate meta-analysis
#'
#' Draws the summary ROC curve with the summary point and the studies.
#' Complete studies are shown at their observed false positive rate and
#' sensitivity. Incomplete studies are shown at the observed value of the
#' measure that they report and the predicted value of the other
#' (see [predict.mada2()]).
#'
#' @param x a fit of class `"mada2"`.
#' @param extrapolate if `FALSE` (the default), the curve is drawn over the
#'   range of the observed and predicted false positive rates; if `TRUE`, over
#'   the whole range of `xlim`.
#' @param plotsumm if `TRUE`, the summary point is drawn with its confidence
#'   intervals.
#' @param predict if `TRUE`, the incomplete studies are drawn at their
#'   predictions.
#' @param level confidence level of the intervals of the summary point.
#' @param add if `TRUE`, the curve and the summary point are added to an
#'   existing plot and the studies are not drawn.
#' @param xlim,ylim,xlab,ylab,main graphical parameters.
#' @param pch plotting symbols of the complete studies, the incomplete studies
#'   and the summary point.
#' @param sroclty,sroclwd line type and width of the curve.
#' @param legend if `TRUE`, a legend is added.
#' @param ... further graphical parameters passed to [graphics::plot()].
#' @return `NULL`, invisibly.
#' @seealso [sroc()], [forest()]
#' @examples
#' us <- subset(breastimaging, modality == "Ultrasound")
#' fit <- mada2(us)
#' plot(fit, xlim = c(0, 0.5))
#' # add the curve of the complete-study analysis
#' plot(mada2(us, studies = "complete"), add = TRUE, sroclty = 2)
#' @export
plot.mada2 <- function(x, extrapolate = FALSE, plotsumm = TRUE, predict = TRUE,
                       level = 0.95, add = FALSE, xlim = c(0, 1), ylim = c(0, 1),
                       xlab = "False positive rate", ylab = "Sensitivity", main = NULL,
                       pch = c(1, 4, 15), sroclty = 1, sroclwd = 1.5, legend = !add, ...) {
  pr <- stats::predict(x)
  comp <- pr$type == "complete"
  px <- ifelse(is.na(pr$spec.obs), 1 - pr$spec.pred, 1 - pr$spec.obs)
  py <- ifelse(is.na(pr$sens.obs), pr$sens.pred, pr$sens.obs)
  show <- comp | predict
  if (!add) {
    graphics::plot(NA, xlim = xlim, ylim = ylim, xlab = xlab, ylab = ylab, main = main, ...)
    graphics::points(px[comp], py[comp], pch = pch[1])
    if (predict) graphics::points(px[!comp], py[!comp], pch = pch[2])
  }
  bd <- any(at_boundary(x)[c("tau.sens", "tau.spec")])
  if (!bd) {
    rng <- if (extrapolate) xlim else range(px[show])
    rng <- pmin(pmax(rng, 0.001), 0.999)
    if (diff(rng) > 0) {
      xs <- seq(rng[1], rng[2], length.out = 200)
      graphics::lines(xs, sroc(x, fpr = xs)$sens, lty = sroclty, lwd = sroclwd)
    }
  }
  if (plotsumm) {
    e <- summary(x, level = level)$estimates
    se <- e[e$measure == "sens", ]; sp <- e[e$measure == "spec", ]
    graphics::points(1 - sp$estimate, se$estimate, pch = pch[3])
    if (!is.na(se$conf.low))
      graphics::segments(1 - sp$estimate, se$conf.low, 1 - sp$estimate, se$conf.high)
    if (!is.na(sp$conf.low))
      graphics::segments(1 - sp$conf.low, se$estimate, 1 - sp$conf.high, se$estimate)
  }
  if (legend) {
    inc <- predict && any(!comp)
    graphics::legend("bottomright", bty = "n",
                     legend = c("Complete study", if (inc) "Incomplete study (predicted)",
                                if (plotsumm) "Summary point", if (!bd) "Summary ROC curve"),
                     pch = c(pch[1], if (inc) pch[2], if (plotsumm) pch[3], if (!bd) NA),
                     lty = c(NA, if (inc) NA, if (plotsumm) NA, if (!bd) sroclty))
  }
  invisible(NULL)
}

#' Forest plot of the studies and the summary estimate
#'
#' Draws the observed sensitivity or specificity of each study with its
#' confidence interval, grouped into complete and incomplete studies, together
#' with the estimated median and its confidence interval from the fit.
#'
#' @param x a fit of class `"mada2"`.
#' @param type `"sens"` for sensitivity or `"spec"` for specificity.
#' @param level confidence level.
#' @param method `"exact"` or `"wilson"` intervals for the studies.
#' @param xlim,xlab,main,cex graphical parameters.
#' @param ... further arguments passed to methods or to [graphics::plot()].
#' @return `NULL`, invisibly.
#' @seealso [plot.mada2()], [descriptives()]
#' @examples
#' fit <- mada2(subset(breastimaging, modality == "Ultrasound"))
#' forest(fit)
#' @export
forest <- function(x, ...) UseMethod("forest")

#' @rdname forest
#' @export
forest.mada2 <- function(x, type = c("sens", "spec"), level = 0.95,
                         method = c("exact", "wilson"), xlim = c(0, 1), xlab = NULL,
                         main = NULL, cex = 0.8, ...) {
  type <- match.arg(type)
  method <- match.arg(method)
  d <- x$data
  y <- if (type == "sens") d$TP else d$TN
  n <- if (type == "sens") d$n1 else d$n0
  keep <- n > 0
  d <- d[keep, ]; y <- y[keep]; n <- n[keep]
  grp <- ifelse(d$type == "complete", 1L, 2L)
  o <- order(grp, -(y / n))
  d <- d[o, ]; y <- y[o]; n <- n[o]; grp <- grp[o]
  ci <- binom_ci(y, n, level, method)
  heads <- c("Complete studies", "Incomplete studies")[sort(unique(grp))]
  pos <- numeric(length(y)); hpos <- numeric(0); cur <- 0
  for (g in sort(unique(grp))) {
    hpos <- c(hpos, cur); cur <- cur - 1
    i <- which(grp == g)
    pos[i] <- cur - seq_along(i) + 1
    cur <- min(pos[i]) - 1.6
  }
  spos <- cur
  e <- summary(x, level = level)$estimates
  e <- e[e$measure == type, ]
  if (is.null(xlab)) xlab <- if (type == "sens") "Sensitivity" else "Specificity"
  lab <- paste0(d$study, " (", y, "/", n, ")")
  op <- graphics::par(mar = c(4.5, max(4, 0.45 * max(nchar(lab)) * cex + 1), if (is.null(main)) 1 else 3, 1))
  on.exit(graphics::par(op))
  graphics::plot(NA, xlim = xlim, ylim = c(spos - 0.8, 0.8), yaxt = "n", ylab = "", xlab = xlab,
                 main = main, bty = "n", ...)
  graphics::segments(ci[, 1], pos, ci[, 2], pos)
  graphics::points(y / n, pos, pch = ifelse(grp == 1L, 16, 1))
  graphics::axis(2, at = pos, labels = lab, las = 1, tick = FALSE, cex.axis = cex, line = -1)
  graphics::text(xlim[1], hpos, heads, adj = 0, font = 3, cex = cex)
  graphics::abline(v = e$estimate, lty = 3)
  if (!is.na(e$conf.low))
    graphics::polygon(c(e$conf.low, e$estimate, e$conf.high, e$estimate),
                      spos + c(0, 0.35, 0, -0.35), col = "grey40")
  else graphics::points(e$estimate, spos, pch = 18)
  graphics::axis(2, at = spos, labels = "Estimated median", las = 1, tick = FALSE, cex.axis = cex,
                 line = -1, font = 2)
  invisible(NULL)
}
