#' Study-specific predictions of sensitivity and specificity
#'
#' Predicts the sensitivity and specificity of each study under the fitted
#' model, including the measure that an incomplete study does not report.
#'
#' @param object a fit of class `"mada2"`.
#' @param ... not used.
#'
#' @details
#' The predictions are the conditional expectations of the logit sensitivity
#' and the logit specificity of a study given the counts that it reports,
#' evaluated at the estimates and transformed to proportions. For a study that
#' reports only sensitivity, the predicted logit specificity is
#' \deqn{\nu + \frac{\rho\tau_\nu}{\tau_\mu}\left[E\{\mathrm{logit}(U_i)\mid
#' Y_{i1}\} - \mu\right],}
#' and similarly for a study that reports only specificity. When the
#' correlation is negative, a study with higher observed sensitivity is
#' predicted to have lower specificity. The estimates of \eqn{\mu} and
#' \eqn{\nu} are the averages of the predicted logits over all studies.
#'
#' If the fit includes a design bias, the predictions refer to the accuracy of
#' the test in the setting of the study, with the bias removed.
#'
#' @return A data frame with one row per study and columns `study`, `type`
#'   (`"complete"`, `"sens only"` or `"spec only"`), the observed proportions
#'   `sens.obs` and `spec.obs` (`NA` if not reported), the predictions
#'   `sens.pred` and `spec.pred`, and the conditional standard deviations
#'   `logit.sens.sd` and `logit.spec.sd` of the two logits.
#' @examples
#' fit <- mada2(subset(breastimaging, modality == "Ultrasound"))
#' pr <- predict(fit)
#' # predicted specificity of the case series
#' pr[pr$type == "sens only", c("study", "sens.obs", "spec.pred")]
#' @export
predict.mada2 <- function(object, ...) {
  d <- object$data
  sh <- shifts(d, object$bias)
  pm <- loglik_c(object$par, d, sh$sh1, sh$sh0, object$control$step, post = TRUE)[[4]]
  data.frame(study = d$study, type = d$type,
             sens.obs = ifelse(d$n1 > 0, d$TP / d$n1, NA_real_),
             spec.obs = ifelse(d$n0 > 0, d$TN / d$n0, NA_real_),
             sens.pred = expit(pm[, 1]), spec.pred = expit(pm[, 2]),
             logit.sens.sd = sqrt(pmax(pm[, 3], 0)), logit.spec.sd = sqrt(pmax(pm[, 4], 0)),
             stringsAsFactors = FALSE)
}
