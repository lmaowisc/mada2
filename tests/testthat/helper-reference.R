# Log likelihood by the trapezoidal rule on a fixed fine grid, an independent
# check of the compiled code.
ref_loglik <- function(par, TP, n1, TN, n0, sh1 = 0, sh0 = 0, h = 0.05, lim = 7.5) {
  z <- seq(-lim, lim, by = h)
  lw <- -z^2 / 2; lw <- lw - log(sum(exp(lw)))
  t1 <- exp(par[3]); t0 <- exp(par[4]); rho <- tanh(par[5]); s <- sqrt(1 - rho^2)
  lse <- function(x) ifelse(x > 0, x + log1p(exp(-x)), log1p(exp(x)))
  lsum <- function(L) { m <- max(L); m + log(sum(exp(L - m))) }
  sh1 <- rep_len(sh1, length(TP)); sh0 <- rep_len(sh0, length(TP))
  ll <- 0
  for (i in seq_along(TP)) {
    c1 <- lchoose(n1[i], TP[i]); c0 <- lchoose(n0[i], TN[i])
    u <- par[1] + sh1[i] + t1 * z
    if (n1[i] > 0 && n0[i] > 0) {
      v <- par[2] + sh0[i] + t0 * outer(rho * z, s * z, "+")
      A <- TP[i] * u - n1[i] * lse(u) + lw
      B <- TN[i] * v - n0[i] * lse(v) + rep(lw, each = length(z))
      ll <- ll + lsum(A + B) + c1 + c0
    } else if (n1[i] > 0) {
      ll <- ll + lsum(TP[i] * u - n1[i] * lse(u) + lw) + c1
    } else {
      v <- par[2] + sh0[i] + t0 * z
      ll <- ll + lsum(TN[i] * v - n0[i] * lse(v) + lw) + c0
    }
  }
  ll
}

us <- subset(breastimaging, modality == "Ultrasound")
mammo <- subset(breastimaging, modality == "Mammography")
mri <- subset(breastimaging, modality == "MRI")
pct <- function(fit, m) {
  e <- summary(fit)$estimates
  round(100 * unlist(e[e$measure == m, c("estimate", "conf.low", "conf.high")], use.names = FALSE), 1)
}
