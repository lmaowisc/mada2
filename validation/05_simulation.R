# Simulation: completeness depends on the observed sensitivity (missing at random),
# 22 studies, rho = -0.7. The all-study analysis should be nearly unbiased with coverage
# close to 0.95, and the complete-study analysis biased. The mirrored setting, in which
# the same mechanism removes the results of the patients WITH the disease, checks the
# studies that report only specificity.
library(mada2); library(parallel)
n1 <- c(19,10,5,22,5,3,74,6,30,4,9,51,33,4,47,21,21,33,19,6,31,128)
n0 <- c(0,19,162,0,0,74,0,0,0,23,0,155,0,118,0,0,0,0,0,29,0,0)
n0 <- ifelse(n0 > 0, n0, rep_len(n0[n0 > 0], 22))
mu <- log(4); nu <- log(9); t1 <- 0.6; t0 <- 0.9; rho <- -0.7
one <- function(seed, mirror = FALSE) {
  set.seed(seed)
  repeat {
    z1 <- rnorm(22); z2 <- rnorm(22)
    Y1 <- rbinom(22, n1, plogis(mu + t1 * z1))
    s <- log((Y1 + .5) / (n1 - Y1 + .5))
    inc <- runif(22) < plogis(0.75 + 1.5 * (s - mu))
    if (sum(!inc) >= 3 && sum(inc) >= 1) break
  }
  Y0 <- rbinom(22, n0, plogis(nu + t0 * (rho * z1 + sqrt(1 - rho^2) * z2)))
  d <- data.frame(TP = Y1, FN = n1 - Y1, FP = n0 - Y0, TN = Y0)
  d[inc, c("FP", "TN")] <- NA
  if (mirror) d <- data.frame(TP = d$TN, FN = d$FP, FP = d$FN, TN = d$TP)
  out <- NULL
  for (st in c("complete", "all")) {
    e <- summary(mada2(d, studies = st))$estimates
    out <- c(out, unlist(e[match(c("sens", "spec", "AUC"), e$measure), c("estimate", "conf.low", "conf.high")]))
  }
  out
}
truth <- c(sens = plogis(mu), spec = plogis(nu), AUC = 0.911)
report <- function(R, truth) {
  for (k in 1:2) {
    M <- R[, (k - 1) * 9 + 1:9]
    est <- M[, 1:3]; lo <- M[, 4:6]; hi <- M[, 7:9]
    tab <- rbind(bias = colMeans(est, na.rm = TRUE) - truth,
                 coverage = colMeans(sweep(lo, 2, truth, "<=") & sweep(hi, 2, truth, ">="), na.rm = TRUE))
    colnames(tab) <- names(truth)
    cat(c("Complete studies", "All studies")[k], "\n"); print(round(tab, 3))
  }
}
t <- system.time(R <- do.call(rbind, mclapply(1:1000, one, mc.cores = 4)))
cat("Studies without specificity; 1,000 replicates, two fits each, in", round(t[[3]]), "seconds on 4 cores\n")
report(R, truth)
R2 <- do.call(rbind, mclapply(1:1000, one, mirror = TRUE, mc.cores = 4))
cat("\nMirrored: studies without sensitivity\n")
report(R2, c(sens = plogis(nu), spec = plogis(mu), AUC = 0.911))
