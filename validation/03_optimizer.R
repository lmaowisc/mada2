# Does screening the starting values on a coarse lattice find the same maximum as
# running every start on the full lattice? Simulated meta-analyses of mixed types,
# including small ones in which estimates fall on the boundary.
library(mada2)
us <- subset(breastimaging, modality == "Ultrasound")
gen <- function(N, K, mu, nu, t1, t0, rho, spec_only = 0) {
  n1 <- sample(c(us$TP + us$FN), N, TRUE); n0 <- sample(c(19, 162, 74, 23, 155, 118, 29), N, TRUE)
  z1 <- rnorm(N); z2 <- rnorm(N)
  TP <- rbinom(N, n1, plogis(mu + t1 * z1)); TN <- rbinom(N, n0, plogis(nu + t0 * (rho * z1 + sqrt(1 - rho^2) * z2)))
  d <- data.frame(TP = TP, FN = n1 - TP, FP = n0 - TN, TN = TN)
  inc <- sample(N, N - K); so <- inc[seq_len(spec_only)]; co <- setdiff(inc, so)
  d[co, c("FP", "TN")] <- NA; d[so, c("TP", "FN")] <- NA
  d
}
set.seed(3); res <- NULL
for (r in 1:600) {
  N <- sample(c(8, 12, 23, 40, 66), 1); K <- sample(3:max(3, N %/% 2), 1)
  d <- gen(N, K, runif(1, 0, 4), runif(1, 0, 4), runif(1, 0.05, 2), runif(1, 0.05, 2), runif(1, -0.95, 0.5),
           spec_only = sample(0:min(3, N - K), 1))
  t1 <- system.time(f1 <- mada2(d))[[3]]
  t2 <- system.time(f2 <- mada2(d, control = list(screen = 1)))[[3]]   # all starts on the full lattice
  s1 <- summary(f1)$estimates; s2 <- summary(f2)$estimates
  res <- rbind(res, c(N = N, K = K, dll = f1$logLik - f2$logLik, dse = s1$estimate[1] - s2$estimate[1],
                      dsp = s1$estimate[2] - s2$estimate[2], bd = any(mada2:::at_boundary(f2)), t1 = t1, t2 = t2,
                      conv = f1$convergence))
}
cat("log likelihood, screened minus full: "); print(summary(res[, "dll"]))
cat("replicates with |difference| > 1e-6:", sum(abs(res[, "dll"]) > 1e-6), "of", nrow(res), "\n")
print(res[abs(res[, "dll"]) > 1e-6, , drop = FALSE], digits = 3)
cat("largest differences in median sensitivity and specificity:", max(abs(res[, "dse"])), max(abs(res[, "dsp"])), "\n")
cat("fits with an estimate on the boundary:", sum(res[, "bd"]), "; not converged:", sum(res[, "conv"] != 0), "\n")
cat("mean time per fit (s): screened", mean(res[, "t1"]), ", full", mean(res[, "t2"]), "\n")
