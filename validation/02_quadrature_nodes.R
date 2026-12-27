# Accuracy of the adaptive trapezoidal rule. The log likelihood and its gradient at
# the default spacing (step = 1) and at coarser and finer spacings are compared with
# a much finer lattice (step = 0.2), by size of the larger scale, and with the fixed
# fine grid where that grid is adequate. 12 studies of mixed types per replicate.
library(mada2); source("validation/reference.R")
ll <- function(par, d, step) mada2:::loglik_c(par, d, rep(0, nrow(d)), rep(0, nrow(d)), step)
set.seed(2); res <- NULL; steps <- c(2, 1.5, 1, 0.75, 0.5)
for (r in 1:2000) {
  N <- 12
  n1 <- sample(c(2:10, 20, 50, 150, 600), N, TRUE); n0 <- sample(c(2:10, 30, 100, 500, 3000), N, TRUE)
  par <- c(runif(1, -1, 5), runif(1, -1, 5), log(runif(1, 0.02, 6)), log(runif(1, 0.02, 6)), atanh(runif(1, -0.995, 0.995)))
  if (r %% 10 == 0) par[5] <- sample(c(-5, 5), 1)
  if (r %% 15 == 0) par[sample(3:4, 1)] <- -7
  z1 <- rnorm(N); z2 <- rnorm(N); rho <- tanh(par[5])
  TP <- rbinom(N, n1, plogis(par[1] + exp(par[3]) * z1))
  TN <- rbinom(N, n0, plogis(par[2] + exp(par[4]) * (rho * z1 + sqrt(1 - rho^2) * z2)))
  type <- sample(1:3, N, TRUE, c(.5, .3, .2)); n0[type == 2] <- 0; TN[type == 2] <- 0; n1[type == 3] <- 0; TP[type == 3] <- 0
  d <- data.frame(TP = TP, n1 = n1, TN = TN, n0 = n0)
  pe <- par + c(rnorm(2, 0, .5), rnorm(2, 0, .3), 0); pe[3:4] <- pmin(pmax(pe[3:4], -7), 3.5)
  ref <- ll(pe, d, 0.2)
  o <- lapply(steps, function(q) ll(pe, d, q))
  grid <- if (r <= 300 && max(exp(pe[3:4])) < 1.5 && max(n1, n0) <= 600) ref_loglik(pe, TP, n1, TN, n0) - ref[[1]] else NA
  res <- rbind(res, c(tmax = max(exp(pe[3:4])), sapply(o, function(x) abs(x[[1]] - ref[[1]])),
                      sapply(o, function(x) max(abs(x[[2]] - ref[[2]]))), abs(grid)))
}
colnames(res) <- c("tmax", paste0("ll", steps), paste0("gr", steps), "grid")
grp <- cut(res[, 1], c(0, 1, 2, 3, 5, Inf))
cat("Maximum absolute error by the larger scale (rows) and step (columns)\n")
print(apply(res[, 2:11], 2, function(x) tapply(x, grp, max)), digits = 2)
cat("Fixed grid (spacing 0.05) minus fine lattice, where the grid is adequate: max",
    format(max(res[, "grid"], na.rm = TRUE), digits = 3), "over", sum(!is.na(res[, "grid"])), "replicates\n")
