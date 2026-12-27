test_that("the log likelihood agrees with a fixed fine grid", {
  d <- mada2:::get_counts(us, "TP", "FN", "FP", "TN", NULL)
  d$n0[3] <- 0; d$TN[3] <- 0; d$n1[2] <- 0; d$TP[2] <- 0     # one of each incomplete kind more
  z <- rep(0, nrow(d))
  for (par in list(c(3.6, 1.8, 0.6, 0.2, -0.78), c(1, 2.5, -1, -0.3, 1.2), c(2, 2, 0.3, -7, 0),
                   c(0.5, 3, -7, 0.1, -5))) {
    v <- mada2:::loglik_c(par, d, z, z, 1)[[1]]
    expect_equal(v, ref_loglik(par, d$TP, d$n1, d$TN, d$n0), tolerance = 1e-8)
  }
  sh <- ifelse(d$type == "sens only", log(2), 0)
  par <- c(3, 1.9, 0.5, 0.2, -0.9)
  expect_equal(mada2:::loglik_c(par, d, sh, z, 1)[[1]],
               ref_loglik(par, d$TP, d$n1, d$TN, d$n0, sh1 = sh), tolerance = 1e-8)
})

test_that("the gradient is the derivative of the log likelihood", {
  d <- mada2:::get_counts(us, "TP", "FN", "FP", "TN", NULL)
  d$n1[2] <- 0; d$TP[2] <- 0
  z <- rep(0, nrow(d))
  f <- function(p) mada2:::loglik_c(p, d, z, z, 1)
  for (par in list(c(3.6, 1.8, 0.6, 0.2, -0.78), c(1, 2.5, -1, -0.3, 1.2))) {
    num <- vapply(1:5, function(j) {
      e <- numeric(5); e[j] <- 1e-5
      (f(par + e)[[1]] - f(par - e)[[1]]) / 2e-5
    }, 0)
    expect_equal(f(par)[[2]], num, tolerance = 1e-6)
  }
})

test_that("a finer lattice does not change the log likelihood", {
  d <- mada2:::get_counts(us, "TP", "FN", "FP", "TN", NULL)
  z <- rep(0, nrow(d))
  par <- c(3.6, 1.8, 1.2, 0.9, -0.5)
  expect_equal(mada2:::loglik_c(par, d, z, z, 1)[[1]], mada2:::loglik_c(par, d, z, z, 0.4)[[1]],
               tolerance = 1e-9)
})
