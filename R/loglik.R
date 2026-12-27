# Log likelihood, its gradient and the fitting routine (internal) --------------

# Value, gradient and, if post = TRUE, posterior moments of the logits by study.
# q is the multiplier of the lattice spacing of the quadrature (1 by default).
loglik_c <- function(par, d, sh1, sh0, q, post = FALSE) {
  .Call(C_mada2_loglik, as.numeric(par), d$TP, d$n1, d$TN, d$n0,
        sh1, sh0, as.numeric(q), as.integer(post))
}

# Univariate binomial-normal fit of one margin: returns (mean, log scale).
# It only supplies starting values, so a coarse lattice and tolerance suffice.
fit_margin <- function(y, n, sh, q, control) {
  d <- data.frame(TP = y, n1 = n, TN = 0, n0 = 0)
  z <- rep(0, length(y))
  env <- new.env()
  f <- function(th) {
    r <- loglik_c(c(th[1], 0, th[2], 0, 0), d, sh, z, 2 * q)
    env$g <- -r[[2]][c(1, 3)]
    -r[[1]]
  }
  p0 <- min(max(sum(y) / sum(n), 0.02), 0.98)
  st <- list(c(logit(p0), log(0.8)), c(logit(p0) + 1, log(2)), c(logit(p0), log(0.2)))
  best <- NULL
  for (s in st) {
    r <- stats::optim(s, f, function(th) env$g, method = "L-BFGS-B",
                      lower = c(-.MU, .LT[1]), upper = c(.MU, .LT[2]),
                      control = list(maxit = control$maxit, factr = 1e8, pgtol = 1e-5))
    if (is.null(best) || r$value < best$value) best <- r
  }
  best$par
}

# Fit the bivariate model. d: counts; sh1, sh0: design shifts by study.
# Returns the working parameters, the log likelihood and the covariance matrix.
#
# The likelihood can have several stationary points, in particular on the
# boundary (a zero scale, a correlation of -1 or 1). The starting values are
# therefore screened on a coarse quadrature lattice, which is several times
# cheaper, and the best of the resulting fits is refined on the full lattice,
# together with any other fit whose coarse log likelihood is within 0.05 of it.
fit_bivariate <- function(d, sh1, sh0, q, control, start = NULL) {
  has1 <- d$n1 > 0
  has0 <- d$n0 > 0
  K <- sum(has1 & has0)
  m1 <- fit_margin(d$TP[has1], d$n1[has1], sh1[has1], q, control)
  m0 <- fit_margin(d$TN[has0], d$n0[has0], sh0[has0], q, control)
  free <- rep(TRUE, 5)
  if (K == 0L) free[5] <- FALSE       # no complete study: correlation not identified
  full <- function(th) { p <- c(m1[1], m0[1], m1[2], m0[2], 0); p[free] <- th; p }
  lower <- c(-.MU, -.MU, .LT[1], .LT[1], -.ZR)[free]
  upper <- c(.MU, .MU, .LT[2], .LT[2], .ZR)[free]
  run <- function(s, step, ctl) {
    env <- new.env()
    f <- function(th) {
      r <- loglik_c(full(th), d, sh1, sh0, step)
      env$g <- -r[[2]][free]
      -r[[1]]
    }
    s <- pmin(pmax(s, lower), upper)
    stats::optim(s, f, function(th) env$g, method = "L-BFGS-B", lower = lower, upper = upper,
                 control = list(maxit = ctl$maxit, factr = ctl$factr, pgtol = ctl$pgtol))
  }
  fl <- log(0.5)                      # starts away from the saddle at a zero scale
  base <- c(m1[1], m0[1], m1[2], m0[2])
  up <- c(m1[1], m0[1], max(m1[2], fl), max(m0[2], fl))
  st <- c(list(c(base, 0)), lapply(c(-2, 0, 2), function(z) c(up, z)))
  if (!is.null(start)) st <- c(list(start), st)
  st <- lapply(st, function(s) s[free])
  if (K == 0L) {
    opt <- run(st[[1]], q, control)
  } else {
    coarse <- list(maxit = control$maxit, factr = 1e7, pgtol = 1e-5)
    scr <- lapply(st, run, step = control$screen * q, ctl = coarse)
    val <- vapply(scr, function(r) r$value, 0)
    opt <- NULL
    for (i in order(val)) {
      if (val[i] > min(val) + 0.05) break
      if (!is.null(opt) && any(vapply(done, function(p) max(abs(p - scr[[i]]$par)) < 0.05, NA))) next
      r <- run(scr[[i]]$par, q, control)
      done <- c(if (!is.null(opt)) done, list(scr[[i]]$par))
      if (is.null(opt) || r$value < opt$value) opt <- r
    }
  }
  par <- full(opt$par)
  # L-BFGS-B can stop in the line search at a point that is already stationary
  # to machine precision; judge convergence by the projected gradient instead
  if (opt$convergence != 0) {
    g <- -loglik_c(par, d, sh1, sh0, q)[[2]][free]
    g[opt$par <= lower & g > 0] <- 0
    g[opt$par >= upper & g < 0] <- 0
    if (max(abs(g)) < 1e-4) opt$convergence <- 0L
  }
  list(par = par, logLik = -opt$value, convergence = opt$convergence,
       vcov = working_vcov(par, d, sh1, sh0, q, free), free = free)
}

# Observed information by central differences of the gradient, and its inverse.
# A scale estimated at zero is treated as known, together with the correlation;
# so is a correlation estimated at -1 or 1.
working_vcov <- function(par, d, sh1, sh0, q, free = rep(TRUE, 5), h = 1e-4) {
  H <- matrix(0, 5, 5)
  for (j in 1:5) {
    e <- numeric(5); e[j] <- h
    H[, j] <- -(loglik_c(par + e, d, sh1, sh0, q)[[2]] -
                  loglik_c(par - e, d, sh1, sh0, q)[[2]]) / (2 * h)
  }
  H <- (H + t(H)) / 2
  keep <- free
  for (j in 3:4) if (par[j] <= .LT[1] + 1e-3) keep[c(j, 5)] <- FALSE
  if (abs(par[5]) >= .ZR - 0.01) keep[5] <- FALSE
  V <- matrix(NA_real_, 5, 5)
  Hs <- H[keep, keep, drop = FALSE]
  ev <- eigen(Hs, symmetric = TRUE, only.values = TRUE)$values
  if (all(ev > 1e-8)) {
    V[] <- 0
    V[keep, keep] <- solve(Hs)
  }
  nm <- c("logit.sens", "logit.spec", "log.tau.sens", "log.tau.spec", "atanh.rho")
  dimnames(V) <- list(nm, nm)
  attr(V, "estimated") <- keep
  V
}
