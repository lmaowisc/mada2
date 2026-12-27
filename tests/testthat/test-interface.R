test_that("exchanging the roles of the two measures exchanges the results", {
  f <- mada2(us)
  g <- mada2(TP = us$TN, FN = us$FP, FP = us$FN, TN = us$TP)
  expect_equal(f$logLik, g$logLik, tolerance = 1e-8)
  expect_equal(unname(coef(f)), unname(coef(g))[c(2, 1, 4, 3, 5)], tolerance = 1e-4)
  expect_equal(predict(f)$spec.pred, predict(g)$sens.pred, tolerance = 1e-4)
  expect_equal(unname(g$df), c(6, 22, 6))
  expect_equal(unname(f$df), c(22, 6, 6))
})

test_that("a mixture of both kinds of incomplete studies is handled", {
  mx <- us
  mx[1:2, c("TP", "FN")] <- NA
  h <- mada2(mx)
  expect_equal(as.vector(table(h$data$type)), c(5, 16, 2))
  expect_equal(unname(h$n), c(23, 5, 21, 7))
  d <- h$data
  expect_equal(h$logLik, ref_loglik(h$par, d$TP, d$n1, d$TN, d$n0), tolerance = 1e-8)
  db <- designbias(h, bound = c(sens = 2, spec = 1.5), n = 3)
  expect_equal(nrow(db$path), 9 * 3)
  expect_error(plot(db), "one kind")
  p <- predict(h)
  expect_true(all(is.na(p$sens.obs[1:2])) && !anyNA(p$sens.pred))
})

test_that("counts can be given as columns, vectors, NA or zero", {
  f <- mada2(us)
  z <- us; z$FP[is.na(z$FP)] <- 0; z$TN[is.na(z$TN)] <- 0
  expect_equal(coef(mada2(z)), coef(f))
  names(z)[4:7] <- c("a", "b", "c", "d")
  expect_equal(coef(mada2(z, TP = "a", FN = "b", FP = "c", TN = "d")), coef(f))
  expect_equal(coef(mada2(TP = us$TP, FN = us$FN, FP = us$FP, TN = us$TN)), coef(f))
  expect_equal(f$data$study, us$study)
  cc <- us[!is.na(us$TN), ]
  expect_equal(coef(mada2(cc)), coef(mada2(us, studies = "complete")))
})

test_that("invalid input is rejected", {
  expect_error(mada2(us, TP = "nope"), "not found")
  bad <- us; bad$FP[1] <- NA
  expect_error(mada2(bad), "both be given or both be NA")
  bad <- us; bad$TP[1] <- -1
  expect_error(mada2(bad), "nonnegative")
  bad <- us; bad$TP[1] <- 1.5
  expect_error(mada2(bad), "integers")
  expect_error(mada2(us[is.na(us$TN), ]), "No study reports specificity")
  expect_error(mada2(us[is.na(us$TN), ], studies = "complete"), "no complete studies")
  expect_error(mada2(us, bias = -1), "positive")
  expect_error(mada2(us, bias = c(1, 2)), "named")
  expect_error(designbias(mada2(us, studies = "complete")), "all studies")
  expect_error(designbias(mada2(us[!is.na(us$TN), ])), "no incomplete")
})

test_that("a fit without complete studies leaves the correlation unidentified", {
  nc <- us
  nc[!is.na(nc$TN), c("TP", "FN")] <- NA
  expect_warning(f <- mada2(nc), "not identified")
  expect_true(is.na(coef(f)[["rho"]]))
  e <- summary(f)$estimates
  expect_true(is.na(e$estimate[e$measure == "rho"]))
  expect_false(is.na(e$conf.low[e$measure == "sens"]))
})

test_that("methods return the documented structures", {
  f <- mada2(us)
  s <- summary(f, level = 0.9)
  expect_s3_class(s, "summary.mada2")
  expect_named(s$estimates, c("measure", "estimate", "conf.low", "conf.high", "std.error", "scale", "df"))
  expect_identical(as.data.frame(s), s$estimates)
  expect_true(all(c("sens", "spec", "AUC", "DOR", "LRpos", "LRneg", "tau.sens", "rho") %in% s$estimates$measure))
  expect_equal(dim(vcov(f)), c(5L, 5L))
  ci <- confint(f)
  expect_equal(rownames(ci), names(coef(f)))
  expect_equal(plogis(ci["logit.sens", ]), unlist(summary(f)$estimates[1, 3:4]), ignore_attr = TRUE)
  expect_equal(nobs(f), 23)
  expect_equal(attr(logLik(f), "df"), 5)
  expect_true(is.finite(AIC(f)))
  a <- AUC(f)
  expect_named(a, c("estimate", "conf.low", "conf.high", "std.error", "df"))
  r <- sroc(f)
  expect_equal(nrow(r), 99)
  expect_true(all(diff(r$sens) > 0))
  # the curve passes through the summary point
  expect_equal(sroc(f, fpr = 1 - plogis(coef(f)[["logit.spec"]]))$sens, plogis(coef(f)[["logit.sens"]]))
  d <- descriptives(us)
  expect_s3_class(d, "descriptives")
  expect_equal(d$counts$studies, c(7, 16, 0))
  expect_equal(d$counts$cases, c(83, 540, 0))
  expect_equal(d$counts$noncases, c(580, 0, 0))
  expect_equal(sum(is.na(as.data.frame(d)$spec)), 16)
  expect_output(print(f), "23 studies: 7 complete, 16 with sensitivity only")
  expect_output(print(s), "Heterogeneity between studies")
  expect_output(print(d), "exact")
  expect_output(print(descriptives(us, method = "wilson")), "Wilson")
})

test_that("plots are drawn without error", {
  f <- mada2(us)
  pdf(NULL)
  on.exit(dev.off())
  expect_null(plot(f))
  expect_null(plot(mada2(us, studies = "complete"), add = TRUE, sroclty = 2))
  expect_null(plot(mada2(mri)))
  expect_null(forest(f))
  expect_null(forest(f, type = "spec", method = "wilson"))
  expect_invisible(plot(designbias(f, n = 3)))
})
