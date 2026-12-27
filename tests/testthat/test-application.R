# Breast imaging during pregnancy and lactation: reference values of the estimates.
test_that("ultrasound results are reproduced", {
  f <- mada2(us)
  f0 <- mada2(us, studies = "complete")
  expect_equal(pct(f0, "sens"), c(90.8, 46.4, 99.1))
  expect_equal(pct(f0, "spec"), c(88.8, 67.5, 96.8))
  expect_equal(pct(f0, "AUC"), c(95.4, 83.6, 98.8))
  expect_equal(pct(f, "sens"), c(97.5, 91.1, 99.3))
  expect_equal(pct(f, "spec"), c(85.8, 62.4, 95.6))
  expect_equal(pct(f, "AUC"), c(97.3, 87.4, 99.5))
  expect_equal(round(100 * unlist(sroc(f, 0.05)[2:4], use.names = FALSE), 1), c(87.7, 33.3, 99.0))
  expect_equal(round(100 * unlist(sroc(f0, 0.05)[2:4], use.names = FALSE), 1), c(76.0, 25.5, 96.7))
  expect_equal(unname(round(coef(f)[3:5], 2)), c(1.83, 1.24, -0.65))
  expect_equal(unname(round(coef(f0)[3:5], 2)), c(1.64, 1.27, -0.86))
  expect_equal(f$logLik, -58.219294, tolerance = 1e-7)
  e <- summary(f)$estimates
  expect_equal(round(unlist(e[e$measure == "tau.sens", 2:4], use.names = FALSE), 2), c(1.83, 0.98, 3.41))
  expect_equal(round(unlist(e[e$measure == "MOR.sens", 2:4], use.names = FALSE), 1), c(5.7, 2.6, 25.9))
  expect_equal(round(100 * e$estimate[e$measure %in% c("I2.sens", "I2.spec")]), c(14, 81))
  f2 <- mada2(us, bias = 2)
  expect_equal(pct(f2, "sens"), c(95.4, 85.6, 98.6))
  expect_equal(pct(f2, "spec"), c(86.7, 65.8, 95.7))
})

test_that("the design-bias analysis of ultrasound is reproduced", {
  db <- designbias(mada2(us), bound = 2, n = 11, fpr = 0.05)
  r <- db$range
  expect_equal(round(100 * unlist(r[r$measure == "sens", -1], use.names = FALSE), 1), c(95.4, 97.5, 85.6, 99.3))
  expect_equal(round(100 * unlist(r[r$measure == "spec", -1], use.names = FALSE), 1), c(85.8, 86.7, 62.4, 95.7))
  expect_equal(round(100 * unlist(r[r$measure == "AUC", -1], use.names = FALSE), 1), c(96.5, 97.3, 87.4, 99.5))
  expect_equal(round(100 * unlist(r[4, -1], use.names = FALSE), 1), c(83.0, 87.7, 32.8, 99.0))
  expect_equal(nrow(db$path), 11 * 4)
  expect_s3_class(as.data.frame(db), "data.frame")
})

test_that("mammography and MRI results are reproduced, with estimates on the boundary", {
  expect_equal(pct(mada2(mammo, studies = "complete"), "sens"), c(78.8, 15.2, 98.7))
  expect_equal(pct(mada2(mammo, studies = "complete"), "spec"), c(95.2, 25.1, 99.9))
  expect_equal(pct(mada2(mammo), "sens"), c(79.6, 74.7, 83.6))
  expect_equal(pct(mada2(mammo), "spec"), c(94.7, 60.7, 99.5))
  expect_equal(pct(mada2(mammo, bias = 2), "sens"), c(66.9, 60.4, 72.8))
  m0 <- mada2(mri, studies = "complete")
  expect_equal(pct(m0, "sens"), c(94.7, 66.0, 99.4))
  expect_equal(pct(m0, "spec"), c(81.3, 63.0, 91.7))
  expect_true(all(mada2:::at_boundary(m0)[1:2]))
  expect_warning(s <- sroc(m0, 0.05), "not determined")
  expect_true(is.na(s$sens))
  expect_true(is.na(AUC(m0)$estimate))
  expect_equal(pct(mada2(mri), "sens"), c(97.8, 79.6, 99.8))
  expect_equal(pct(mada2(mri), "spec"), c(82.6, 29.9, 98.1))
  expect_equal(pct(mada2(mri, bias = 2), "sens"), c(96.1, 89.4, 98.6))
})

test_that("predictions of the unreported specificity are reproduced", {
  p <- predict(mada2(us))
  inc <- p[p$type == "sens only", ]
  expect_equal(round(100 * range(inc$spec.pred), 1), c(75.1, 94.5))
  expect_equal(inc$study[which.min(inc$spec.pred)], "Taskin")
  expect_equal(round(100 * plogis(mean(qlogis(inc$spec.pred))), 1), 84.3)
  expect_equal(round(100 * plogis(mean(qlogis(p$spec.pred[p$type == "complete"]))), 1), 88.7)
  # the estimates are the averages of the predicted logits
  expect_equal(mean(qlogis(p$spec.pred)), coef(mada2(us))[["logit.spec"]], tolerance = 1e-5)
  expect_equal(mean(qlogis(p$sens.pred)), coef(mada2(us))[["logit.sens"]], tolerance = 1e-5)
})
