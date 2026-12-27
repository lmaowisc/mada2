# Symmetry and special cases.
library(mada2)
us <- subset(breastimaging, modality == "Ultrasound")
f <- mada2(us)
# 1. Exchanging the roles of patients with and without the disease exchanges the results.
sw <- data.frame(TP = us$TN, FN = us$FP, FP = us$FN, TN = us$TP)
g <- mada2(sw)
a <- summary(f)$estimates; b <- summary(g)$estimates
ord <- c("spec", "sens", "tau.spec", "tau.sens", "rho", "MOR.spec", "MOR.sens", "I2.spec", "I2.sens")
cat("largest difference after exchanging the roles:",
    max(abs(as.matrix(a[match(c("sens", "spec", "tau.sens", "tau.spec", "rho", "MOR.sens", "MOR.spec", "I2.sens", "I2.spec"), a$measure), 2:4]) -
              as.matrix(b[match(ord, b$measure), 2:4])), na.rm = TRUE),
    "; log likelihood", f$logLik - g$logLik, "\n")
pf <- predict(f); pg <- predict(g)
cat("predictions:", max(abs(pf$spec.pred - pg$sens.pred)), "\n")
dbf <- designbias(f, n = 5)$range; dbg <- designbias(g, n = 5)$range
cat("design bias:", max(abs(as.matrix(dbf[1:2, -1]) - as.matrix(dbg[2:1, -1]))), "\n")
# 2. NA and zero counts are equivalent ways of marking an unreported measure.
z <- us; z$FP[is.na(z$FP)] <- 0; z$TN[is.na(z$TN)] <- 0
cat("NA versus zero:", max(abs(coef(mada2(z)) - coef(f))), "\n")
# 3. With complete studies only, the two analyses coincide.
cc <- us[!is.na(us$TN), ]
cat("all = complete when every study is complete:", max(abs(coef(mada2(cc)) - coef(mada2(us, studies = "complete")))), "\n")
# 4. Order of the studies does not matter.
cat("permutation:", max(abs(coef(mada2(us[sample(nrow(us)), ])) - coef(f))), "\n")
# 5. A mixture of the two kinds of incomplete studies, against the fixed grid.
source("validation/reference.R")
set.seed(5)
mx <- us; i <- which(!is.na(mx$TN))[1:2]; mx[i, c("TP", "FN")] <- NA
h <- mada2(mx); d <- h$data
cat("mixture: log likelihood minus fixed grid:", h$logLik - ref_loglik(h$par, d$TP, d$n1, d$TN, d$n0), "\n")
print(h)
# 6. No complete study.
nc <- rbind(transform(us[is.na(us$TN), ], FP = NA, TN = NA), transform(us[!is.na(us$TN), ], TP = NA, FN = NA))
print(suppressWarnings(mada2(nc)))
