# Complete studies: mada2 against the mada package (0.5.12). mada fits the bivariate
# model with a normal approximation to the observed logits and a continuity
# correction, so the two agree closely only when the studies are large.
library(mada2)
if (requireNamespace("mada", quietly = TRUE)) {
  data("AuditC", package = "mada")
  f <- mada2(AuditC)
  m <- mada::reitsma(AuditC, method = "ml")
  sm <- summary(m)$coefficients
  cat("AuditC (14 complete studies, large)\n")
  print(rbind(mada2 = c(sens = plogis(coef(f)[[1]]), spec = plogis(coef(f)[[2]]), coef(f)[3:5], AUC = AUC(f)$estimate),
              mada = c(sm[3, 1], 1 - sm[4, 1], sqrt(diag(m$Psi)), -cov2cor(m$Psi)[1, 2], summary(m)$AUC$AUC)), digits = 4)
  us <- subset(breastimaging, modality == "Ultrasound" & !is.na(TN))
  f <- mada2(us); m <- mada::reitsma(us, method = "ml"); sm <- summary(m)$coefficients
  cat("Ultrasound, 7 complete studies (small, many zero cells)\n")
  print(rbind(mada2 = c(sens = plogis(coef(f)[[1]]), spec = plogis(coef(f)[[2]])), mada = c(sm[3, 1], 1 - sm[4, 1])), digits = 4)
}
