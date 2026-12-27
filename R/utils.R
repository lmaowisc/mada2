# Internal helpers ------------------------------------------------------------

expit <- function(x) stats::plogis(x)
logit <- function(p) stats::qlogis(p)

# Bounds of the working parameters: log scales and atanh of the correlation.
.LT <- c(-7, 3.5)
.ZR <- 5
.MU <- 15

# Quantile of the t distribution; NA when there are no degrees of freedom.
tq <- function(level, df) {
  ifelse(df >= 1, stats::qt(1 - (1 - level) / 2, pmax(df, 1)), NA_real_)
}

# Exact (Clopper-Pearson) or Wilson interval for a binomial proportion.
binom_ci <- function(y, n, level = 0.95, method = c("exact", "wilson")) {
  method <- match.arg(method)
  a <- (1 - level) / 2
  if (method == "exact") {
    lo <- ifelse(y == 0, 0, stats::qbeta(a, y, n - y + 1))
    hi <- ifelse(y == n, 1, stats::qbeta(1 - a, y + 1, n - y))
  } else {
    z <- stats::qnorm(1 - a)
    p <- y / n
    mid <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
    hw <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
    lo <- pmax(0, mid - hw)
    hi <- pmin(1, mid + hw)
  }
  cbind(lower = lo, upper = hi)
}

# Assemble the study-level counts from a data frame or from vectors.
get_counts <- function(data, TP, FN, FP, TN, names) {
  pick <- function(v, nm) {
    if (is.character(v) && length(v) == 1L) {
      if (is.null(data)) stop("'data' is missing, so '", nm, "' must be a vector of counts.", call. = FALSE)
      if (!v %in% colnames(data)) stop("Column '", v, "' not found in 'data'.", call. = FALSE)
      v <- data[[v]]
    }
    if (!is.numeric(v) && !all(is.na(v))) stop("'", nm, "' must be numeric.", call. = FALSE)
    as.numeric(v)
  }
  if (!is.null(data)) data <- as.data.frame(data)
  tp <- pick(TP, "TP"); fn <- pick(FN, "FN"); fp <- pick(FP, "FP"); tn <- pick(TN, "TN")
  n <- length(tp)
  if (n == 0L || length(fn) != n || length(fp) != n || length(tn) != n)
    stop("TP, FN, FP and TN must have the same positive length.", call. = FALSE)
  if (is.null(names)) {
    names <- if (!is.null(data) && !is.null(data$names)) data$names
             else if (!is.null(data) && !is.null(data$study)) data$study
             else paste("Study", seq_len(n))
  } else if (is.character(names) && length(names) == 1L && !is.null(data) && names %in% colnames(data)) {
    names <- data[[names]]
  }
  names <- as.character(names)
  if (length(names) != n) stop("'names' must have one entry per study.", call. = FALSE)
  if (any(xor(is.na(tp), is.na(fn))))
    stop("TP and FN must both be given or both be NA in each study.", call. = FALSE)
  if (any(xor(is.na(fp), is.na(tn))))
    stop("FP and TN must both be given or both be NA in each study.", call. = FALSE)
  v <- c(tp, fn, fp, tn)
  v <- v[!is.na(v)]
  if (any(v < 0) || any(abs(v - round(v)) > 1e-8))
    stop("Counts must be nonnegative integers.", call. = FALSE)
  tp[is.na(tp)] <- 0; fn[is.na(fn)] <- 0; fp[is.na(fp)] <- 0; tn[is.na(tn)] <- 0
  n1 <- tp + fn
  n0 <- fp + tn
  if (any(n1 + n0 == 0)) stop("Each study must report at least one patient.", call. = FALSE)
  type <- ifelse(n1 > 0 & n0 > 0, "complete", ifelse(n1 > 0, "sens only", "spec only"))
  data.frame(study = names, TP = tp, FN = fn, FP = fp, TN = tn, n1 = n1, n0 = n0,
             type = factor(type, levels = c("complete", "sens only", "spec only")),
             stringsAsFactors = FALSE)
}
