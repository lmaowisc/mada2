# mada2

Meta-analysis of diagnostic accuracy with incomplete studies.

Many studies in a meta-analysis of diagnostic accuracy report only part of the
test results. A case series, for example, reports sensitivity but not
specificity. **mada2** fits the bivariate binomial-normal random-effects model
to all studies, treating the unreported results as missing at random, instead
of discarding the incomplete studies. It follows the interface of the
[mada](https://CRAN.R-project.org/package=mada) package for complete studies
and reduces to the standard bivariate model when every study is complete.

## Installation

```r
# install.packages("remotes")
remotes::install_github("lmaowisc/mada2")
```

## Example

```r
library(mada2)
us <- subset(breastimaging, modality == "Ultrasound")   # 7 complete studies, 16 case series

fit <- mada2(us)                           # all studies
fit0 <- mada2(us, studies = "complete")    # the standard analysis

summary(fit)$estimates                     # estimates and intervals as a data frame
sroc(fit, fpr = 0.05)                      # sensitivity at 95% specificity
AUC(fit)                                   # area under the summary ROC curve
predict(fit)                               # predicted specificity of the case series
designbias(fit, bound = 2)                 # sensitivity to design bias in the case series
plot(fit); forest(fit)
```

Studies that report only specificity are entered with `NA` in `TP` and `FN`,
and a dataset may contain both kinds of incomplete studies.

## Main functions

| Function | Purpose |
| --- | --- |
| `mada2()` | Fit the model to all studies or to the complete studies |
| `summary()` | Median sensitivity and specificity, heterogeneity, area under the curve and likelihood ratios, as a data frame |
| `sroc()`, `AUC()` | Summary ROC curve and the area under it, with confidence intervals |
| `predict()` | Sensitivity and specificity of each study, including the unreported measure |
| `designbias()` | Range of the summaries under a bounded design bias of the incomplete studies |
| `plot()`, `forest()` | Summary ROC plot and forest plot |
| `descriptives()` | Observed sensitivity and specificity by study |

## Reference

Mao L, Fowler AM, Weber BW. Meta-analysis of diagnostic accuracy with
incomplete study-level data. Manuscript.
