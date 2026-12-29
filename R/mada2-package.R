#' mada2: Meta-Analysis of Diagnostic Accuracy with Incomplete Studies
#'
#' Extends the bivariate random-effects model for meta-analysis of diagnostic
#' accuracy from complete studies to studies that report only sensitivity or
#' only specificity.
#'
#' The main function is [mada2()], which fits the model to all studies or to
#' the complete studies. Its methods give the summary measures
#' ([summary()][summary.mada2]), the summary ROC curve ([sroc()]) and the area
#' under it ([AUC()]), study-specific predictions
#' ([predict()][predict.mada2]) and plots ([plot()][plot.mada2], [forest()]).
#' [designbias()] examines the sensitivity of the results to a design bias in
#' the incomplete studies, and [descriptives()] describes the primary studies.
#'
#' @references
#' Mao L, Fowler AM, Weber BW. Meta-analysis of diagnostic accuracy with
#' incomplete study-level data. Manuscript.
#'
#' @useDynLib mada2, .registration = TRUE
#' @keywords internal
"_PACKAGE"

#' Breast imaging during pregnancy and lactation
#'
#' Study-level counts from a systematic review of ultrasound, mammography and
#' magnetic resonance imaging (MRI) for the detection of breast cancer in
#' symptomatic pregnant and lactating patients. Many of the studies are case
#' series of patients with cancer, which report sensitivity but not
#' specificity.
#'
#' @format A data frame with 50 rows, one per study and modality, and 8
#' variables:
#' \describe{
#'   \item{`modality`}{`"Ultrasound"`, `"Mammography"` or `"MRI"`;}
#'   \item{`study`}{first author of the study;}
#'   \item{`year`}{year of publication;}
#'   \item{`TP`}{number of patients with cancer and a positive result;}
#'   \item{`FN`}{number of patients with cancer and a negative result;}
#'   \item{`FP`}{number of patients without cancer and a positive result,
#'     `NA` for a case series;}
#'   \item{`TN`}{number of patients without cancer and a negative result,
#'     `NA` for a case series;}
#'   \item{`reread`}{`TRUE` for a case series in which the images were read
#'     again for the study.}
#' }
#' @details
#' The counts are those of the review, except for two studies whose counts
#' were taken from the original articles. For Ishida et al. (1992), they follow
#' from the reported proportions of cancers correctly diagnosed. For Nissan et
#' al. (2023), they are averages over six readers, rounded to integers.
#' @source
#' Weber BW, Mao L, Salem K, et al. (2025). Performance of diagnostic breast
#' imaging in symptomatic pregnant and lactating patients: systematic review
#' and meta-analysis. *Radiology: Imaging Cancer*, 7(3), e240281.
#' \doi{10.1148/rycan.240281}
#'
#' Ishida T, Yokoe T, Kasumi F, et al. (1992). Clinicopathologic
#' characteristics and prognosis of breast cancer patients associated with
#' pregnancy and lactation: analysis of case-control study in Japan.
#' *Japanese Journal of Cancer Research*, 83, 1143-1149.
#' \doi{10.1111/j.1349-7006.1992.tb02737.x}
#'
#' Nissan N, Massasa EEM, Bauer E, et al. (2023). MRI can accurately diagnose
#' breast cancer during lactation. *European Radiology*, 33, 2935-2944.
#' \doi{10.1007/s00330-022-09234-z}
#' @examples
#' table(breastimaging$modality, is.na(breastimaging$TN))
"breastimaging"
