# Study-level counts of the breast imaging review (Weber et al., 2025), with the
# counts of Ishida et al. (1992) and Nissan et al. (2023) taken from the articles.
# Rows: study, TP, FP, TN, FN (NA = case series without patients without cancer).
year <- c(Ahn = 2003, Bock = 2006, Chung = 2020, Cordoba = 2013, Espinosa = 2005,
          Haliloglu = 2019, Ishida = 1992, Jafari = 2023, Langer = 2014, Liberman = 1994,
          Myers = 2017, Nishanova = 2020, Nissan = 2023, Obenauer = 2007, Oh = 2017,
          Qian = 2019, Reyes = 2020, Robbins = 2011, Samuels = 1998, Son = 2006,
          Taron = 2019, Taskin = 2019, Taylor = 2011, Wang = 2019, Yang = 2006)
reread <- c("Ahn", "Espinosa", "Oh", "Samuels", "Taskin", "Taylor", "Yang")
mk <- function(modality, ...) {
  r <- list(...)
  d <- data.frame(modality = modality,
                  study = vapply(r, function(x) x[[1]], ""),
                  TP = vapply(r, function(x) x[[2]], 0),
                  FN = vapply(r, function(x) x[[5]], 0),
                  FP = vapply(r, function(x) x[[3]], 0),
                  TN = vapply(r, function(x) x[[4]], 0), stringsAsFactors = FALSE)
  d$year <- unname(year[d$study])
  d$reread <- is.na(d$TN) & d$study %in% reread
  d[, c("modality", "study", "year", "TP", "FN", "FP", "TN", "reread")]
}
us <- mk("Ultrasound",
  list("Bock",5,2,17,5), list("Chung",5,48,114,0), list("Haliloglu",3,1,73,0), list("Obenauer",2,0,23,2),
  list("Qian",50,63,92,1), list("Robbins",4,17,101,0), list("Son",6,6,23,0),
  list("Cordoba",21,NA,NA,1), list("Ishida",39,NA,NA,3), list("Jafari",31,NA,NA,0), list("Langer",57,NA,NA,17),
  list("Liberman",6,NA,NA,0), list("Myers",33,NA,NA,0), list("Nishanova",26,NA,NA,4), list("Reyes",32,NA,NA,1),
  list("Taron",19,NA,NA,0), list("Wang",110,NA,NA,18),
  list("Ahn",19,NA,NA,0), list("Espinosa",5,NA,NA,0), list("Oh",9,NA,NA,0), list("Taskin",47,NA,NA,0),
  list("Taylor",21,NA,NA,0), list("Yang",21,NA,NA,0))
mammo <- mk("Mammography",
  list("Bock",8,0,12,2), list("Obenauer",2,0,14,2), list("Robbins",4,6,75,0),
  list("Cordoba",16,NA,NA,8), list("Ishida",34,NA,NA,16), list("Langer",72,NA,NA,17), list("Liberman",18,NA,NA,5),
  list("Myers",30,NA,NA,3), list("Nishanova",24,NA,NA,6), list("Reyes",33,NA,NA,10), list("Taron",12,NA,NA,7),
  list("Wang",40,NA,NA,8),
  list("Ahn",13,NA,NA,2), list("Espinosa",5,NA,NA,0), list("Oh",4,NA,NA,0), list("Samuels",5,NA,NA,3),
  list("Taskin",41,NA,NA,6), list("Taylor",14,NA,NA,5), list("Yang",18,NA,NA,2))
mri <- mk("MRI",
  list("Espinosa",5,0,2,0), list("Nissan",62,26,106,4), list("Obenauer",4,0,5,0),
  list("Myers",52,NA,NA,1), list("Taron",19,NA,NA,0),
  list("Oh",9,NA,NA,0), list("Taskin",18,NA,NA,0), list("Taylor",6,NA,NA,0))
breastimaging <- rbind(us, mammo, mri)
for (v in c("year", "TP", "FN", "FP", "TN")) breastimaging[[v]] <- as.integer(breastimaging[[v]])
rownames(breastimaging) <- NULL
save(breastimaging, file = "data/breastimaging.rda", version = 2, compress = "bzip2")
