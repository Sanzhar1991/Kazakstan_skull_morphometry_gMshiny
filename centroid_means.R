# Mean centroid size by sex, region and subspecies for each view -> centroid_means.txt
library(geomorph)
views <- list(
  dorsal  = "Dorsal_full_clean.tps",
  lateral = "Latheral_full.tps",      # edit to your file names
  ventral = "Ventral_full_clean.tps"
)
covar_file <- "Bear_Dorsal_Skull_Ontogeny_Covariates_1.csv"
spec_id    <- "ID"
col_subspecies <- "Subspecies"; col_sex <- "Sex"; col_region <- "General_Region"

norm_id <- function(x) tolower(tools::file_path_sans_ext(trimws(as.character(x))))
covar <- read.csv(covar_file, stringsAsFactors = FALSE, check.names = FALSE)
covar$ID <- covar[[1]]

sink("centroid_means.txt", split = TRUE)
for (v in names(views)) {
  lms <- readland.tps(views[[v]], specID = spec_id, negNA = TRUE, warnmsg = FALSE)
  gpa <- gpagen(lms, print.progress = FALSE)
  ids <- dimnames(gpa$coords)[[3]]
  cv  <- covar[match(norm_id(ids), norm_id(covar$ID)), ]
  d <- data.frame(CS = as.numeric(gpa$Csize), Sex = cv[[col_sex]],
                  Region = cv[[col_region]], Subspecies = cv[[col_subspecies]])
  cat("\n=========== VIEW:", v, " N =", nrow(d), "===========\n")
  for (g in c("Sex", "Region", "Subspecies")) {
    cat("\n--- centroid size by", g, "---\n")
    res <- do.call(rbind, lapply(split(d$CS, d[[g]]), function(x)
      data.frame(n = length(x), mean = mean(x), sd = if (length(x) > 1) sd(x) else NA,
                 min = min(x), max = max(x))))
    print(round(res, 2))
  }
}
sink()
cat("Done. Send centroid_means.txt\n")
