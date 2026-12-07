# Checks for the dorsal view: (A) does the regional effect depend on LM7 or on flagged skulls?
# (B) digitising error from re-digitised specimens (optional). Output: sensitivity_dorsal.txt
library(geomorph)

# ---------------- SETTINGS (same as in the other scripts) ----------------
tps_file   <- "Dorsal_full_clean.tps"
covar_file <- "Bear_Dorsal_Skull_Ontogeny_Covariates_1.csv"
spec_id    <- "ID"
col_subspecies <- "Subspecies"; col_sex <- "Sex"; col_region <- "General_Region"
lm_check   <- 7                       # landmark to test (coronal suture at the midline)
outliers   <- c("A_17", "A_20")       # specimens flagged by the Tukey fence in the dorsal view
# Optional: a second tps file with the SAME specimens digitised again (ideally >= 10, a few days later,
# same landmark order, same specimen names). Leave NULL if you have none.
replicate_file <- NULL                # e.g. "Dorsal_replicate.tps"
n_perm <- 999
# --------------------------------------------------------------------------

norm_id <- function(x) tolower(tools::file_path_sans_ext(trimws(as.character(x))))
covar <- read.csv(covar_file, stringsAsFactors = FALSE, check.names = FALSE)
covar$ID <- covar[[1]]
lms <- readland.tps(tps_file, specID = spec_id, negNA = TRUE, warnmsg = FALSE)
ids <- dimnames(lms)[[3]]
cv  <- covar[match(norm_id(ids), norm_id(covar$ID)), ]
stopifnot(!any(is.na(cv$ID)))
meta <- data.frame(subspecies = factor(cv[[col_subspecies]]), sex = factor(cv[[col_sex]]),
                   region = factor(cv[[col_region]]))

fit <- function(arr, m, label) {
  gpa <- gpagen(arr, print.progress = FALSE)
  gdf <- geomorph.data.frame(shape = gpa$coords, subspecies = m$subspecies, sex = m$sex, region = m$region)
  mod <- procD.lm(shape ~ subspecies + sex + region, iter = n_perm, SS.type = "I", data = gdf, print.progress = FALSE)
  tab <- mod$aov.table
  cat("\n---", label, "(N =", dim(arr)[3], ", landmarks =", dim(arr)[1], ") ---\n")
  print(tab)
  pca <- gm.prcomp(gpa$coords)
  cat("PC1, PC2 (% variance):", round(100 * pca$d[1:2] / sum(pca$d), 1), "\n")
  data.frame(model = label, N = dim(arr)[3], R2_region = round(tab["region", "Rsq"], 3),
             p_region = round(tab["region", "Pr(>F)"], 3),
             R2_sex = round(tab["sex", "Rsq"], 3), p_sex = round(tab["sex", "Pr(>F)"], 3),
             PC1 = round(100 * pca$d[1] / sum(pca$d), 1), stringsAsFactors = FALSE)
}

sink("sensitivity_dorsal.txt", split = TRUE)
cat("=== A. Sensitivity of the regional effect (shape ~ subspecies + sex + region, Type I) ===\n")
keep <- !(ids %in% outliers)
cat("Specimens excluded as outliers:", paste(ids[!keep], collapse = ", "), "\n")
res <- rbind(
  fit(lms, meta, "1. all landmarks, all specimens"),
  fit(lms[-lm_check, , ], meta, paste0("2. without LM", lm_check)),
  fit(lms[, , keep], meta[keep, ], "3. without flagged specimens"),
  fit(lms[-lm_check, , keep], meta[keep, ], paste0("4. without LM", lm_check, " and flagged specimens"))
)
cat("\n=== Summary ===\n"); print(res, row.names = FALSE)

# PC1 scores with and without LM7 (are the same specimens at the extremes?)
p1 <- gm.prcomp(gpagen(lms, print.progress = FALSE)$coords)$x[, 1]
p2 <- gm.prcomp(gpagen(lms[-lm_check, , ], print.progress = FALSE)$coords)$x[, 1]
cat("\nCorrelation of PC1 scores with vs without LM", lm_check, ": ", round(cor(p1, p2), 3), "\n", sep = "")

if (!is.null(replicate_file)) {
  cat("\n=== B. Digitising error (replicate digitisation) ===\n")
  rep_l <- readland.tps(replicate_file, specID = spec_id, negNA = TRUE, warnmsg = FALSE)
  common <- intersect(norm_id(dimnames(lms)[[3]]), norm_id(dimnames(rep_l)[[3]]))
  a1 <- lms[, , match(common, norm_id(dimnames(lms)[[3]])), drop = FALSE]
  a2 <- rep_l[, , match(common, norm_id(dimnames(rep_l)[[3]])), drop = FALSE]
  n <- length(common); p <- dim(a1)[1]
  cat("Specimens in both digitisations:", n, "\n")
  comb <- array(NA, c(p, 2, 2 * n)); comb[, , 1:n] <- a1; comb[, , (n + 1):(2 * n)] <- a2
  dimnames(comb)[[3]] <- c(paste0(common, "_1"), paste0(common, "_2"))
  g <- gpagen(comb, print.progress = FALSE)
  gdf <- geomorph.data.frame(shape = g$coords, id = factor(rep(common, 2)))
  an <- procD.lm(shape ~ id, iter = n_perm, data = gdf, print.progress = FALSE)$aov.table
  print(an)
  msa <- an["id", "MS"]; msw <- an["Residuals", "MS"]
  cat("Repeatability (ICC) of overall shape: ", round((msa - msw) / (msa + msw), 3), "\n", sep = "")
  d <- sapply(1:p, function(i) mean(sqrt((g$coords[i, 1, 1:n] - g$coords[i, 1, (n + 1):(2 * n)])^2 +
                                         (g$coords[i, 2, 1:n] - g$coords[i, 2, (n + 1):(2 * n)])^2)))
  names(d) <- paste0("LM", 1:p)
  cat("Mean distance between the two digitisations per landmark (Procrustes units):\n"); print(round(d, 4))
  cat("Between-specimen shape distance for comparison (mean Procrustes distance from the mean shape): ",
      round(mean(sqrt(rowSums(sapply(1:(2*n), function(i) as.vector(g$coords[, , i] - mshape(g$coords))^2) |> t()))), 4), "\n", sep = "")
} else cat("\n(No replicate digitisation supplied: digitising error not assessed.)\n")
sink()
cat("Done. Send sensitivity_dorsal.txt\n")
