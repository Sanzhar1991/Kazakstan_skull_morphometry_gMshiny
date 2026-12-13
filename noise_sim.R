# Simulated digitising error: how much random landmark error could the regional / sex effects tolerate?
# No new measurements needed. Run in RStudio: Session > Set Working Directory > To Source File Location, then Source.
# Uses the same files and settings as robustness.R. Output: noise_sim_<view>.txt and noise_sim_summary.csv
library(geomorph)

views <- list(dorsal = "Dorsal_full_clean.tps", lateral = "Latheral_full.tps", ventral = "Ventral_full_clean.tps")
covar_file <- "Bear_Dorsal_Skull_Ontogeny_Covariates_1.csv"
spec_id <- "imageID"
col_subspecies <- "Subspecies"; col_sex <- "Sex"; col_region <- "General_Region"
noise_levels <- c(0.005, 0.01, 0.02, 0.03)   # SD of random error per coordinate, as a fraction of the specimen's mean
                                             # landmark distance from its centroid (0.5%, 1%, 2%, 3%)
n_sim  <- 200      # simulated datasets per noise level (use 100 if it is too slow)
n_perm <- 199      # permutations per test inside each simulation
set.seed(1)

norm_id <- function(x) tolower(tools::file_path_sans_ext(trimws(as.character(x))))
covar <- read.csv(covar_file, stringsAsFactors = FALSE, check.names = FALSE)
covar$ID <- covar[[1]]
summ <- list()

for (v in names(views)) {
  sink(paste0("noise_sim_", v, ".txt"), split = TRUE)
  cat("=========== VIEW:", v, "===========\n")
  lms <- NULL
  for (sid in unique(c(spec_id, "imageID", "ID"))) {
    l0 <- tryCatch(readland.tps(views[[v]], specID = sid, negNA = TRUE, warnmsg = FALSE), error = function(e) NULL)
    if (is.null(l0)) next
    if (!any(is.na(match(norm_id(dimnames(l0)[[3]]), norm_id(covar$ID))))) { lms <- l0; cat("Specimen names read with specID =", sid, "\n"); break }
    if (is.null(lms)) lms <- l0
  }
  ids <- dimnames(lms)[[3]]
  cv <- covar[match(norm_id(ids), norm_id(covar$ID)), ]
  if (any(is.na(cv$ID))) { sink(); stop("Specimen names do not match between ", views[[v]], " and ", covar_file) }
  subsp <- factor(cv[[col_subspecies]]); sex <- factor(cv[[col_sex]]); region <- factor(cv[[col_region]])
  p <- dim(lms)[1]; n <- dim(lms)[3]
  # root-mean-square distance of the landmarks from the specimen centroid (raw units)
  rms <- sapply(seq_len(n), function(i) { x <- lms[, , i]; sqrt(mean(rowSums(sweep(x, 2, colMeans(x))^2))) })

  noisy <- function(eps) {
    out <- lms
    for (i in seq_len(n)) out[, , i] <- lms[, , i] + matrix(rnorm(p * 2, 0, eps * rms[i]), p, 2)
    out
  }
  fit <- function(arr) {
    dimnames(arr)[[3]] <- paste0("s", seq_len(dim(arr)[3]))
    g <- gpagen(arr, print.progress = FALSE)
    d <- geomorph.data.frame(shape = g$coords, subspecies = subsp, sex = sex, region = region)
    m <- procD.lm(shape ~ subspecies + sex + region, data = d, iter = n_perm, SS.type = "I", print.progress = FALSE)
    tb <- m$aov.table
    c(R2_region = tb["region", "Rsq"], p_region = tb["region", "Pr(>F)"], R2_sex = tb["sex", "Rsq"], p_sex = tb["sex", "Pr(>F)"])
  }
  icc <- function(a1, a2) {          # repeatability of shape between two noisy copies of the whole sample
    both <- abind::abind(a1, a2, along = 3)
    dimnames(both)[[3]] <- paste0("s", seq_len(2 * n))   # unique names (duplicates break procD.lm)
    g <- gpagen(both, print.progress = FALSE)
    d <- geomorph.data.frame(coords = g$coords, id = factor(rep(seq_len(n), 2)))
    m <- procD.lm(coords ~ id, data = d, iter = 2, print.progress = FALSE)$aov.table
    s2a <- (m["id", "MS"] - m["Residuals", "MS"]) / 2
    s2a / (s2a + m["Residuals", "MS"])
  }

  base <- fit(lms)
  cat("\nObserved data (no added error): region R2 =", round(unname(base["R2_region"]), 3), " p =", round(base["p_region"], 3),
      "; sex R2 =", round(base["R2_sex"], 3), " p =", round(base["p_sex"], 3), "\n")
  res <- NULL
  for (eps in noise_levels) {
    sims <- t(sapply(seq_len(n_sim), function(k) fit(noisy(eps))))
    rep_icc <- mean(sapply(seq_len(20), function(k) icc(noisy(eps), noisy(eps))))
    row <- data.frame(view = v, noise_pct = 100 * eps,
                      approx_repeatability = round(rep_icc, 3),
                      median_R2_region = round(median(sims[, "R2_region"]), 3),
                      R2_region_2.5 = round(unname(quantile(sims[, "R2_region"], 0.025)), 3),
                      R2_region_97.5 = round(unname(quantile(sims[, "R2_region"], 0.975)), 3),
                      prop_region_p_below_0.05 = round(mean(sims[, "p_region"] < 0.05), 2),
                      median_p_region = round(median(sims[, "p_region"]), 3),
                      prop_sex_p_below_0.05 = round(mean(sims[, "p_sex"] < 0.05), 2), row.names = NULL)
    rownames(row) <- NULL
    res <- rbind(res, row)
    cat("\nNoise", 100 * eps, "% done\n")
  }
  cat("\nSimulated digitising error (", n_sim, "datasets per level, ", n_perm, "permutations per test):\n", sep = "")
  print(res, row.names = FALSE)
  summ[[v]] <- res
  sink()
}
allres <- do.call(rbind, unname(summ)); rownames(allres) <- NULL
write.csv(allres, "noise_sim_summary.csv", row.names = FALSE)
cat("\nDone. Send me noise_sim_dorsal.txt, noise_sim_lateral.txt, noise_sim_ventral.txt and noise_sim_summary.csv\n")
