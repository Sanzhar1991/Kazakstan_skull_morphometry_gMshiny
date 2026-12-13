# Robustness checks for all three views (no new measurements needed). Output: robustness_<view>.txt and robustness_summary.csv
#  A. order of model terms and Type II / III sums of squares (answers: "results depend on term order")
#  B. homogeneity of allometric slopes (logCS x region, logCS x sex)
#  C. leave-one-landmark-out: does the regional effect depend on any single landmark?
# Run in RStudio: Session > Set Working Directory > To Source File Location, then Source. Same settings as recompute_gmm.R.
library(geomorph)
set.seed(1)
views <- list(dorsal = "Dorsal_full_clean.tps", lateral = "Latheral_full.tps", ventral = "Ventral_full_clean.tps")
covar_file <- "Bear_Dorsal_Skull_Ontogeny_Covariates_1.csv"
spec_id <- "imageID"
col_subspecies <- "Subspecies"; col_sex <- "Sex"; col_region <- "General_Region"
n_perm     <- 9999
n_perm_disp <- 9999
set.seed(1)                       # makes permutation p-values reproducible

norm_id <- function(x) tolower(tools::file_path_sans_ext(trimws(as.character(x))))
covar <- read.csv(covar_file, stringsAsFactors = FALSE, check.names = FALSE)
covar$ID <- covar[[1]]
summ <- list()

pick <- function(mod, term) { t <- mod$aov.table; if (term %in% rownames(t)) c(R2 = round(t[term, "Rsq"], 3), p = round(t[term, "Pr(>F)"], 3)) else c(R2 = NA, p = NA) }

for (v in names(views)) {
  sink(paste0("robustness_", v, ".txt"), split = TRUE)
  cat("=========== VIEW:", v, "===========\n")
  # read specimen names: try the chosen spec_id first, then the other option, keep the one that matches the covariate table
  lms <- NULL
  for (sid in unique(c(spec_id, "imageID", "ID"))) {
    l0 <- tryCatch(readland.tps(views[[v]], specID = sid, negNA = TRUE, warnmsg = FALSE), error = function(e) NULL)
    if (is.null(l0)) next
    if (!any(is.na(match(norm_id(dimnames(l0)[[3]]), norm_id(covar$ID))))) { lms <- l0; cat("Specimen names read with specID =", sid, "\n"); break }
    if (is.null(lms)) lms <- l0   # keep first reading for the diagnostic message
  }
  ids <- dimnames(lms)[[3]]
  cv <- covar[match(norm_id(ids), norm_id(covar$ID)), ]
  if (any(is.na(cv$ID))) {
    cat("\nSpecimens in", views[[v]], "NOT found in the covariate table:\n"); print(ids[is.na(cv$ID)])
    cat("\nFirst names in the covariate table:\n"); print(head(covar$ID, 10))
    cat("\nFirst names in the tps file:\n"); print(head(ids, 10))
    sink(); stop("Specimen names do not match between ", views[[v]], " and ", covar_file, " (see lists above).")
  }
  meta <- data.frame(subspecies = factor(cv[[col_subspecies]]), sex = factor(cv[[col_sex]]), region = factor(cv[[col_region]]))
  gpa <- gpagen(lms, print.progress = FALSE)
  gdf <- geomorph.data.frame(shape = gpa$coords, logCS = log(gpa$Csize), subspecies = meta$subspecies, sex = meta$sex, region = meta$region)

  # ---- A. term order, SS types ----
  cat("\n--- A. Term order and SS type: shape models ---\n")
  # region is nested in subspecies, so subspecies cannot be tested after region (it would have 0 df).
  # Alternatives: sex first; region alone without subspecies (it absorbs subspecies); Type II / III for sex + region.
  forms <- list("subspecies+sex+region (Type I, main)" = list(shape ~ subspecies + sex + region, "I"),
                "sex+subspecies+region (Type I)"       = list(shape ~ sex + subspecies + region, "I"),
                "region+sex (Type I, no subspecies term)" = list(shape ~ region + sex, "I"),
                "sex+region (Type I, no subspecies term)" = list(shape ~ sex + region, "I"),
                "sex+region (Type II)"                 = list(shape ~ sex + region, "II"),
                "sex+region (Type III)"                = list(shape ~ sex + region, "III"))
  for (nm in names(forms)) {
    m <- tryCatch(procD.lm(forms[[nm]][[1]], data = gdf, iter = 999, SS.type = forms[[nm]][[2]], print.progress = FALSE),
                  error = function(e) { cat("\n", nm, ": could not be fitted (", conditionMessage(e), ")\n"); NULL })
    if (is.null(m)) next
    cat("\n", nm, "\n"); print(m$aov.table)
    summ[[length(summ) + 1]] <- data.frame(view = v, analysis = paste("A:", nm), R2_region = pick(m, "region")[1], p_region = pick(m, "region")[2],
                                           R2_sex = pick(m, "sex")[1], p_sex = pick(m, "sex")[2], R2_subsp = pick(m, "subspecies")[1], p_subsp = pick(m, "subspecies")[2])
  }

  # ---- B. slope homogeneity ----
  cat("\n--- B. Homogeneity of allometric slopes ---\n")
  fitB <- function(f, lab) {
    m <- tryCatch(procD.lm(f, data = gdf, iter = n_perm, print.progress = FALSE),
                  error = function(e) { cat("\n", lab, ": could not be fitted (", conditionMessage(e), ")\n"); NULL })
    if (!is.null(m)) { cat("\n", lab, "\n"); print(m$aov.table) }
    m
  }
  mb1 <- fitB(shape ~ logCS * region, "logCS * region")
  mb2 <- fitB(shape ~ logCS * sex, "logCS * sex")
  addB <- function(m, term, lab, col) if (!is.null(m)) {
    r <- pick(m, term)
    summ[[length(summ) + 1]] <<- data.frame(view = v, analysis = lab, R2_region = if (col == "region") r[1] else NA, p_region = if (col == "region") r[2] else NA,
                                            R2_sex = if (col == "sex") r[1] else NA, p_sex = if (col == "sex") r[2] else NA, R2_subsp = NA, p_subsp = NA) }
  addB(mb1, "logCS:region", "B: logCS x region interaction", "region")
  addB(mb2, "logCS:sex", "B: logCS x sex interaction", "sex")

  # ---- C. leave-one-landmark-out ----
  cat("\n--- C. Leave-one-landmark-out (shape ~ subspecies + sex + region) ---\n")
  pc_full <- gm.prcomp(gpa$coords)$x[, 1]
  res <- NULL
  for (l in seq_len(dim(lms)[1])) {
    g2 <- gpagen(lms[-l, , ], print.progress = FALSE)
    d2 <- geomorph.data.frame(shape = g2$coords, subspecies = meta$subspecies, sex = meta$sex, region = meta$region)
    m <- procD.lm(shape ~ subspecies + sex + region, data = d2, iter = 999, SS.type = "I", print.progress = FALSE)
    r <- abs(cor(pc_full, gm.prcomp(g2$coords)$x[, 1]))
    res <- rbind(res, data.frame(dropped_LM = l, R2_region = pick(m, "region")[1], p_region = pick(m, "region")[2],
                                 R2_sex = pick(m, "sex")[1], p_sex = pick(m, "sex")[2], abs_r_PC1_with_full = round(r, 3)))
  }
  print(res, row.names = FALSE)
  cat("\nRange of region R2:", range(res$R2_region), " range of region p:", range(res$p_region), "\n")
  summ[[length(summ) + 1]] <- data.frame(view = v, analysis = "C: leave-one-landmark-out (min R2 / max p)", R2_region = min(res$R2_region), p_region = max(res$p_region), R2_sex = NA, p_sex = NA, R2_subsp = NA, p_subsp = NA)
  sink()
}
write.csv(do.call(rbind, summ), "robustness_summary.csv", row.names = FALSE)
cat("\nDone. Send me robustness_dorsal.txt, robustness_lateral.txt, robustness_ventral.txt and robustness_summary.csv\n")
