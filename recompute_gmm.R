# Recompute all GMM results for the three views from the original tps files.
# Run in RStudio: open this file, Session > Set Working Directory > To Source File Location,
# then Source (or run line by line). Output: results_dorsal.txt, results_lateral.txt, results_ventral.txt

library(geomorph)
set.seed(1)
# ---------------- SETTINGS: EDIT THESE ----------------
views <- list(
  dorsal  = "Dorsal_full_clean.tps",    # tps file with 12 landmarks
  lateral = "Latheral_full.tps",   # tps file with 19 landmarks
  ventral = "Ventral_full_clean.tps"    # tps file with 22 landmarks
)
covar_file <- "Bear_Dorsal_Skull_Ontogeny_Covariates_1.csv"  # the same covariate table loaded into gmShiny:
                                # first column = specimen name, then Subspecies, Sex, General_Region
spec_id    <- "ID"         # how specimens are named in the tps ("ID" = IMAGE= lines, "ID" = ID= lines)
n_perm     <- 9999
n_perm_disp <- 9999
small_region <- "Siberia"       # n = 1: kept in the main models, excluded from pairwise tests and disparity
# ------------------------------------------------------

# names are compared after trimming spaces, dropping a file extension and ignoring case
norm_id <- function(x) tolower(tools::file_path_sans_ext(trimws(as.character(x))))

# ---- COLUMN NAMES in your covariate CSV: edit if they differ (the script prints all column names) ----
col_subspecies <- "Subspecies"
col_sex        <- "Sex"
col_region     <- "General_Region"
col_age        <- "Age"          # optional; set to NA if the table has no age column
# -------------------------------------------------------------------------------------------------------

covar_raw <- read.csv(covar_file, stringsAsFactors = FALSE, check.names = FALSE)
cat("Columns in the covariate table:\n"); print(colnames(covar_raw))
need <- c(col_subspecies, col_sex, col_region)
if (!all(need %in% colnames(covar_raw))) {
  stop("These columns are not in the covariate table: ", paste(setdiff(need, colnames(covar_raw)), collapse = ", "),
       ". Edit col_subspecies / col_sex / col_region at the top of the script to match the names printed above.")
}
covar <- data.frame(ID = covar_raw[[1]],            # first column = specimen name
                    Subspecies = covar_raw[[col_subspecies]],
                    Sex = covar_raw[[col_sex]],
                    General_Region = covar_raw[[col_region]],
                    stringsAsFactors = FALSE)
if (!is.na(col_age) && col_age %in% colnames(covar_raw)) covar$Age <- covar_raw[[col_age]]

for (v in names(views)) {
  sink(paste0("results_", v, ".txt"), split = TRUE)
  cat("=========== VIEW:", v, "===========\n")

  lms <- readland.tps(views[[v]], specID = spec_id, negNA = TRUE, warnmsg = FALSE)
  gpa <- gpagen(lms, print.progress = FALSE)
  ids <- dimnames(gpa$coords)[[3]]
  cv  <- covar[match(norm_id(ids), norm_id(covar$ID)), ]
  if (any(is.na(cv$ID))) {
    cat("\nSpecimens in", views[[v]], "NOT found in the covariate table:\n")
    print(ids[is.na(cv$ID)])
    cat("\nFirst names in the covariate table:\n"); print(head(covar$ID, 10))
    stop("Specimen names do not match between the tps file and the covariate table (see lists above).")
  }
  cat("N specimens:", length(ids), "\n")
  print(table(cv$Subspecies)); print(table(cv$Sex)); print(table(cv$General_Region))

  gdf <- geomorph.data.frame(
    shape = gpa$coords,
    logCS = log(gpa$Csize),
    subspecies = factor(cv$Subspecies),
    sex = factor(cv$Sex),
    region = factor(cv$General_Region)
  )

  # --- outlier check only (nothing is removed) ---
  cat("\n--- Outlier check (Tukey upper fence on distance from mean shape) ---\n")
  d <- apply(two.d.array(gpa$coords), 1, function(x) sqrt(sum((x - as.vector(t(mshape(gpa$coords))))^2)))
  names(d) <- ids
  ul <- quantile(d, 0.75) + 1.5 * IQR(d)
  cat("Upper fence:", ul, "\nFlagged:", names(d)[d >= ul], "\n")

  # --- size (log centroid size): separate one-way ANOVAs ---
  cat("\n--- ANOVA on log centroid size ---\n")
  for (f in c("subspecies", "sex", "region")) {
    cat("\n", f, "\n"); print(summary(aov(gdf$logCS ~ gdf[[f]])))
  }
  if ("Age" %in% colnames(covar)) {
    cat("\nage classes in this sample:\n"); print(table(cv$Age))
    if (nlevels(factor(cv$Age)) >= 2) {
      print(summary(aov(gdf$logCS ~ factor(cv$Age))))
    } else {
      cat("Only one age class present: age ANOVA skipped.\n")
    }
  }

  # --- shape models, Type I SS ---
  cat("\n--- Shape ~ subspecies + sex + region (Type I, no size) ---\n")
  m1 <- procD.lm(shape ~ subspecies + sex + region, data = gdf, iter = 999, SS.type = "I", print.progress = FALSE)
  print(summary(m1))

  cat("\n--- Shape ~ logCS + subspecies + sex + region (size first) ---\n")
  m2 <- procD.lm(shape ~ logCS + subspecies + sex + region, data = gdf, iter = n_perm, SS.type = "I", print.progress = FALSE)
  print(summary(m2))

  cat("\n--- Sex pairwise (model 1) ---\n")
  print(summary(pairwise(m1, groups = gdf$sex)))

  # --- pairwise regions and disparity without the n = 1 region ---
  keep <- cv$General_Region != small_region
  gsub <- geomorph.data.frame(
    shape = gpa$coords[, , keep], logCS = gdf$logCS[keep],
    subspecies = droplevels(gdf$subspecies[keep]), sex = droplevels(gdf$sex[keep]),
    region = droplevels(gdf$region[keep])
  )
  ms <- procD.lm(shape ~ subspecies + sex + region, data = gsub, iter = n_perm, SS.type = "I", print.progress = FALSE)
  cat("\n--- Model without", small_region, "(N =", sum(keep), ") ---\n"); print(summary(ms))

  pw <- summary(pairwise(ms, groups = gsub$region))
  tab <- pw$summary.table
  tab <- cbind(tab, Bonferroni_p = p.adjust(tab[, ncol(tab)], method = "bonferroni"))
  cat("\n--- Pairwise regions (Procrustes distance; last two columns: raw and Bonferroni p) ---\n")
  print(tab)

  cat("\n--- Morphological disparity by region ---\n")
  print(summary(morphol.disparity(ms, groups = gsub$region, iter = n_perm_disp, print.progress = FALSE)))

  sink()
}
cat("Done. Send me results_dorsal.txt, results_lateral.txt and results_ventral.txt\n")
