# PCA and regional shape contrasts for the three views (same inputs as recompute_gmm.R).
# Output per view: pca_<view>.txt, pca_<view>.png, shape_<view>_PC1.png, shape_<view>_PC2.png,
# contrast_<view>.png. Send the txt files and the png files back.

library(geomorph)

# ---------------- SETTINGS: copy the same values as in recompute_gmm.R ----------------
views <- list(
  dorsal  = "Dorsal_full_clean.tps",
  lateral = "Latheral_full.tps",   # edit to your file names
  ventral = "Ventral_full_clean.tps"
)
covar_file <- "Bear_Dorsal_Skull_Ontogeny_Covariates_1.csv"
spec_id    <- "ID"
col_region <- "General_Region"
# pairs of regions whose landmark differences you want to see (the pairs that differed before correction)
pairs <- list(c("Altai", "Saur-Tarbagatay"), c("Northern_Tien-Shan", "Zhongaria"))
# ---------------------------------------------------------------------------------------

norm_id <- function(x) tolower(tools::file_path_sans_ext(trimws(as.character(x))))
covar <- read.csv(covar_file, stringsAsFactors = FALSE, check.names = FALSE)
covar$ID <- covar[[1]]

for (v in names(views)) {
  sink(paste0("pca_", v, ".txt"), split = TRUE)
  cat("=========== VIEW:", v, "===========\n")
  lms <- readland.tps(views[[v]], specID = spec_id, negNA = TRUE, warnmsg = FALSE)
  gpa <- gpagen(lms, print.progress = FALSE)
  ids <- dimnames(gpa$coords)[[3]]
  cv  <- covar[match(norm_id(ids), norm_id(covar$ID)), ]
  stopifnot(!any(is.na(cv$ID)))
  region <- factor(cv[[col_region]])
  n_lm <- dim(gpa$coords)[1]
  cat("N specimens:", length(ids), " landmarks:", n_lm, "\n")

  pca <- gm.prcomp(gpa$coords)
  cat("\n--- PCA: variance explained ---\n")
  print(summary(pca))

  # contribution of each landmark to PC1 and PC2 (length of its loading vector)
  cat("\n--- Landmark contribution to PC1 and PC2 (largest first; landmark numbers as in Table 1) ---\n")
  for (k in 1:2) {
    load_k <- matrix(pca$rotation[, k], ncol = 2, byrow = TRUE)
    contrib <- sqrt(rowSums(load_k^2))
    names(contrib) <- paste0("LM", seq_len(n_lm))
    cat("\nPC", k, "\n"); print(round(sort(contrib, decreasing = TRUE), 3))
  }

  # PC1 vs PC2 coloured by region
  cols <- setNames(rainbow(nlevels(region), v = 0.8), levels(region))
  png(paste0("pca_", v, ".png"), width = 1600, height = 1200, res = 200)
  plot(pca$x[, 1], pca$x[, 2], col = cols[as.character(region)], pch = 19, cex = 1.6,
       xlab = paste0("PC1 (", round(100 * pca$d[1]^2 / sum(pca$d^2), 1), "%)"),
       ylab = paste0("PC2 (", round(100 * pca$d[2]^2 / sum(pca$d^2), 1), "%)"),
       main = paste("PCA of skull shape,", v, "view"), asp = 1)
  abline(h = 0, v = 0, lty = 2, col = "grey60")
  text(pca$x[, 1], pca$x[, 2], labels = ids, pos = 3, cex = 0.5, col = "grey30")
  legend("topright", legend = levels(region), col = cols, pch = 19, cex = 0.7)
  dev.off()

  # shape at the two ends of PC1 and PC2 relative to the mean shape
  mn <- mshape(gpa$coords)
  for (k in 1:2) {
    ends <- tryCatch(pca$shapes[[paste0("shapes.comp", k)]], error = function(e) NULL)
    if (!is.null(ends)) {
      png(paste0("shape_", v, "_PC", k, ".png"), width = 2000, height = 1000, res = 200)
      par(mfrow = c(1, 2))
      plotRefToTarget(mn, ends$min, method = "vector", mag = 1); title(paste("PC", k, "negative end"))
      plotRefToTarget(mn, ends$max, method = "vector", mag = 1); title(paste("PC", k, "positive end"))
      dev.off()
    }
  }

  # landmark differences between the region pairs
  cat("\n--- Landmark displacement between regional mean shapes ---\n")
  for (p in pairs) {
    if (all(p %in% levels(region))) {
      a <- mshape(gpa$coords[, , region == p[1]])
      b <- mshape(gpa$coords[, , region == p[2]])
      d <- sqrt(rowSums((a - b)^2)); names(d) <- paste0("LM", seq_len(n_lm))
      cat("\n", p[1], "vs", p[2], "\n"); print(round(sort(d, decreasing = TRUE), 4))
      png(paste0("contrast_", v, "_", gsub("[^A-Za-z]", "", p[1]), "_", gsub("[^A-Za-z]", "", p[2]), ".png"),
          width = 1200, height = 1000, res = 200)
      plotRefToTarget(a, b, method = "vector", mag = 2)
      title(paste(p[1], "to", p[2], "(vectors x2)"))
      dev.off()
    }
  }
  sink()
}
cat("Done. Send the pca_*.txt files and the png files.\n")
