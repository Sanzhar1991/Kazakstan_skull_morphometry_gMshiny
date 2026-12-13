# Digitising-error (repeatability) analysis from replicate landmarking of the SAME photographs.
# Run in RStudio: Session > Set Working Directory > To Source File Location, then Source.
# Needs, for each view you replicate, two tps files with the SAME specimen names:
#   original: dorsal.tps  (the file you already use)
#   replicate: dorsal_rep.tps (landmarks placed a second time on 8-10 specimens; same specimen names, same landmark order)
# Output: repeatability_<view>.txt

library(geomorph)

views <- list(
  dorsal  = c(orig = "dorsal.tps",  rep = "dorsal_rep.tps"),
  lateral = c(orig = "lateral.tps", rep = "lateral_rep.tps"),
  ventral = c(orig = "ventral.tps", rep = "ventral_rep.tps")
)
spec_id <- "imageID"      # same setting as in recompute_gmm.R
n_perm  <- 1000
norm_id <- function(x) tolower(tools::file_path_sans_ext(trimws(as.character(x))))

for (v in names(views)) {
  f <- views[[v]]
  if (!all(file.exists(f))) { cat("Skipping", v, "- file(s) not found\n"); next }
  sink(paste0("repeatability_", v, ".txt"), split = TRUE)
  cat("=========== VIEW:", v, "===========\n")
  A <- readland.tps(f["orig"], specID = spec_id, negNA = TRUE, warnmsg = FALSE)
  B <- readland.tps(f["rep"],  specID = spec_id, negNA = TRUE, warnmsg = FALSE)
  ida <- norm_id(dimnames(A)[[3]]); idb <- norm_id(dimnames(B)[[3]])
  common <- intersect(ida, idb)
  if (length(common) < 5) stop("Fewer than 5 specimens in common between original and replicate files.")
  if (dim(A)[1] != dim(B)[1]) stop("Different number of landmarks in the two files.")
  A <- A[, , match(common, ida), drop = FALSE]
  B <- B[, , match(common, idb), drop = FALSE]
  n <- length(common)
  cat("Specimens replicated:", n, "\n")

  # joint Procrustes superimposition of both rounds (this is how digitising error is normally assessed)
  both <- abind::abind(A, B, along = 3)
  gpa  <- gpagen(both, print.progress = FALSE)
  id   <- factor(rep(common, 2))
  round <- factor(rep(c("first", "second"), each = n))
  gdf <- geomorph.data.frame(coords = gpa$coords, id = id, csize = log(gpa$Csize), round = round)

  # 1. Procrustes ANOVA: among specimens vs. between replicates (error)
  fit <- procD.lm(coords ~ id, data = gdf, iter = n_perm, print.progress = FALSE)
  tab <- fit$aov.table
  print(tab)
  ms_id  <- tab["id", "MS"]; ms_err <- tab["Residuals", "MS"]
  s2_among <- (ms_id - ms_err) / 2
  rep_shape <- s2_among / (s2_among + ms_err)
  cat("\nRepeatability of SHAPE (Procrustes ANOVA, two replicates): ", round(rep_shape, 3), "\n")
  cat("Digitising error as % of total shape variance: ", round(100 * tab["Residuals", "SS"] / tab["Total", "SS"], 1), "%\n")

  # 2. Repeatability of log centroid size (ICC from one-way ANOVA)
  a <- anova(lm(csize ~ id, data = gdf))
  s2a <- (a["id", "Mean Sq"] - a["Residuals", "Mean Sq"]) / 2
  cat("Repeatability of log centroid size: ", round(s2a / (s2a + a["Residuals", "Mean Sq"]), 4), "\n")

  # 3. Is there a systematic difference between rounds?
  fit2 <- procD.lm(coords ~ id + round, data = gdf, iter = n_perm, print.progress = FALSE)
  cat("\nSystematic difference between rounds (shape ~ id + round):\n"); print(fit2$aov.table)

  # 4. Landmark-wise error: mean distance between the two placements (Procrustes units)
  co <- gpa$coords
  d <- sapply(seq_len(dim(co)[1]), function(l)
    mean(sqrt((co[l, 1, 1:n] - co[l, 1, (n + 1):(2 * n)])^2 + (co[l, 2, 1:n] - co[l, 2, (n + 1):(2 * n)])^2)))
  names(d) <- paste0("LM", seq_along(d))
  cat("\nMean displacement between replicates per landmark (Procrustes units; larger = less reliable):\n")
  print(round(d, 4))
  cat("\nLandmarks with the largest error: ", paste(names(sort(d, decreasing = TRUE))[1:3], collapse = ", "), "\n")
  sink()
}
cat("\nDone. Send me the repeatability_*.txt files.\n")
