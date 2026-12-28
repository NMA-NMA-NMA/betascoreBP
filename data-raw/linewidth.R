# Creates data/linewidth.rda from Tables II and III of Phadke, Kackar, Speeney and Grieco (1983),
# The Bell System Technical Journal, 62, 1273-1309: line-width control feature, etched (post-etch
# line width), in micrometres. Each line is a wafer, with the chips at the positions top, center,
# bottom, left and right. One wafer of run 5 broke and runs 15 and 18 had a single wafer.

wafers <- rbind(
  c( 1, 1, 2.95, 2.74, 2.85, 2.76, 2.70), c( 1, 2, 3.03, 2.95, 2.75, 2.82, 2.85),
  c( 2, 1, 3.05, 3.18, 3.20, 3.16, 3.06), c( 2, 2, 3.25, 3.15, 3.09, 3.11, 3.16),
  c( 3, 1, 3.69, 3.57, 3.78, 3.55, 3.40), c( 3, 2, 3.92, 3.62, 3.71, 3.71, 3.53),
  c( 4, 1, 2.68, 2.62, 2.90, 2.45, 2.70), c( 4, 2, 2.29, 2.31, 2.77, 2.46, 2.49),
                                          c( 5, 2, 1.75, 1.15, 2.07, 2.12, 1.53),
  c( 6, 1, 3.42, 2.98, 3.22, 3.13, 3.17), c( 6, 2, 3.34, 3.21, 3.23, 3.25, 3.28),
  c( 7, 1, 2.62, 2.49, 2.53, 2.41, 2.51), c( 7, 2, 2.76, 2.94, 2.68, 2.62, 2.51),
  c( 8, 1, 4.13, 4.38, 4.41, 4.03, 4.03), c( 8, 2, 4.00, 4.02, 4.18, 3.92, 3.91),
  c( 9, 1, 3.94, 3.82, 3.84, 3.57, 3.71), c( 9, 2, 3.44, 3.30, 3.41, 3.28, 3.20),
  c(10, 1, 3.17, 2.85, 2.84, 3.06, 2.94), c(10, 2, 3.70, 3.34, 3.45, 3.41, 3.29),
  c(11, 1, 4.01, 3.91, 3.92, 3.80, 3.90), c(11, 2, 3.67, 3.31, 2.86, 3.41, 3.23),
  c(12, 1, 4.04, 3.80, 4.08, 3.81, 3.94), c(12, 2, 4.51, 4.37, 4.45, 4.24, 4.48),
  c(13, 1, 3.40, 3.12, 3.11, 3.25, 3.06), c(13, 2, 3.22, 3.03, 2.89, 2.92, 2.98),
  c(14, 1, 3.18, 3.03, 3.40, 3.17, 3.32), c(14, 2, 3.18, 2.83, 3.17, 3.07, 3.02),
  c(15, 1, 2.86, 2.46, 2.30, 2.60, 2.55),
  c(16, 1, 2.85, 2.14, 1.22, 2.80, 3.03), c(16, 2, 3.40, 2.97, 2.96, 2.87, 2.88),
  c(17, 1, 4.06, 3.87, 3.90, 3.94, 3.87), c(17, 2, 4.02, 3.49, 3.51, 3.69, 3.47),
  c(18, 1, 4.49, 4.28, 4.34, 4.39, 4.25))

# orthogonal array L18 of Table II; the columns are the factors A, BD, C, E, F, G, H and I
L18 <- matrix(c(1, 1, 1, 1, 1, 1, 1, 1,   1, 1, 2, 2, 2, 2, 2, 2,   1, 1, 3, 3, 3, 3, 3, 3,
                1, 2, 1, 1, 2, 2, 3, 3,   1, 2, 2, 2, 3, 3, 1, 1,   1, 2, 3, 3, 1, 1, 2, 2,
                1, 3, 1, 2, 1, 3, 2, 3,   1, 3, 2, 3, 2, 1, 3, 1,   1, 3, 3, 1, 3, 2, 1, 2,
                2, 1, 1, 3, 3, 2, 2, 1,   2, 1, 2, 1, 1, 3, 3, 2,   2, 1, 3, 2, 2, 1, 1, 3,
                2, 2, 1, 2, 3, 1, 3, 2,   2, 2, 2, 3, 1, 2, 1, 3,   2, 2, 3, 1, 2, 3, 2, 1,
                2, 3, 1, 3, 2, 3, 1, 2,   2, 3, 2, 1, 3, 1, 2, 3,   2, 3, 3, 2, 1, 2, 3, 1),
              ncol = 8, byrow = TRUE, dimnames = list(NULL, c("A", "BD", "C", "E", "F", "G", "H", "I")))
# every pair of columns of the array is balanced
for (i in 1:7) for (j in (i + 1):8) stopifnot(length(unique(c(table(L18[, i], L18[, j])))) == 1)

positions <- c("top", "center", "bottom", "left", "right")
linewidth <- data.frame(width = as.vector(t(wafers[, 3:7])),
                        run = factor(rep(wafers[, 1], each = 5), levels = 1:18),
                        wafer = as.integer(rep(wafers[, 2], each = 5)),
                        position = factor(rep(positions, nrow(wafers)), levels = positions))
linewidth <- cbind(linewidth, apply(L18[as.integer(linewidth$run), ], 2, as.integer))
rownames(linewidth) <- NULL

# checks with the variances given by Boos and Brownie (1989, Section 5)
v <- tapply(linewidth$width, linewidth$run, var)
stopifnot(nrow(linewidth) == 165,
          all(round(v[-8], 3) == c(.012, .004, .021, .040, .161, .014, .024, .069, .080, .145, .075, .025, .026, .042,
                                   .371, .050, .009)),
          round(var(linewidth$width[linewidth$run == 16 & linewidth$width != 1.22]), 3) == 0.108)

save(linewidth, file = "data/linewidth.rda", version = 2, compress = "xz")
