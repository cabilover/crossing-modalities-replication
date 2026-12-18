###############################################################################
#  04_figures.R
#
#  Draws the two main-text result figures from the analysis data, so that the
#  figures are reproducible from the same source as the reported numbers.
#
#    input   data/analysis_144.csv, data/participants_48.csv
#    output  figures/Figure_2.png   calling x feedback interaction on predicted
#                                   task completion time
#            figures/Figure_3.png   stated preference vs individually optimal
#                                   feedback modality
#
#  Each figure is written twice: PNG at 600 dpi and PDF (vector), greyscale,
#  sized for a single journal column.
###############################################################################

suppressPackageStartupMessages({library(lme4); library(emmeans)})
dir.create("figures", showWarnings = FALSE)

CALL <- c("LED", "Sound", "Vibration"); FEED <- c("Voice", "Button", "Gesture")
d <- read.csv("data/analysis_144.csv", stringsAsFactors = FALSE)
d$participant <- factor(d$participant); d$scenario <- factor(d$scenario)
d$calling  <- factor(d$calling,  levels = CALL)
d$feedback <- factor(d$feedback, levels = FEED)
p <- read.csv("data/participants_48.csv", stringsAsFactors = FALSE)
p <- p[order(p$participant), ]

# ---------------------------------------------------------------- Figure 2 --
m <- lmer(tct ~ calling * feedback + (1|participant) + (1|scenario), d, REML = TRUE)
e <- as.data.frame(summary(emmeans(m, ~ calling * feedback, lmer.df = "asymptotic")))
names(e)[names(e) == "asymp.LCL"] <- "lo"; names(e)[names(e) == "asymp.UCL"] <- "hi"
write.csv(e, "results/cell_means.csv", row.names = FALSE)

draw2 <- function() {
par(mar = c(4.2, 4.6, 0.8, 0.8), family = "sans", las = 1, cex = 1.0)
xs <- 1:3; off <- c(-0.055, 0, 0.055)
grey <- c("grey15", "grey45", "grey72"); lty <- c(1, 2, 3); pch <- c(19, 15, 17)
plot(NA, xlim = c(0.75, 3.25), ylim = range(c(e$lo, e$hi)) + c(-2, 2),
     xaxt = "n", xlab = "", ylab = "", bty = "n")
axis(1, at = xs, labels = FEED); box(bty = "l")
mtext("Invocation modality", side = 1, line = 2.6, cex = 1.0)
mtext("Predicted planning-phase completion time (s)", side = 2, line = 3.3, las = 0, cex = 1.0)
for (i in seq_along(CALL)) {
  z <- e[e$calling == CALL[i], ]; z <- z[match(FEED, z$feedback), ]
  x <- xs + off[i]
  arrows(x, z$lo, x, z$hi, angle = 90, code = 3, length = 0.035,
         col = grey[i], lwd = 1.3)
  lines(x, z$emmean, col = grey[i], lty = lty[i], lwd = 1.9)
  points(x, z$emmean, col = grey[i], pch = pch[i], cex = 1.25)
}
legend("bottomleft", legend = CALL, title = "Calling method", bty = "n",
       col = grey, lty = lty, pch = pch, lwd = 1.9, pt.cex = 1.25, seg.len = 2.4)
}

# ---------------------------------------------------------------- Figure 3 --


pref <- setNames(p$feedback_rank1, p$participant)
W <- tapply(d$tct, list(d$participant, d$feedback), mean)[p$participant, FEED]
opt <- FEED[max.col(-W, ties.method = "first")]   # ties -> earlier level
tb <- rbind(preference = 100 * table(factor(pref, FEED)) / 48,
            optimal    = 100 * table(factor(opt,  FEED)) / 48)
write.csv(tb, "results/dissociation.csv")

# Panel (b): each participant's three times ordered by their own preference rank.
ord <- p[, paste0("feedback_rank", 1:3)]
d$pref_rank <- mapply(function(s, f) match(f, unlist(ord[p$participant == s, ])),
                      as.character(d$participant), as.character(d$feedback))
M <- t(sapply(p$participant, function(s) {
        z <- d[d$participant == s, ]; z$tct[order(z$pref_rank)] }))

draw3 <- function() {
  par(mfrow = c(1, 2), mar = c(4.0, 4.3, 1.6, 0.6), family = "sans", las = 1, cex = 0.92)

  b <- barplot(tb, beside = TRUE, col = c("grey25", "grey78"), border = "grey20",
               ylim = c(0, 74), axes = FALSE, names.arg = FEED, space = c(0.15, 0.9))
  axis(2, at = seq(0, 70, 10)); box(bty = "l")
  mtext("", 1, line = 2.5, cex = 0.92)
  mtext("Participants (%)", 2, line = 3.0, las = 0, cex = 0.92)
  text(as.vector(b), as.vector(tb) + 2.6, sprintf("%.1f%%", as.vector(tb)), cex = 0.72)
  legend("topright", legend = c("Ranked first", "Shortest observed time"),
         fill = c("grey25", "grey78"), border = "grey20", bty = "n", cex = 0.72)
  mtext("(a)", 3, line = 0.3, adj = 0, font = 2, cex = 0.95)

  plot(NA, xlim = c(0.85, 3.15), ylim = range(M) + c(-4, 4),
       xaxt = "n", xlab = "", ylab = "", bty = "n")
  axis(1, at = 1:3, labels = c("1st\n(preferred)", "2nd", "3rd")); box(bty = "l")
  mtext("Participant's own preference rank", 1, line = 2.9, cex = 0.92)
  mtext("Planning-phase completion time (s)", 2, line = 3.0, las = 0, cex = 0.92)
  for (i in seq_len(nrow(M))) lines(1:3, M[i, ], col = rgb(0, 0, 0, 0.16), lwd = 0.9)
  mu <- colMeans(M); se <- apply(M, 2, sd) / sqrt(nrow(M))
  arrows(1:3, mu - 1.96 * se, 1:3, mu + 1.96 * se, angle = 90, code = 3,
         length = 0.045, lwd = 2, col = "grey15")
  lines(1:3, mu, lwd = 2.6, col = "grey15")
  points(1:3, mu, pch = 19, cex = 1.3, col = "grey15")
  text(1:3, mu + 11, sprintf("%.1f", mu), cex = 0.78, font = 2)
  mtext("(b)", 3, line = 0.3, adj = 0, font = 2, cex = 0.95)
}

# Write each figure as a 600 dpi PNG and as a vector PDF.
emit <- function(name, fn, w = 6.2, h = 4.4) {
  png(sprintf("figures/%s.png", name), width = w, height = h, units = "in", res = 600)
  fn(); invisible(dev.off())
  pdf(sprintf("figures/%s.pdf", name), width = w, height = h)
  fn(); invisible(dev.off())
}
emit("Figure_2", draw2)
emit("Figure_3", draw3, 6.9, 3.5)

cat("wrote figures/Figure_2.{png,pdf} and figures/Figure_3.{png,pdf}\n")
e$emmean <- round(e$emmean, 1); e$lo <- round(e$lo, 1); e$hi <- round(e$hi, 1)
print(e[, c("calling", "feedback", "emmean", "lo", "hi")], row.names = FALSE)
print(round(tb, 1))
