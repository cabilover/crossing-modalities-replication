## 05_review_analyses.R -- model diagnostics and sensitivity analyses
## Run after 02_analysis.R. Writes results/review_output.txt and figures/Figure_S3.*
suppressMessages({library(lme4); library(emmeans); library(car)})
sink("results/review_output.txt", split = TRUE)
hdr <- function(s) cat(sprintf("\n%s\n%s\n", strrep("=", 74), s))

CALL <- c("LED","Sound","Vibration"); FEED <- c("Voice","Button","Gesture")
d <- read.csv("data/analysis_144.csv", fileEncoding = "UTF-8-BOM")
x <- read.csv("data/review_extra_144.csv", fileEncoding = "UTF-8-BOM")
d <- merge(d, x, by = c("participant","scenario"))
d$calling <- factor(d$calling, CALL); d$feedback <- factor(d$feedback, FEED)
d$participant <- factor(d$participant); d$scenario <- factor(d$scenario)
d$mc <- factor(ifelse(paste(d$calling, d$feedback) %in%
        c("LED Button","LED Gesture","Vibration Button","Vibration Gesture","Sound Voice"),
        "compatible","incompatible"), c("incompatible","compatible"))
f <- function(y, dat = d) as.formula(paste(y, "~ calling * feedback + (1|participant) + (1|scenario)"))
## nested-model likelihood-ratio tests, exactly as in 02_analysis.R
lrt <- function(y, dat = d) {
  rhs <- function(s) as.formula(paste(y, "~", s, "+ (1|participant) + (1|scenario)"))
  ml <- lapply(list(full = "calling * feedback", main = "calling + feedback",
                    noC = "feedback", noF = "calling"),
               function(s) lmer(rhs(s), dat, REML = FALSE))
  a1 <- anova(ml$main, ml$full); a2 <- anova(ml$noC, ml$main); a3 <- anova(ml$noF, ml$main)
  cat(sprintf("  %-22s interaction chi2(4)=%6.2f p=%.4f | calling chi2(2)=%6.2f p=%.4f | feedback chi2(2)=%6.2f p=%.4f\n",
      y, a1$Chisq[2], a1$`Pr(>Chisq)`[2], a2$Chisq[2], a2$`Pr(>Chisq)`[2], a3$Chisq[2], a3$`Pr(>Chisq)`[2]))
  invisible(ml$full)
}

## ---- (A) model diagnostics and log-transform sensitivity -------------------
hdr("A. Model diagnostics and distributional sensitivity")
m_t <- lmer(f("tct"), d, REML = TRUE); m_d <- lmer(f("dlat"), d, REML = TRUE)
for (nm in c("tct","dlat")) {
  m <- if (nm == "tct") m_t else m_d
  r <- resid(m, type = "pearson"); re <- ranef(m)
  cat(sprintf("\n  %s: residual skewness %+.2f, kurtosis %.2f; Shapiro-Wilk on residuals W=%.3f p=%.3g\n",
      nm, mean(scale(r)^3), mean(scale(r)^4), shapiro.test(r)$statistic, shapiro.test(r)$p.value))
  for (g in names(re)) cat(sprintf("    random intercepts (%s): Shapiro-Wilk W=%.3f p=%.3f\n",
      g, shapiro.test(re[[g]][,1])$statistic, shapiro.test(re[[g]][,1])$p.value))
  cat(sprintf("    raw outcome skewness %+.2f\n", mean(scale(d[[nm]])^3)))
}
cat("\n  Untransformed (as reported in the main text):\n"); lrt("tct"); lrt("dlat")
d$log_tct <- log(d$tct); d$log_dlat <- log(d$dlat)
cat("\n  Log-transformed sensitivity analysis:\n"); lrt("log_tct"); lrt("log_dlat")
m_lt <- lmer(f("log_tct"), d, REML = TRUE)
e <- emmeans(m_lt, ~ calling * feedback, lmer.df = "asymptotic")
cc <- contrast(e, list(`compatible - incompatible` =
  ifelse(paste(rep(CALL,3), rep(FEED, each=3)) %in%
   c("LED Button","LED Gesture","Vibration Button","Vibration Gesture","Sound Voice"), 1/5, -1/4)))
s <- summary(cc, infer = TRUE)
cat(sprintf("\n  log-scale compatibility contrast: %.4f [%.4f, %.4f], p=%.4f  => ratio %.4f (%.2f%%)\n",
    s$estimate, s$asymp.LCL, s$asymp.UCL, s$p.value, exp(s$estimate), 100*(exp(s$estimate)-1)))

## ---- (B) confidence interval for the compatibility contrast + cell table ---
hdr("B. Effect size in seconds with confidence intervals")
m_mc <- lmer(tct ~ calling + feedback + mc + (1|participant) + (1|scenario), d, REML = TRUE)
s <- summary(pairs(emmeans(m_mc, ~ mc, lmer.df = "asymptotic")), infer = TRUE)
cat(sprintf("  incompatible - compatible = %+.2f s, 95%% CI [%+.2f, %+.2f], z=%.2f, p=%.4f\n",
    s$estimate, s$asymp.LCL, s$asymp.UCL, s$z.ratio, s$p.value))
e9 <- emmeans(m_t, ~ calling * feedback, lmer.df = "asymptotic")
w <- ifelse(paste(rep(CALL,3), rep(FEED, each=3)) %in%
   c("LED Button","LED Gesture","Vibration Button","Vibration Gesture","Sound Voice"), 1/5, -1/4)
for (lab in c("all nine cells","LED and Sound only")) {
  ww <- w
  if (lab == "LED and Sound only") { ww <- ifelse(rep(CALL,3) == "Vibration", 0, w)
    ww[ww > 0] <- 1/sum(ww > 0); ww[ww < 0] <- -1/sum(ww < 0) }
  s <- summary(contrast(e9, list(c = ww)), infer = TRUE)
  cat(sprintf("  compatibility contrast (%s): %+.2f s, 95%% CI [%+.2f, %+.2f], p=%.4g\n",
      lab, s$estimate, s$asymp.LCL, s$asymp.UCL, s$p.value))
}
s <- summary(pairs(emmeans(m_t, ~ feedback, lmer.df = "asymptotic"), adjust = "holm"), infer = TRUE)
cat("\n  feedback pairwise (Holm), seconds with 95% CI:\n")
for (i in seq_len(nrow(s))) cat(sprintf("    %-18s %+.2f [%+.2f, %+.2f] p=%.4f\n",
    as.character(s$contrast[i]), s$estimate[i], s$asymp.LCL[i], s$asymp.UCL[i], s$p.value[i]))

cat("\n  Per-cell observed and model-estimated planning-phase completion time:\n")
ee <- as.data.frame(summary(e9, infer = TRUE))
cat(sprintf("  %-10s %-8s %3s %7s %6s %7s %13s %8s %16s\n",
    "Calling","Feedback","n","M","SD","Mdn","IQR","Est. M","95% CI"))
for (cl in CALL) for (fb in FEED) {
  v <- d$tct[d$calling == cl & d$feedback == fb]
  r <- ee[ee$calling == cl & ee$feedback == fb, ]
  q <- quantile(v, c(.25,.75))
  cat(sprintf("  %-10s %-8s %3d %7.1f %6.1f %7.1f  [%5.1f,%5.1f] %8.1f  [%5.1f, %5.1f]\n",
      cl, fb, length(v), mean(v), sd(v), median(v), q[1], q[2], r$emmean, r$asymp.LCL, r$asymp.UCL))
}

## ---- (C) scenario x condition cross-tabulation ----------------------------
hdr("C. Scenario x condition cross-tabulation")
cat("\n  scenario x calling\n"); print(table(d$scenario, d$calling))
cat(sprintf("  cells with zero observations: %d of %d\n",
    sum(table(d$scenario, d$calling) == 0), length(table(d$scenario, d$calling))))
cat("\n  scenario x feedback\n"); print(table(d$scenario, d$feedback))
cat(sprintf("  cells with zero observations: %d of %d\n",
    sum(table(d$scenario, d$feedback) == 0), length(table(d$scenario, d$feedback))))
cat("\n  calling x feedback\n"); print(table(d$calling, d$feedback))
ct <- table(d$scenario, d$calling)
cat(sprintf("\n  Cramer's V (scenario, calling)  = %.3f\n",
    sqrt(chisq.test(ct, simulate.p.value = TRUE)$statistic / (sum(ct) * (min(dim(ct)) - 1)))))
ct <- table(d$scenario, d$feedback)
cat(sprintf("  Cramer's V (scenario, feedback) = %.3f\n",
    sqrt(chisq.test(ct, simulate.p.value = TRUE)$statistic / (sum(ct) * (min(dim(ct)) - 1)))))

## ---- (D) sensitivity to the scripted error episode ------------------------
hdr("D. Sensitivity to the scripted error-and-recovery episode")
cat(sprintf("  blocks with a logged recovery turn: %d of %d (%.1f%%)\n",
    sum(d$n_retry > 0), nrow(d), 100*mean(d$n_retry > 0)))
cat("\n  recovery turn logged, by condition:\n")
print(addmargins(table(d$calling, d$n_retry > 0)))
print(addmargins(table(d$feedback, d$n_retry > 0)))
cat(sprintf("\n  chi-square, calling  x recovery logged: p = %.3f\n",
    chisq.test(table(d$calling, d$n_retry > 0))$p.value))
cat(sprintf("  chi-square, feedback x recovery logged: p = %.3f\n",
    chisq.test(table(d$feedback, d$n_retry > 0))$p.value))
cat(sprintf("  user-side duration of the recovery turn: M = %.2f s, SD = %.2f, max = %.0f\n",
    mean(d$retry_user_s), sd(d$retry_user_s), max(d$retry_user_s)))
d$tct_13   <- d$p1 + d$p3
d$tct_less <- d$tct - d$retry_user_s
cat("\n  Full measure (Phases 1-3, as reported):\n"); lrt("tct")
cat("\n  Phase 2 removed entirely (Phases 1 and 3 only; the error episode is in Phase 2):\n"); lrt("tct_13")
cat("\n  Recovery turn's user-side interval subtracted:\n"); lrt("tct_less")
m13 <- lmer(tct_13 ~ calling + feedback + mc + (1|participant) + (1|scenario), d, REML = TRUE)
s <- summary(pairs(emmeans(m13, ~ mc, lmer.df = "asymptotic")), infer = TRUE)
cat(sprintf("\n  Phases 1+3: incompatible - compatible = %+.2f s, 95%% CI [%+.2f, %+.2f], p=%.4f (mean %.1f s)\n",
    s$estimate, s$asymp.LCL, s$asymp.UCL, s$p.value, mean(d$tct_13)))
m_ls <- lmer(tct_less ~ calling + feedback + mc + (1|participant) + (1|scenario), d, REML = TRUE)
s <- summary(pairs(emmeans(m_ls, ~ mc, lmer.df = "asymptotic")), infer = TRUE)
cat(sprintf("  Recovery removed: incompatible - compatible = %+.2f s, 95%% CI [%+.2f, %+.2f], p=%.4f\n",
    s$estimate, s$asymp.LCL, s$asymp.UCL, s$p.value))

## ---- (D2) where in the flow the interaction sits --------------------------
hdr("D2. Phase-level location of the interaction")
cat("  The recovery episode is logged in 7 of the 9 scenarios (all blocks of s01, s03,\n")
cat("  s04, s06-s09) and in none of s02 or s05. It is therefore a property of the\n")
cat("  scenario, not of the participant or the condition.\n\n")
print(with(d, table(scenario, `recovery logged` = n_retry > 0)))
mcfit <- function(y, dat, lab, re = "(1|participant) + (1|scenario)") {
  m <- lmer(as.formula(paste(y, "~ calling + feedback + mc +", re)), dat, REML = TRUE)
  s <- summary(pairs(emmeans(m, ~ mc, lmer.df = "asymptotic")), infer = TRUE)
  cat(sprintf("  %-48s n=%3d  M=%6.1f s  MC %+.2f s [%+.2f, %+.2f] p=%.4f\n",
      lab, nrow(dat), mean(dat[[y]]), s$estimate, s$asymp.LCL, s$asymp.UCL, s$p.value))
}
cat("\n  Interaction by phase:\n")
for (z in list(c("p1","Phase 1 (setup; 4 invocations per block)"),
               c("p2","Phase 2 (destination; 4 invocations + recovery)"),
               c("p3","Phase 3 (itinerary; 1 invocation per block)"))) { lrt(z[1]); mcfit(z[1], d, z[2]) }
cat("\n  Logged user turns per block: Phase 1 = 4.00, Phase 2 = 4.78, Phase 3 = 1.01.\n")
cat("  Phase 3 contains a single invocation and so cannot express an interaction.\n")
cat("\n  Scenarios with vs without the recovery episode (scenario random intercept only,\n")
cat("  because the 32 blocks without it come from 32 different participants):\n")
mcfit("p2", d[d$n_retry > 0, ],  "Phase 2, seven scenarios WITH the episode",   "(1|scenario)")
mcfit("p2", d[d$n_retry == 0, ], "Phase 2, two scenarios WITHOUT the episode",  "(1|scenario)")

## ---- (E) magnitudes relative to the interval -------------
hdr("E. Magnitude of the differences relative to the interval")
gm <- mean(d$tct)
mu <- setNames(as.vector(model.matrix(~ calling * feedback,
        expand.grid(calling = factor(CALL, CALL), feedback = factor(FEED, FEED))) %*% fixef(m_t)),
        paste(rep(CALL,3), rep(FEED, each = 3)))
asg <- setNames(as.character(d$calling), paste(d$participant, d$feedback))
sp <- sapply(levels(d$participant), function(s) {
  tr <- mu[paste(asg[paste(s, FEED)], FEED)]; max(tr) - min(tr) })
cat(sprintf("  mean planning-phase completion time = %.1f s (%.2f min)\n", gm, gm/60))
cat(sprintf("  residual SD of one observation      = %.1f s\n", sigma(m_t)))
cat(sprintf("  spread of the three cell means a participant faces: median %.1f s, range %.1f-%.1f\n",
    median(sp), min(sp), max(sp)))
# The first three values are copied directly from the reported contrast estimates.
for (v in c(7.62, 10.62, 13.81, median(sp)))
  cat(sprintf("    %6.2f s = %.2f%% of the mean\n", v, 100*v/gm))

## ---- Figure S3: model diagnostics -----------------------------------------
emit <- function(name, w, h, expr) {
  for (dev in c("png","pdf")) {
    if (dev == "png") png(sprintf("figures/%s.png", name), width = w, height = h, units = "in", res = 600)
    else pdf(sprintf("figures/%s.pdf", name), width = w, height = h)
    expr(); dev.off()
  }
}
emit("Figure_S3", 6.9, 4.6, function() {
  par(mfrow = c(2,3), mar = c(4,4,2.2,1), cex = 0.75, mgp = c(2.3,0.8,0))
  for (nm in c("tct","dlat")) {
    m <- if (nm == "tct") m_t else m_d
    lab <- if (nm == "tct") "Completion time" else "Decision latency"
    r <- resid(m, type = "pearson")
    plot(fitted(m), r, xlab = "Fitted value (s)", ylab = "Pearson residual",
         main = paste(lab, "\nresiduals vs fitted"), pch = 16, col = "#00000066", cex.main = 1.0)
    abline(h = 0, lty = 2)
    qqnorm(r, main = paste(lab, "\nresidual Q-Q"), pch = 16, col = "#00000066"); qqline(r, lty = 2)
    re <- ranef(m)$participant[,1]
    qqnorm(re, main = paste(lab, "\nparticipant intercepts"), pch = 16, col = "#00000066"); qqline(re, lty = 2)
  }
})
cat("\nFigure_S3 written (png 600 dpi + pdf)\n")
sink()
