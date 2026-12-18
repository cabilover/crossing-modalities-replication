###############################################################################
#  02_analysis.R
#
#  Reproduces every statistic reported in the manuscript and the Supplementary
#  Materials from data/analysis_144.csv and data/participants_48.csv.
#  Output is labelled by the table or section it corresponds to.
#
#  Run:  Rscript 02_analysis.R          (writes results/analysis_output.txt)
###############################################################################

suppressPackageStartupMessages({library(lme4); library(emmeans)})
dir.create("results", showWarnings = FALSE)
sink(file.path("results", "analysis_output.txt"), split = TRUE)

CALL <- c("LED", "Sound", "Vibration")
FEED <- c("Voice", "Button", "Gesture")

d <- read.csv("data/analysis_144.csv", stringsAsFactors = FALSE)
d$participant <- factor(d$participant); d$scenario <- factor(d$scenario)
d$calling  <- factor(d$calling,  levels = CALL)
d$feedback <- factor(d$feedback, levels = FEED)
p <- read.csv("data/participants_48.csv", stringsAsFactors = FALSE)
p <- p[order(p$participant), ]
stopifnot(nrow(d) == 144, nrow(p) == 48,
          identical(sort(unique(as.character(d$participant))), p$participant))

hdr  <- function(s) cat("\n\n", strrep("=", 74), "\n", s, "\n",
                        strrep("=", 74), "\n", sep = "")
desc <- function(x) sprintf("M=%.2f SD=%.2f Median=%.2f Range %.2f-%.2f",
                            mean(x), sd(x), median(x), min(x), max(x))
pmean <- function(v) tapply(d[[v]], d$participant, mean)   # participant means

###############################################################################
hdr("Sample")
###############################################################################
cat(sprintf("N = %d   women %d, men %d\n", nrow(p),
            sum(p$sex == "F"), sum(p$sex == "M")))
cat(sprintf("age            M = %.2f, SD = %.2f\n", mean(p$age), sd(p$age)))
cat(sprintf("education (y)  M = %.2f, SD = %.2f\n",
            mean(p$education_years), sd(p$education_years)))
CATS <- c(voice_assistant = "voice assistants",
          generative_conv_ai = "generative conversational AI",
          embedded_copilot = "embedded copilot systems",
          multimodal_vision = "multimodal vision or image systems",
          rule_based_chatbot = "rule-based chatbots")
cat("\nPrior use of five categories of AI system (preai_4 frequency item rated\n",
    "2 or above; see the coding-rule comment in main/01_build_dataset.R):\n", sep = "")
for (k in names(CATS))
  cat(sprintf("  %-36s %.1f%% (%d/48)\n", CATS[k],
              100 * mean(p[[paste0("used_", k)]]), sum(p[[paste0("used_", k)]])))
cat(sprintf("\noverall AI-use frequency at the top two scale points  %.1f%% (%d/48)\n",
            100 * mean(p$ai_use_overall >= 4), sum(p$ai_use_overall >= 4)))
cat("\nAll five categories under three candidate coding rules, for reference:\n")
print(round(t(sapply(c("a","b","c","d","e"), function(k) {
  fr <- p[[paste0("ai_freq_", k)]]; st <- p[[paste0("ai_sat_", k)]]
  c(`freq answered` = 100 * mean(!is.na(fr)),
    `freq >= 2`     = 100 * mean(!is.na(fr) & fr >= 2),
    `sat answered`  = 100 * mean(!is.na(st))) })), 1))

###############################################################################
hdr("Table 1  Descriptive statistics (N = 48)")
###############################################################################
cat("Task completion time (s)  ", desc(pmean("tct")),  "\n")
cat("Decision latency (s)      ", desc(pmean("dlat")), "\n")
tlx <- c(mental = "tlx_mental", physical = "tlx_physical", temporal = "tlx_temporal",
         performance = "tlx_performance", effort = "tlx_effort",
         frustration = "tlx_frustration")
cat(sprintf("\nRTLX total   M = %.2f, SD = %.2f\n",
            mean(p$rtlx_total), sd(p$rtlx_total)))
for (n in names(tlx))
  cat(sprintf("  %-12s M = %.2f, SD = %.2f\n", n,
              mean(p[[tlx[n]]]), sd(p[[tlx[n]]])))
skew <- function(x) { n <- length(x)
  n / ((n - 1) * (n - 2)) * sum(((x - mean(x)) / sd(x))^3) }
cat(sprintf("\nSkewness at the observation level (Table 1 note): tct %.2f, dlat %.2f\n",
            skew(d$tct), skew(d$dlat)))

###############################################################################
hdr("Post-experiment first-rank preferences")
###############################################################################
for (f in c("calling", "feedback")) {
  tb <- table(factor(p[[paste0(f, "_rank1")]],
                     levels = if (f == "calling") CALL else FEED))
  cat(sprintf("%-9s %s\n", f,
      paste(sprintf("%s %d (%.1f%%)", names(tb), tb, 100 * tb / nrow(p)),
            collapse = ", ")))
}

###############################################################################
hdr("Table S8  Shapiro-Wilk normality tests")
###############################################################################
for (v in c("tct", "dlat")) for (lv in c("observation", "participant")) {
  x <- if (lv == "observation") d[[v]] else pmean(v)
  s <- shapiro.test(x)
  cat(sprintf("%-22s %-12s n = %3d   W = %.3f   p = %.3g\n",
              v, lv, length(x), s$statistic, s$p.value))
}

###############################################################################
hdr("Table 2  Mixed-model likelihood-ratio tests")
###############################################################################
# Nakagawa & Schielzeth (2013) marginal R^2.  as.data.frame(VarCorr()) already
# contains a Residual row; it must be dropped before adding sigma()^2.
r2m <- function(m) {
  vf <- var(as.vector(model.matrix(m) %*% fixef(m)))
  vc <- as.data.frame(VarCorr(m)); vc <- vc[vc$grp != "Residual", ]
  vf / (vf + sum(vc$vcov) + sigma(m)^2)
}
fit <- function(y, rhs, reml)
  lmer(as.formula(paste(y, "~", rhs, "+ (1|participant) + (1|scenario)")),
       data = d, REML = reml)
RHS <- c(full = "calling*feedback", main = "calling+feedback",
         noC = "feedback", noF = "calling")

p_int <- c()
models <- list()
for (y in c("tct", "dlat")) {
  ml   <- lapply(RHS, function(r) fit(y, r, FALSE))   # ML   for the LRTs
  reml <- lapply(RHS, function(r) fit(y, r, TRUE))    # REML for variance / R^2
  models[[y]] <- reml$full
  cat("\n--", y, "--\n")
  for (z in list(c("interaction", "main", "full", 4), c("calling", "noC", "main", 2),
                 c("feedback", "noF", "main", 2))) {
    a <- anova(ml[[z[2]]], ml[[z[3]]])
    if (z[1] == "interaction") p_int[y] <- a$`Pr(>Chisq)`[2]
    cat(sprintf("  %-12s chi2(%s) = %6.2f   p = %.4f\n",
                z[1], z[4], a$Chisq[2], a$`Pr(>Chisq)`[2]))
  }
  R <- sapply(reml, r2m)
  cat(sprintf("  dR2marginal  interaction = %.4f   calling = %.4f   feedback = %.4f\n",
              R["full"] - R["main"], R["main"] - R["noC"], R["main"] - R["noF"]))
  vc <- as.data.frame(VarCorr(reml$full))
  cat(sprintf("  variance     participant = %.3f   scenario = %.3f   residual = %.3f\n",
              vc$vcov[vc$grp == "participant"], vc$vcov[vc$grp == "scenario"],
              sigma(reml$full)^2))
}
cat(sprintf("\nBenjamini-Hochberg across the two interaction tests: tct q = %.4f, dlat q = %.4f\n",
            p.adjust(p_int, "BH")["tct"], p.adjust(p_int, "BH")["dlat"]))

###############################################################################
hdr("Table 2  Decomposition of the interaction by modality compatibility")
###############################################################################
# Earlier studies motivated classifying visual and tactile signals paired with
# manual responses, and auditory signals paired with vocal responses, as
# compatible (Stephan and Koch, 2010, 2015). Neither the classification nor
# the contrast was preregistered. The rationale does not establish when the
# contrast was selected in this study.
COMP <- c("LED Button", "LED Gesture", "Vibration Button", "Vibration Gesture",
          "Sound Voice")
d$mc <- factor(ifelse(paste(d$calling, d$feedback) %in% COMP,
                      "compatible", "incompatible"), c("incompatible", "compatible"))
cat("observations per level: ")
cat(paste(sprintf("%s %d", names(table(d$mc)), table(d$mc)), collapse = ", "), "\n\n")

mainM <- fit("tct", "calling+feedback", FALSE)
mcM   <- fit("tct", "calling+feedback+mc", FALSE)
fullM <- fit("tct", "calling*feedback", FALSE)
mainR <- fit("tct", "calling+feedback", TRUE)
mcR   <- fit("tct", "calling+feedback+mc", TRUE)
fullR <- fit("tct", "calling*feedback", TRUE)
for (z in list(list("modality compatibility (1 df)", mainM, mcM, mainR, mcR),
               list("remaining interaction (3 df)", mcM, fullM, mcR, fullR),
               list("full interaction (4 df)",      mainM, fullM, mainR, fullR))) {
  a <- anova(z[[2]], z[[3]])
  cat(sprintf("  %-30s chi2(%d) = %5.2f   p = %.4f   dR2marginal = %.4f\n",
              z[[1]], a$Df[2], a$Chisq[2], a$`Pr(>Chisq)`[2], r2m(z[[5]]) - r2m(z[[4]])))
}
e <- emmeans(mcR, ~ mc, lmer.df = "asymptotic")
cat("\nMarginal means by compatibility\n"); print(summary(e), digits = 5)
print(summary(pairs(e)), digits = 4)

# Contrasts on the nine predicted cell means (Supplementary Section S7)
g   <- emmeans(fullR, ~ calling * feedback, lmer.df = "asymptotic")
key <- paste(summary(g)$calling, summary(g)$feedback)
w1  <- ifelse(key %in% COMP, 1/5, -1/4)
w2  <- ifelse(key %in% COMP, 1/3, -1/3); w2[!grepl("^LED |^Sound ", key)] <- 0
cat("\nCompatibility contrasts on the nine predicted cell means\n")
print(summary(contrast(g, list(`compatible - incompatible (all nine cells)` = w1,
                               `compatible - incompatible (LED and Sound only)` = w2))),
      digits = 4)

###############################################################################
hdr("Marginal means and Holm-corrected pairwise comparisons (tct)")
###############################################################################
m <- models[["tct"]]
for (f in c("feedback", "calling")) {
  e <- emmeans(m, specs = f, lmer.df = "asymptotic")
  cat("\n"); print(summary(e)[, c(f, "emmean", "SE")], digits = 4)
  if (f == "feedback") print(summary(pairs(e, adjust = "holm")), digits = 3)
}

###############################################################################
hdr("Table S10  Model-implied cell means (tct)")
###############################################################################
print(summary(emmeans(m, ~ calling * feedback, lmer.df = "asymptotic"))[
        , c("calling", "feedback", "emmean", "asymp.LCL", "asymp.UCL")], digits = 4)

###############################################################################
hdr("Perceived burden and task completion time")
###############################################################################
bur <- rowMeans(p[, paste0("feedback_burden_", FEED)])
ct  <- cor.test(bur, as.numeric(pmean("tct")[p$participant]))
cat(sprintf("r = %.2f, 95%% CI [%.2f, %.2f], p = %.2f\n",
            ct$estimate, ct$conf.int[1], ct$conf.int[2], ct$p.value))

###############################################################################
hdr("Table 3  Preference, modality ratings, and task completion time")
###############################################################################
set.seed(20260827)

# Per-observation predictors taken from the participant's own rankings and ratings.
ord <- p[, paste0("feedback_rank", 1:3)]
d$pref_rank <- mapply(function(s, f) match(f, unlist(ord[p$participant == s, ])),
                      as.character(d$participant), as.character(d$feedback))
d$preferred  <- as.integer(d$pref_rank == 1)
d$efficiency <- mapply(function(s, f) p[[paste0("feedback_efficiency_", f)]][p$participant == s],
                       as.character(d$participant), as.character(d$feedback))
d$burden     <- mapply(function(s, f) p[[paste0("feedback_burden_", f)]][p$participant == s],
                       as.character(d$participant), as.character(d$feedback))

est <- function(term, label) {
  m <- lmer(as.formula(paste("tct ~ calling + feedback +", term,
                             "+ (1|participant) + (1|scenario)")), d, REML = TRUE)
  co <- summary(m)$coefficients[term, ]
  b <- co[1]; se <- co[2]; z <- b / se
  cat(sprintf("  %-34s %+7.2f  95%% CI [%+6.2f, %+6.2f]  z = %5.2f  p = %.3f\n",
              label, b, b - 1.96 * se, b + 1.96 * se, z, 2 * pnorm(-abs(z))))
}
cat("Mixed models: effect on task completion time, seconds per unit\n")
est("pref_rank",  "preference rank")
est("preferred",  "preferred vs. the other two")
est("efficiency", "perceived efficiency (per point)")
est("burden",     "perceived cognitive burden (per point)")

# ---- participant-level measures --------------------------------------------
pref <- setNames(p$feedback_rank1, p$participant)
prank <- sapply(FEED, function(f)
           setNames(apply(p[, paste0("feedback_rank", 1:3)], 1, function(r) match(f, r)), p$participant))
cm <- tapply(d$tct, d$calling, mean); gm <- mean(d$tct)
d$tct_adj <- d$tct - cm[as.character(d$calling)] + gm

dissoc <- function(v, label) {
  W <- tapply(d[[v]], list(d$participant, d$feedback), mean)[p$participant, FEED]
  opt <- FEED[max.col(-W, ties.method = "first")]        # ties -> earlier level
  match <- pref == opt
  Po <- mean(match)
  Pe <- sum(table(factor(pref, FEED)) / 48 * table(factor(opt, FEED)) / 48)
  kap <- (Po - Pe) / (1 - Pe)
  bs <- replicate(10000, {
    j <- sample(48, replace = TRUE); a <- pref[j]; b <- opt[j]
    pe <- sum(table(factor(a, FEED)) / 48 * table(factor(b, FEED)) / 48)
    if (pe < 1) (mean(a == b) - pe) / (1 - pe) else NA })
  bt <- binom.test(sum(match), 48, Pe)
  perm <- replicate(20000, sum(sample(pref) == opt))
  cost   <- W[cbind(seq_len(48), match(pref, FEED))] - apply(W, 1, min)
  spread <- rowMeans(W) - apply(W, 1, min)
  tt <- t.test(cost - spread)
  rho <- sapply(p$participant, function(s)
           suppressWarnings(cor(prank[s, ], rank(W[s, ]), method = "spearman")))
  rt <- t.test(rho); rw <- suppressWarnings(wilcox.test(rho))
  cat(sprintf("\n%s\n", label))
  cat(sprintf("  match rate            %.1f%% (%d/48)   chance %.1f%%\n", 100*Po, sum(match), 100*Pe))
  cat(sprintf("  Cohen's kappa         %+.3f  95%% bootstrap CI [%+.2f, %+.2f]   binomial p = %.2f\n",
              kap, quantile(bs, .025, na.rm = TRUE), quantile(bs, .975, na.rm = TRUE), bt$p.value))
  cat(sprintf("  permutation check     expected %.1f%%   one-sided p = %.3f\n",
              100*mean(perm)/48, (sum(perm >= sum(match)) + 1) / (length(perm) + 1)))
  cat(sprintf("  preference cost       M = %.2f s   within-participant spread M = %.2f s\n",
              mean(cost), mean(spread)))
  cat(sprintf("  excess cost           M = %+.2f s  95%% CI [%+.2f, %+.2f]  t(%d) = %.2f, p = %.2f\n",
              mean(cost - spread), tt$conf.int[1], tt$conf.int[2], tt$parameter, tt$statistic, tt$p.value))
  cat(sprintf("  per-participant rho   M = %.3f  t(%d) = %.2f, p = %.3f   Wilcoxon p = %.3f\n",
              mean(rho), rt$parameter, rt$statistic, rt$p.value, rw$p.value))
  cat(sprintf("  optimal distribution  %s\n",
              paste(sprintf("%s %.1f%%", FEED, 100*table(factor(opt, FEED))/48), collapse = ", ")))
}
cat("\nobserved calling marginal means: ",
    paste(sprintf("%s %.2f", names(cm), cm), collapse = ", "), sprintf("; grand mean %.2f\n", gm))
dissoc("tct",     "Raw task completion times")
dissoc("tct_adj", "Calling-adjusted task completion times (preference and performance sensitivity analysis)")

# ---- how reliable is the individually-optimal assignment? (preference and performance sensitivity analysis) --
cat("\nReliability of the individually-optimal assignment\n")
full <- lmer(tct ~ calling * feedback + (1|participant) + (1|scenario), d, REML = TRUE)
mu <- setNames(as.vector(model.matrix(~ calling * feedback,
         expand.grid(calling = factor(CALL, CALL), feedback = factor(FEED, FEED))) %*% fixef(full)),
         paste(rep(CALL, 3), rep(FEED, each = 3)))
sdw <- sigma(full)
assign <- setNames(as.character(d$calling), paste(d$participant, d$feedback))
hit <- replicate(4000, mean(sapply(p$participant, function(s) {
  tr <- mu[paste(assign[paste(s, FEED)], FEED)]
  which.min(tr + rnorm(3, 0, sdw)) == which.min(tr) })))
cat(sprintf("  within-participant SD of one observation = %.1f s\n", sdw))
cat(sprintf("  P(observed fastest = truly fastest) = %.1f%%, so the match rate has a ceiling near %.0f%%\n",
            100*mean(hit), 100*mean(hit)))

hdr("Session information")
print(sessionInfo())
sink()
