###############################################################################
#  03_decomposition.R
#
#  Exploratory decomposition of task completion time into agent-side and
#  user-side components, for Supplementary Section S4.
#
#    input   <RAWDATA>/hci1-*/log/metrics_s*.json   (via 01_build_dataset.R's
#                                                    conventions)
#            data/analysis_144.csv                  (condition assignment)
#    output  data/components_144.csv
#            results/decomposition_output.txt
#
#  Each user turn in the log carries four timestamps: the end of the agent's
#  preceding speech, the start and end of the user's speech, and the start of
#  the agent's following speech.  Chaining them across turns partitions the
#  Phase 1-3 interval into
#
#    agent_block  the agent's speech and everything between agent utterances
#                 that is not a logged user turn - this is where the calling
#                 signal and the user's invocation with the assigned feedback
#                 modality fall, since neither is separately timestamped
#    url          agent speech offset -> user speech onset (logged as url_ms)
#    user_speech  user speech onset -> offset
#    airl         user speech offset -> agent speech onset (logged as airl_ms)
#
#  agent_block needs only the two agent-side timestamps, which are complete in
#  all 144 blocks; url, user_speech and airl need the user-side timestamps,
#  which are missing for at least one turn in 13 blocks.  Descriptive shares
#  and the models for those three components therefore use the 131 complete
#  blocks; agent_block uses all 144.
###############################################################################

RAWDATA <- Sys.getenv("HCI_RAWDATA", "rawdata")
dir.create("results", showWarnings = FALSE); dir.create("data", showWarnings = FALSE)
suppressPackageStartupMessages({library(jsonlite); library(lme4); library(emmeans)})
sink(file.path("results", "decomposition_output.txt"), split = TRUE)

CORE <- c("phase_1_setup", "phase_2_destination", "phase_3_itinerary")
tt   <- function(s) as.POSIXct(s, format = "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
secs <- function(a, b) as.numeric(difftime(a, b, units = "secs"))

a <- read.csv("data/analysis_144.csv", stringsAsFactors = FALSE)
key <- paste(a$participant, a$scenario)

rows <- list()
for (f in list.files(RAWDATA, pattern = "^metrics_s[0-9]+\\.json$",
                     recursive = TRUE, full.names = TRUE)) {
  j <- fromJSON(f, simplifyDataFrame = FALSE)
  if (!paste(j$subject_id, j$module_id) %in% key) next
  ph <- setNames(j$task_completion_times, sapply(j$task_completion_times, `[[`, "phase"))
  t0 <- tt(ph[["phase_1_setup"]]$start_time); t1 <- tt(ph[["phase_3_itinerary"]]$end_time)
  R  <- Filter(function(x) x$phase %in% CORE, j$response_latencies)
  R  <- R[order(as.integer(sapply(R, `[[`, "dialogue_id")))]
  if (!length(R)) next
  g  <- function(x, k) if (is.null(x[[k]])) NA else x[[k]]
  ab <- secs(tt(g(R[[1]], "previous_ai_voice_end")), t0)
  for (k in seq_len(length(R) - 1))
    ab <- ab + secs(tt(g(R[[k + 1]], "previous_ai_voice_end")), tt(g(R[[k]], "next_ai_voice_start")))
  ab <- ab + secs(t1, tt(g(R[[length(R)]], "next_ai_voice_start")))
  full <- all(!is.na(sapply(R, function(x) c(g(x, "url_ms"), g(x, "airl_ms"),
                                             g(x, "user_voice_start"), g(x, "user_voice_end")))))
  rows[[length(rows) + 1]] <- data.frame(
    participant = j$subject_id, scenario = j$module_id, complete = full,
    tct         = sum(sapply(ph[CORE], `[[`, "duration_ms")) / 1000,
    agent_block = ab,
    url         = sum(sapply(R, function(x) g(x, "url_ms")),  na.rm = TRUE) / 1000,
    user_speech = sum(sapply(R, function(x) secs(tt(g(x, "user_voice_end")),
                                                 tt(g(x, "user_voice_start")))), na.rm = TRUE),
    airl        = sum(sapply(R, function(x) g(x, "airl_ms")), na.rm = TRUE) / 1000,
    turns       = length(R), stringsAsFactors = FALSE)
}
d <- merge(do.call(rbind, rows), a[, c("participant", "scenario", "calling", "feedback")],
           by = c("participant", "scenario"))
d$calling  <- factor(d$calling,  levels = c("LED", "Sound", "Vibration"))
d$feedback <- factor(d$feedback, levels = c("Voice", "Button", "Gesture"))
d$participant <- factor(d$participant); d$scenario <- factor(d$scenario)
stopifnot(nrow(d) == 144)
write.csv(d, "data/components_144.csv", row.names = FALSE, quote = FALSE)

cat(sprintf("blocks = %d   with complete user-side timestamps = %d   mean turns = %.2f\n\n",
            nrow(d), sum(d$complete), mean(d$turns)))
C <- d[d$complete, ]
cat("Composition of the interval (131 complete blocks)\n")
for (v in c("agent_block", "url", "user_speech", "airl"))
  cat(sprintf("  %-12s %7.1f s   %5.1f%%\n", v, mean(C[[v]]), 100 * mean(C[[v]]) / mean(C$tct)))
cat(sprintf("  %-12s %7.1f s\n", "sum", mean(C$agent_block + C$url + C$user_speech + C$airl)))
cat(sprintf("  %-12s %7.1f s   (reconstruction error %.2f s, max |%.0f|)\n\n", "tct", mean(C$tct),
            mean(C$tct - (C$agent_block + C$url + C$user_speech + C$airl)),
            max(abs(C$tct - (C$agent_block + C$url + C$user_speech + C$airl)))))

cat("Agent-side block by scenario (all 144 blocks)\n")
print(round(cbind(mean = tapply(d$agent_block, d$scenario, mean),
                  sd   = tapply(d$agent_block, d$scenario, sd),
                  n    = tapply(d$agent_block, d$scenario, length)), 1))

cat("\nLikelihood-ratio tests per component\n")
f <- function(dat, y, rhs, reml = FALSE)
  lmer(as.formula(paste(y, "~", rhs, "+ (1|participant) + (1|scenario)")), dat, REML = reml)
for (v in c("tct", "agent_block", "url", "user_speech", "airl")) {
  dat <- if (v %in% c("tct", "agent_block")) d else C
  F <- lapply(c(full = "calling*feedback", main = "calling+feedback",
                noC = "feedback", noF = "calling"), function(r) f(dat, v, r))
  a1 <- anova(F$main, F$full); a2 <- anova(F$noC, F$main); a3 <- anova(F$noF, F$main)
  cat(sprintf("  %-12s (n=%3d)  interaction chi2(4)=%6.2f p=%.4f | calling chi2(2)=%6.2f p=%.4f | feedback chi2(2)=%6.2f p=%.4f\n",
              v, nrow(dat), a1$Chisq[2], a1$`Pr(>Chisq)`[2], a2$Chisq[2], a2$`Pr(>Chisq)`[2],
              a3$Chisq[2], a3$`Pr(>Chisq)`[2]))
}
m <- f(d, "agent_block", "calling*feedback", TRUE)
cat("\nAgent-side block: variance components\n")
vc <- as.data.frame(VarCorr(m))
for (i in seq_len(nrow(vc))) cat(sprintf("  %-12s %8.2f\n", as.character(vc$grp[i]), vc$vcov[i]))
cat("\nAgent-side block: marginal means and Holm-corrected contrasts\n")
e <- emmeans(m, ~ feedback, lmer.df = "asymptotic")
print(summary(e), digits = 5); print(summary(pairs(e, adjust = "holm")), digits = 3)
cat("\nper invocation (contrast / mean turns):\n")
p <- summary(pairs(e, adjust = "holm"))
for (i in seq_len(nrow(p)))
  cat(sprintf("  %-18s %6.2f s\n", as.character(p$contrast[i]), p$estimate[i] / mean(d$turns)))
cat("\nUser-side response latency (url): marginal means by feedback\n")
print(summary(emmeans(f(C, "url", "calling*feedback", TRUE), ~ feedback,
                      lmer.df = "asymptotic")), digits = 4)
cat("\nturns by feedback\n"); print(round(tapply(d$turns, d$feedback, mean), 2))
cat("\n"); print(sessionInfo()$otherPkgs$lme4$Version)
sink()
