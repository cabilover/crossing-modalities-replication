###############################################################################
#  01_build_dataset.R
#
#  Builds the two analysis-ready data files from the raw study records.
#
#    inputs   <RAWDATA>/hci1-*/log/metrics_s*.json      per-block system logs
#             <RAWDATA>/analysis/integrated_data_rmancova.csv
#                                                       design + questionnaires
#    outputs  data/analysis_144.csv                     144 block observations
#             data/participants_48.csv                  48 participant records
#
#  Derivations
#    task completion time = sum of the duration_ms of phase_1_setup,
#        phase_2_destination and phase_3_itinerary (the three core phases;
#        initialization and phase_4_summary are excluded), in seconds.
#    decision latency     = mean of the three decision_latency_ms of a block
#        (one per core phase), in seconds.
#    Timestamps are logged to whole seconds, so both measures are multiples
#        of 1 s and 1/3 s respectively.
#
#  Exclusions
#    Participants for whom the application produced no metrics_*.json at all
#        are dropped (2 of 50). Analysis is restricted to
#        Blocks 3-5; Blocks 1-2 are practice.
###############################################################################

RAWDATA <- Sys.getenv("HCI_RAWDATA", "rawdata")
dir.create("data", showWarnings = FALSE)
suppressPackageStartupMessages(library(jsonlite))

CORE <- c("phase_1_setup", "phase_2_destination", "phase_3_itinerary")

files <- list.files(RAWDATA, pattern = "^metrics_s[0-9]+\\.json$",
                    recursive = TRUE, full.names = TRUE)
stopifnot(length(files) > 0)

rows <- lapply(files, function(f) {
  j <- fromJSON(f, simplifyDataFrame = TRUE)
  tc <- j$task_completion_times
  dl <- j$decision_latencies
  data.frame(participant = j$subject_id,
             scenario    = j$module_id,
             block       = j$block_order,
             tct         = sum(tc$duration_ms[tc$phase %in% CORE]) / 1000,
             dlat        = mean(dl$decision_latency_ms[dl$phase %in% CORE]) / 1000,
             stringsAsFactors = FALSE)
})
logs <- do.call(rbind, rows)
cat(sprintf("metrics files read: %d  (participants with logs: %d of 50)\n",
            nrow(logs), length(unique(logs$participant))))

# ---- design and questionnaire records -------------------------------------
# The file carries a UTF-8 BOM and Korean free-text columns; it is read with
# UTF-8 BOM handling and column selection; unneeded free text is not imported.
survey <- file.path(RAWDATA,"analysis","integrated_data_rmancova.csv")
h <- names(read.csv(survey,nrows=0,fileEncoding="UTF-8-BOM",check.names=FALSE))
keep <- c("subject_id","block","scenario","factor_A","factor_B","sex","age","edu_y","preai_2","postai_2_rank","postai_3_rank","nasatlx_md","nasatlx_pd","nasatlx_td","nasatlx_pf","nasatlx_ef","nasatlx_frs","preai_4_freq_a","preai_4_freq_b","preai_4_freq_c","preai_4_freq_d","preai_4_freq_e","preai_4_sat_a","preai_4_sat_b","preai_4_sat_c","preai_4_sat_d","preai_4_sat_e","postai_2_bur_a","postai_2_bur_b","postai_2_bur_c","postai_2_eff_a","postai_2_eff_b","postai_2_eff_c","postai_3_bur_a","postai_3_bur_b","postai_3_bur_c","postai_3_eff_a","postai_3_eff_b","postai_3_eff_c")
stopifnot(!anyDuplicated(h), all(keep %in% h))
q <- read.csv(survey, colClasses=ifelse(h %in% keep, NA_character_, "NULL"), stringsAsFactors=FALSE,fileEncoding="UTF-8-BOM",check.names=FALSE)
CALL <- c("LED", "Sound", "Vibration")          # factor_A levels 1-3
FEED <- c("Voice", "Button", "Gesture")         # factor_B levels 1-3
q$calling  <- CALL[q$factor_A]
q$feedback <- FEED[q$factor_B]

# ---- observation-level file (Blocks 3-5) ----------------------------------
a <- merge(logs, q[, c("subject_id", "block", "scenario", "calling", "feedback")],
           by.x = c("participant", "block", "scenario"),
           by.y = c("subject_id", "block", "scenario"))
a <- a[a$block %in% 3:5, c("participant", "scenario", "block",
                           "calling", "feedback", "tct", "dlat")]
a <- a[order(a$participant, a$block), ]
a$tct  <- round(a$tct, 4)
a$dlat <- round(a$dlat, 4)
stopifnot(nrow(a) == 144, length(unique(a$participant)) == 48)
write.csv(a, "data/analysis_144.csv", row.names = FALSE, quote = FALSE)

# ---- participant-level file ------------------------------------------------
p <- q[!duplicated(q$subject_id) & q$subject_id %in% a$participant, ]
p <- p[order(p$subject_id), ]
num <- function(x) suppressWarnings(as.numeric(x))


rank_of <- function(col, lv) {                  # "c,a,b" -> ordered level names
  m <- do.call(rbind, strsplit(as.character(col), ","))
  matrix(lv[match(m, c("a", "b", "c"))], nrow = nrow(m))
}
rc <- rank_of(p$postai_2_rank, CALL)            # postai_2 = calling
rf <- rank_of(p$postai_3_rank, FEED)            # postai_3 = feedback

out <- data.frame(
  participant             = p$subject_id,
  sex                     = ifelse(num(p$sex) == 1, "M", "F"),
  age                     = num(p$age),
  education_years         = num(p$edu_y),
  # Overall AI-use frequency (preai_2), 1 = hardly ever ... 5 = very often.
  ai_use_overall          = num(p$preai_2),
  tlx_mental      = num(p$nasatlx_md), tlx_physical    = num(p$nasatlx_pd),
  tlx_temporal    = num(p$nasatlx_td), tlx_performance = num(p$nasatlx_pf),
  tlx_effort      = num(p$nasatlx_ef), tlx_frustration = num(p$nasatlx_frs),
  stringsAsFactors = FALSE)
out$rtlx_total <- round(rowMeans(out[, grep("^tlx_", names(out))]), 4)
# Prior use of five categories of AI system (preai_4).  The frequency item is
# a 0-5 scale (0 = never used, 1-5 = increasing frequency, na = not
# applicable); no response of 0 was recorded, and non-use appears as either na
# or the lowest frequency, so prior use is counted as a rating of 2 or above.
# The raw frequency and satisfaction responses are carried through unchanged.
CATS <- c(a = "voice_assistant", b = "generative_conv_ai", c = "embedded_copilot",
          d = "multimodal_vision", e = "rule_based_chatbot")
for (k in names(CATS)) {
  fr <- num(p[[paste0("preai_4_freq_", k)]])
  out[[paste0("used_", CATS[k])]] <- as.integer(!is.na(fr) & fr >= 2)
  out[[paste0("ai_freq_", k)]] <- fr
  out[[paste0("ai_sat_",  k)]] <- num(p[[paste0("preai_4_sat_", k)]])
}
for (i in 1:3) out[[paste0("calling_rank",  i)]] <- rc[, i]
for (i in 1:3) out[[paste0("feedback_rank", i)]] <- rf[, i]
for (i in 1:3) {
  k <- c("a", "b", "c")[i]
  out[[paste0("calling_burden_",      CALL[i])]] <- num(p[[paste0("postai_2_bur_", k)]])
  out[[paste0("calling_efficiency_",  CALL[i])]] <- num(p[[paste0("postai_2_eff_", k)]])
  out[[paste0("feedback_burden_",     FEED[i])]] <- num(p[[paste0("postai_3_bur_", k)]])
  out[[paste0("feedback_efficiency_", FEED[i])]] <- num(p[[paste0("postai_3_eff_", k)]])
}
stopifnot(nrow(out) == 48)
write.csv(out, "data/participants_48.csv", row.names = FALSE, quote = FALSE)

cat("wrote data/analysis_144.csv (144 x 7) and data/participants_48.csv (48 x",
    ncol(out), ")\n")
