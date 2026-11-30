# Decision among the candidate tie rules by the criterion fixed before the
# results (hub 2026-11-28-0017--BLASTr, with the caveats of -0018--BLASTr;
# procedure approved by HO in -0027), on the runs of 29_.
#
# Calls cut as mtbrcdR reports them: Similarity score of the best hit tied by
# each rule (species 98, genus 95), open nomenclature at the genus. One row per
# primer and query. Paired differences against the delivered rule by
# references (refs_b1_w1, "dist"); bootstrap over templates (1000).
#   1. constraints, in every design, coverage level, all queries and each group
#      (vertebrates, invertebrates, plants): species right "in" (lower bound
#      above -1 point), species wrong "in", species wrong "out", genus wrong
#      "out" (upper bound below +1 point); intervals at 1 - 0.05/3 (three gap
#      thresholds). The species design has no "out".
#   2. main gain: genus right "out" in the genus design, mean over its levels;
#      lower bound at 1 - 0.025/3 above 0.
# Candidates: refs_b1_w0_m1 (dist-aln+1), folga1..3; refs_b1_w0 (dist-aln) in the
# genus and species designs only (-0018--BLASTr; also shown with the random
# design, for HO, since the 27_ result it was to keep was wrong in "out",
# hub 2026-11-28-0104--BLASTr). More than one passing: least species wrong
# "out" (mean over the levels of the random and genus designs), then most genus
# right "out". The candidate is then compared with current ("score") on the same
# constraints and gain. A failure is "difference" when the estimate is beyond
# the margin, "width" when only the interval is.
# Output (results/): primer_bench_cand_summary.tsv (% right / wrong by rule,
# design, coverage, scenario; also by marker length), primer_bench_cand_paired.tsv
# (every paired difference, both bases), primer_bench_cand_decision.tsv.
# Run from repo root: Rscript dev/benchmark/R/30_candidate_rules_decision.R
suppressMessages(devtools::load_all(".", quiet = TRUE))
suppressPackageStartupMessages(library(dplyr))
source("dev/benchmark/R/tie_rules_lib.R")
set.seed(30)

out_dir <- "dev/benchmark/results/primer_bench"
res_dir <- "dev/benchmark/results"
test_dir <- Sys.getenv("TEST_DIR")
if (nzchar(test_dir)) out_dir <- res_dir <- test_dir
cut98 <- c(species = 98, genus = 95)
groups3 <- c("vertebrates", "invertebrates", "plants")
candidates <- c("refs_b1_w0", "refs_b1_w0_m1", "folga1", "folga2", "folga3")
n_thr <- 3
lvl_c <- 1 - 0.05 / n_thr
lvl_g <- 1 - 0.025 / n_thr
margin <- 1

b <- bench_truth(readRDS(file.path("dev/benchmark/results/primer_bench", "queries.rds")))
truth <- b$truth
files <- list.files(out_dir, "^rules_res_cand_.*[.]rds$", full.names = TRUE)
stopifnot(nzchar(test_dir) || length(files) == 10L)
x <- do.call(rbind, lapply(files, readRDS))

calls <- function(x, score) {
  k <- x$rank %in% "species" & !(score >= cut98[["species"]]) %in% TRUE
  x$rank[k] <- "genus"
  x$species[k] <- NA_character_
  k <- x$rank %in% c("species", "genus") & !(score >= cut98[["genus"]]) %in% TRUE
  x$rank[k] <- "above genus"
  x$species[k] <- NA_character_
  x$genus[k] <- NA_character_
  k <- x$rank %in% "species" & grepl(open_nomenclature_pattern, x$species, perl = TRUE)
  x$rank[k] <- "genus"
  x$species[k] <- NA_character_
  x$sp_ok <- x$rank %in% "species" & (x$species == truth$species[x$qid]) %in% TRUE
  x$sp_wrong <- x$rank %in% "species" & !x$sp_ok
  x$gen_ok <- x$rank %in% c("species", "genus") & (x$genus == truth$genus[x$qid]) %in% TRUE
  x$gen_wrong <- x$rank %in% c("species", "genus") & !x$gen_ok
  x
}
xh <- calls(x, x$score)          # cut by the best hit of all (as 19_ "hit1")
x <- calls(x, x$score_tied)       # cut by the best tied hit (mtbrcdR)
x$seq <- truth$seq[x$qid]
x$cluster <- truth$acc[x$qid]
x$len <- ifelse(nchar(x$seq) < 200, "under 200 bp", "200 bp or more")
x <- inner_join(x, b$qq, by = "seq", relationship = "many-to-many")
xh$seq <- truth$seq[xh$qid]
xh <- inner_join(xh, b$qq, by = "seq", relationship = "many-to-many")

# summaries (description)
pct <- function(v) round(100 * mean(v), 2)
summ <- function(d, by) {
  d |> group_by(across(all_of(by))) |>
    summarise(n = n(), species_right = pct(sp_ok), species_wrong = pct(sp_wrong), genus_right = pct(gen_ok),
              genus_wrong = pct(gen_wrong), median_tied = median(n_tied), .groups = "drop") |>
    arrange(across(all_of(setdiff(by, "rule"))), match(rule, rule_order))
}
s_all <- bind_rows(
  summ(x, c("design", "coverage", "scenario", "rule")) |> mutate(cut_score = "tied", length = "all"),
  summ(xh, c("design", "coverage", "scenario", "rule")) |> mutate(cut_score = "hit1", length = "all"),
  summ(x, c("design", "coverage", "scenario", "len", "rule")) |> rename(length = len) |> mutate(cut_score = "tied")
)
write.table(s_all, file.path(res_dir, "primer_bench_cand_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

measures <- c("sp_ok", "sp_wrong", "gen_ok", "gen_wrong")
keys <- c("design", "coverage", "scenario", "primer", "seq")
paired_vs <- function(base_rule, rules) {
  base <- x[x$rule == base_rule, c(keys, measures)]
  names(base)[match(measures, names(base))] <- paste0(measures, "0")
  pd <- inner_join(x[x$rule %in% rules, ], base, by = keys)
  for (m in measures) pd[[paste0("d_", m)]] <- as.numeric(pd[[m]]) - as.numeric(pd[[paste0(m, "0")]])
  pd
}
boot_ci <- function(v, cl, level, B = 1000L) {
  if (!length(v)) return(c(mean = NA_real_, lo = NA_real_, hi = NA_real_))
  sm <- tapply(v, cl, sum)
  nn <- tapply(v, cl, length)
  bs <- vapply(seq_len(B), function(i) {
    k <- sample.int(length(sm), replace = TRUE)
    sum(sm[k]) / sum(nn[k])
  }, numeric(1L))
  a <- (1 - level) / 2
  c(mean = 100 * sum(sm) / sum(nn), lo = 100 * unname(stats::quantile(bs, a)), hi = 100 * unname(stats::quantile(bs, 1 - a)))
}
cons <- list(c("in", "sp_ok", "down"), c("in", "sp_wrong", "up"), c("out", "sp_wrong", "up"), c("out", "gen_wrong", "up"))
constraints <- function(pd) {
  rows <- list()
  for (cc in cons) for (set in c("all", groups3)) {
    d1 <- pd[pd$scenario == cc[1], ]
    if (set != "all") d1 <- d1[d1$group == set, ]
    if (!nrow(d1)) next
    r <- d1 |> group_by(rule, design, coverage) |>
      group_modify(function(d, g) {
        ci <- boot_ci(d[[paste0("d_", cc[2])]], d$cluster, lvl_c)
        tibble::tibble(n = nrow(d), mean = ci[["mean"]], lo = ci[["lo"]], hi = ci[["hi"]])
      }) |> ungroup()
    r$scenario <- cc[1]
    r$measure <- cc[2]
    r$set <- set
    r$kind <- "constraint"
    r$loss <- if (cc[3] == "down") r$lo < -margin else r$hi > margin
    r$loss_type <- ifelse(!r$loss, NA_character_,
                          ifelse(if (cc[3] == "down") r$mean < -margin else r$mean > margin, "difference", "width"))
    rows[[length(rows) + 1L]] <- r
  }
  bind_rows(rows)
}
main_gain <- function(pd) {
  d0 <- pd[pd$design == "genus" & pd$scenario == "out", ]
  r <- d0 |> group_by(rule) |>
    group_modify(function(d, g) {
      ci <- boot_ci(d$d_gen_ok, d$cluster, lvl_g)
      tibble::tibble(n = nrow(d), mean = ci[["mean"]], lo = ci[["lo"]], hi = ci[["hi"]])
    }) |> ungroup()
  r$design <- "genus"
  r$scenario <- "out"
  r$measure <- "gen_ok"
  r$set <- "all"
  r$kind <- "main"
  r$gain <- r$lo > 0
  r
}

# 1. against dist
pd <- paired_vs("refs_b1_w1", candidates)
ct <- constraints(pd)
mg <- main_gain(pd)
# dist-aln: judged without the random design (-0018--BLASTr); with it, for HO
decide <- function(ct, mg, drop_random_for = "refs_b1_w0") {
  ct2 <- ct[!(ct$rule %in% drop_random_for & ct$design == "random"), ]
  ct2 |> group_by(rule) |>
    summarise(cells = n(), min_n = min(n), losses = sum(loss), by_difference = sum(loss_type %in% "difference"),
              by_width = sum(loss_type %in% "width"),
              where = paste(unique(paste(design, coverage, scenario, measure, set)[loss]), collapse = "; "), .groups = "drop") |>
    left_join(mg[, c("rule", "mean", "lo", "hi", "gain")] |> rename(gain_mean = mean, gain_lo = lo, gain_hi = hi), by = "rule") |>
    mutate(passes = losses == 0 & gain %in% TRUE)
}
dec <- decide(ct, mg)
dec_aln_random <- decide(ct, mg, drop_random_for = character(0))
dec_aln_random <- dec_aln_random[dec_aln_random$rule == "refs_b1_w0", ]
dec_aln_random$rule <- "refs_b1_w0 (with random design)"
# tie-break among the passing ones
tb <- x |> filter(scenario == "out", design %in% c("random", "genus")) |> group_by(rule) |>
  summarise(sp_wrong_out = round(100 * mean(sp_wrong), 2), gen_ok_out = round(100 * mean(gen_ok), 2), .groups = "drop")
dec <- left_join(dec, tb, by = "rule")
ok <- dec[dec$passes, ]
dec$chosen <- FALSE
if (nrow(ok)) {
  ok <- ok[order(ok$sp_wrong_out, -ok$gen_ok_out), ]
  dec$chosen[dec$rule == ok$rule[1]] <- TRUE
}

# 2. the candidate (or each, if none passes) against current (score)
pd_s <- paired_vs("current", c("refs_b1_w1", candidates))
ct_s <- constraints(pd_s)
mg_s <- main_gain(pd_s)
dec_s <- decide(ct_s, mg_s, drop_random_for = character(0))
dec_s$base <- "current"

paired <- bind_rows(mutate(bind_rows(ct, mg), base = "refs_b1_w1"), mutate(bind_rows(ct_s, mg_s), base = "current")) |>
  mutate(across(c(mean, lo, hi), ~ round(.x, 2)))
write.table(paired, file.path(res_dir, "primer_bench_cand_paired.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
decision <- bind_rows(mutate(dec, base = "refs_b1_w1"), mutate(dec_aln_random, base = "refs_b1_w1"), dec_s)
write.table(decision, file.path(res_dir, "primer_bench_cand_decision.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

options(width = 250)
cat("\n== against dist (refs_b1_w1)\n")
print(as.data.frame(bind_rows(dec, dec_aln_random)[, c("rule", "cells", "min_n", "losses", "by_difference", "by_width", "gain_mean", "gain_lo", "gain", "passes", "chosen")]), row.names = FALSE, digits = 3)
cat("\n== against score (current)\n")
print(as.data.frame(dec_s[, c("rule", "cells", "min_n", "losses", "by_difference", "by_width", "gain_mean", "gain_lo", "gain", "passes")]), row.names = FALSE, digits = 3)
message(if (nrow(ok)) paste("chosen:", ok$rule[1]) else "no candidate passes against dist")
