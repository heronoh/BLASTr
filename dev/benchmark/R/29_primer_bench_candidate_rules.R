# Multi-marker benchmark of the candidate tie rules (hub 2026-11-28-0013,
# -0017, -0018 and -0027--BLASTr), with references that cover only part of the
# query, in three designs:
#   random   each hit, with probability 1/2, loses the query bases beyond a
#            coverage c, from one end chosen at random (as 27_, same seed 27);
#   genus    every hit of the true genus loses them, from one end drawn once
#            per query (seed 29): the references of a group shorter than the
#            amplicon, as in the Cyphocharax case;
#   species  every hit of the true species loses them, one end per query
#            (seed 29): a species with short references only (species in the
#            database; scenario "out" not run, it has no such hit).
# Rules (short names of the hub): current = score, refs_b1_w1 = dist,
# refs_b1_w0 = dist-aln, refs_b1_w0_m1 = dist-aln+1, folga1..folga3 = folga
# with gaps of 1 to 3 bases (see tie_rules_lib.R). Every rule runs in every
# design: the scenario "out" of 15_ to 27_ removed, from each query, the hits
# of every species that is the true species of some query (`%in%` over all
# of them), not only of its own; fixed here and there (2026-11-28), so the
# random design is the corrected 27_ (and, at coverage 1, the corrected 19_).
# Coverage 1, 0.97, 0.9, 0.8 (random); 0.97, 0.9, 0.8 (genus, species).
# Per-query results: results/primer_bench/rules_res_cand_<design>_<c>.rds.
# Decision by the fixed criterion: 30_candidate_rules_decision.R.
# MAX_PROC: parallel processes (default 4, the limit while the analyses run).
# TEST_N / TEST_DIR: a quick check on the first queries, with every rule in
# every design, written under TEST_DIR.
# Run from repo root:
#   nohup nice -n 5 Rscript dev/benchmark/R/29_primer_bench_candidate_rules.R \
#     > dev/benchmark/results/primer_bench_candidates.log 2>&1 &
suppressMessages(devtools::load_all(".", quiet = TRUE))
suppressPackageStartupMessages(library(dplyr))
source("dev/benchmark/R/tie_rules_lib.R")
print(utils::sessionInfo())

out_dir <- "dev/benchmark/results/primer_bench"
tax_db <- path.expand("~/.cache/R/BLASTr/taxonomy/taxonomy_2026-11-12.sqlite") # taxonomy of core_nt_nov26
old_rules <- c("current", "refs_b1_w1", "refs_b1_w0")
new_rules <- c("refs_b1_w0_m1", "folga1", "folga2", "folga3")
max_proc <- as.integer(Sys.getenv("MAX_PROC", "4"))

b <- bench_truth(readRDS(file.path(out_dir, "queries.rds")))
test_n <- as.integer(Sys.getenv("TEST_N", "0"))
if (test_n > 0) {
  b$truth <- b$truth[seq_len(test_n), ]
  b$qq <- b$qq[b$qq$seq %in% b$truth$seq, ]
  out_dir_w <- Sys.getenv("TEST_DIR")
  stopifnot(dir.exists(out_dir_w))
} else {
  out_dir_w <- out_dir
}
# robustness check (hub 2026-11-28-0219--BLASTr): RANDOM_DRAW=query draws the
# cuts of the random design with a seed per query, so a query's cuts do not
# depend on the rest of the run; CAND_DIR: where to write; DESIGNS: which
# designs to run (comma-separated)
random_draw <- Sys.getenv("RANDOM_DRAW", "rows")
if (nzchar(Sys.getenv("CAND_DIR"))) out_dir_w <- Sys.getenv("CAND_DIR")
designs <- strsplit(Sys.getenv("DESIGNS", "random,genus,species"), ",")[[1]]
truth <- b$truth
raw <- readRDS(file.path(out_dir, "hits.rds"))
raw <- raw[raw$Sequence %in% truth$seq, ]
num <- c("pident", "length", "nident", "qstart", "qend", "qlen", "qcovhsp", "bitscore")
raw[num] <- lapply(raw[num], as.numeric)
raw$staxid <- trimws(sub(";.*", "", as.character(raw$staxid)))
tax <- suppressWarnings(get_tax(unique(raw$staxid), taxonomy_db = tax_db))
prepped <- prep_hits(raw, match(raw$Sequence, truth$seq), tax, truth$species)
rm(raw)

# The hits in `cut` keep only the query region lo..hi (the end in `right` cut
# at a coverage c of the query); differences (`states`), nident, length,
# identity, qcovhsp and distances recomputed on what is left (as in 27_).
truncate_mask <- function(s, c, cut, right) {
  keep_len <- floor(c * s$qlen)
  lo <- ifelse(cut & !right, s$qlen - keep_len + 1, 1)
  hi <- ifelse(cut & right, keep_len, s$qlen)
  nq0 <- pmax(s$qstart, lo)
  nq1 <- pmin(s$qend, hi)
  ok <- nq1 >= nq0
  s <- s[ok, ]
  nq0 <- nq0[ok]
  nq1 <- nq1[ok]
  i <- which(nq0 > s$qstart | nq1 < s$qend)
  if (length(i)) {
    st <- mapply(function(v, a, z) {
      if (!length(v)) return(v)
      nm <- names(v)
      p <- as.integer(substring(nm, 2L))
      v[ifelse(startsWith(nm, "i"), p > a & p <= z, p >= a & p <= z)]
    }, s$states[i], nq0[i], nq1[i], SIMPLIFY = FALSE, USE.NAMES = FALSE)
    n_sub <- vapply(st, function(v) sum(startsWith(names(v), "p")), numeric(1L))
    n_ins <- vapply(st, function(v) sum(nchar(v[startsWith(names(v), "i")])), numeric(1L))
    span <- nq1[i] - nq0[i] + 1
    s$states[i] <- st
    s$nident[i] <- span - n_sub
    s$length[i] <- span + n_ins
    s$qstart[i] <- nq0[i]
    s$qend[i] <- nq1[i]
    s$pident[i] <- 100 * s$nident[i] / s$length[i]
    s$qcovhsp[i] <- round(100 * span / s$qlen[i])
    s$d_aln[i] <- s$length[i] - s$nident[i]
    s$d_cov[i] <- s$d_aln[i] + (s$qlen[i] - span)
    s$diffs[i] <- list(NULL)
  }
  s
}
truncate_design <- function(s, design, c) {
  if (c >= 1) return(s)
  if (design == "random" && random_draw == "query") {
    cut <- right <- logical(nrow(s))
    for (rows in split(seq_len(nrow(s)), s$qid)) {
      set.seed(27e5 + s$qid[rows[1L]])
      u <- stats::runif(2L * length(rows))
      cut[rows] <- u[seq_along(rows)] < 0.5
      right[rows] <- u[length(rows) + seq_along(rows)] < 0.5
    }
  } else if (design == "random") {
    set.seed(27)
    cut <- stats::runif(nrow(s)) < 0.5
    right <- stats::runif(nrow(s)) < 0.5
  } else {
    set.seed(29)
    right_q <- stats::runif(nrow(truth)) < 0.5
    right <- right_q[s$qid]
    cut <- if (design == "genus") (s$genus == truth$genus[s$qid]) %in% TRUE else (s$species == s$true_species) %in% TRUE
  }
  truncate_mask(s, c, cut, right)
}

jobs <- rbind(
  data.frame(design = "random", cv = c(1, 0.97, 0.9, 0.8)),
  data.frame(design = "genus", cv = c(0.97, 0.9, 0.8)),
  data.frame(design = "species", cv = c(0.97, 0.9, 0.8))
)
jobs <- jobs[jobs$design %in% designs, ]
one <- function(k) {
  design <- jobs$design[k]
  cv <- jobs$cv[k]
  f <- file.path(out_dir_w, sprintf("rules_res_cand_%s_%s.rds", design, cv))
  if (file.exists(f)) return(readRDS(f))
  rules <- c(old_rules, new_rules)
  s <- truncate_design(prepped, design, cv)
  twin <- unique(s$qid[(s$species == s$true_species) %in% TRUE & s$nident == s$qlen & s$length == s$qlen])
  runs <- list()
  for (sc in if (design == "species") "in" else c("in", "out")) {
    h <- s
    if (sc == "out") h <- h[!((h$species == h$true_species) %in% TRUE), ]
    h <- default_setting(h)
    r <- run_rules(h, tax, tax_db, which = rules, limit = 100L)
    r$scenario <- sc
    runs[[sc]] <- merge(r, best_score(h), by = "qid", all.x = TRUE)
  }
  runs$in_noident <- runs[["in"]][!runs[["in"]]$qid %in% twin, ]
  runs$in_noident$scenario <- "in_noident"
  x <- do.call(rbind, runs)
  x$design <- design
  x$coverage <- cv
  saveRDS(x, f)
  message(format(Sys.time()), " ", design, " ", cv, " done")
  x
}
all <- parallel::mclapply(seq_len(nrow(jobs)), one, mc.cores = max_proc, mc.preschedule = FALSE)
bad <- vapply(all, inherits, logical(1L), "try-error")
if (any(bad)) stop("failed jobs: ", paste(which(bad), collapse = ", "), "\n", all[bad][[1L]])
message("finished")
