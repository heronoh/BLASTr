# Check that the result of each query does not depend on which other queries
# are in the run (hub 2026-11-28-0104 and -0109--BLASTr): the runs of 29_ on the
# first TEST_N queries (written under TEST_DIR) against the full runs, query by
# query, in every design, coverage level, scenario and rule. Run it before
# reading 30_. Prints the rows compared and the rows that differ; stops if any.
# Run from repo root:
#   TEST_N=300 TEST_DIR=<dir> Rscript dev/benchmark/R/29_primer_bench_candidate_rules.R
#   TEST_DIR=<dir> Rscript dev/benchmark/R/31_invariance_check.R
suppressPackageStartupMessages(library(dplyr))
full_dir <- Sys.getenv("FULL_DIR", "dev/benchmark/results/primer_bench")
test_dir <- Sys.getenv("TEST_DIR")
stopifnot(nzchar(test_dir), dir.exists(test_dir))
files <- list.files(test_dir, "^rules_res_cand_.*[.]rds$")
stopifnot(length(files) >= 1L, all(file.exists(file.path(full_dir, files))))
keys <- c("qid", "rule", "scenario", "design", "coverage")
fields <- c("rank", "species", "genus", "n_tied", "score_tied")
res <- lapply(files, function(f) {
  a <- readRDS(file.path(test_dir, f))
  o <- readRDS(file.path(full_dir, f))
  o <- o[o$qid <= max(a$qid), ]
  j <- full_join(a[, c(keys, fields)], o[, c(keys, fields)], by = keys, suffix = c(".test", ".full"))
  same <- Reduce(`&`, lapply(fields, function(k) mapply(identical, j[[paste0(k, ".test")]], j[[paste0(k, ".full")]])))
  data.frame(file = f, rows = nrow(j), differ = sum(!same))
})
res <- do.call(rbind, res)
# the random design below coverage 1 draws which hits are cut over all the rows
# of the run (as 27_), so a smaller run gets other draws: not comparable here;
# the scenario and rule code it runs is the one checked in the other files;
# with RANDOM_DRAW=query (draws per query, 29_) they are comparable
res$comparable <- !grepl("^rules_res_cand_random_0", res$file) | Sys.getenv("RANDOM_DRAW") == "query"
print(res, row.names = FALSE)
if (any(res$differ[res$comparable] > 0)) stop("results depend on the set of queries")
message("invariant: ", sum(res$rows), " rows, 0 differences")
