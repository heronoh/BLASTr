testthat::test_that("extend_ties: only the cut sequences, until the tie ends", {
  skip_if_no_blast()
  seqs <- readLines(fs::path_package("BLASTr", "extdata", "seqs_test", ext = "txt"))
  # one subject per sequence: every tie reaches the last subject
  r <- parallel_blast(seqs, tmp_blast_db_path, num_alignments = 1, search_alignments = 1, total_cores = 1,
                      retry_times = 0, verbose = "silent")
  s <- blast_summary(r)
  testthat::expect_equal(sum(s$`At best truncated`, na.rm = TRUE), 5L)
  # mt_mode passed to parallel_blast() (it failed with any value up to 2026-12)
  e <- extend_ties(r, steps = c(2, 50), mt_mode = 1, verbose = "silent")
  se <- blast_summary(e)
  testthat::expect_equal(se$Sequence, s$Sequence)
  testthat::expect_false(any(se$`At best truncated`, na.rm = TRUE))
  # the sequence without hits is not searched again
  testthat::expect_equal(e$search_alignments[is.na(e$blast_rank)], 1L)
  testthat::expect_true(all(e$search_alignments[!is.na(e$blast_rank)] == 2L))
  log <- attr(e, "BLASTr_metadata")$extend_ties
  testthat::expect_equal(log$search_alignments, 2L)
  testthat::expect_equal(log$n_seqs, 5L)
  testthat::expect_equal(log$still_cut, 0L)
  # the same hits as a search of 2 subjects
  r2 <- parallel_blast(seqs, tmp_blast_db_path, num_alignments = 1, search_alignments = 2, total_cores = 1,
                       retry_times = 0, verbose = "silent")
  testthat::expect_equal(e$subject, r2$subject)
  testthat::expect_equal(se$`N hits`, blast_summary(r2)$`N hits`)
  # the settings stay those of the first search
  testthat::expect_equal(attr(e, "BLASTr_metadata")$search_alignments, 1L)
  testthat::expect_error(extend_ties(tibble::tibble(Sequence = "A")), class = "blastr_no_metadata_error")
})

testthat::test_that("extend_ties: log_dir passed to parallel_blast()", {
  skip_if_no_blast()
  withr::local_options(BLASTr.log_dir = NULL)
  withr::local_envvar(BLASTR_LOG_DIR = "")
  log_dir <- withr::local_tempdir()
  seqs <- readLines(fs::path_package("BLASTr", "extdata", "seqs_test", ext = "txt"))
  r <- parallel_blast(seqs, tmp_blast_db_path, num_alignments = 1, search_alignments = 1, total_cores = 1,
                      retry_times = 0, verbose = "silent", log_dir = log_dir)
  e <- extend_ties(r, steps = c(2, 50), verbose = "silent", log_dir = log_dir)
  lg <- read_blast_log(log_dir)
  testthat::expect_equal(lg$search_alignments, c(1L, 2L))
  testthat::expect_equal(lg$n_seqs, c(length(seqs), 5L))
})

testthat::test_that("extend_ties: settings missing from the metadata take the defaults of parallel_blast()", {
  skip_if_no_blast()
  seqs <- readLines(fs::path_package("BLASTr", "extdata", "seqs_test", ext = "txt"))
  r <- parallel_blast(seqs, tmp_blast_db_path, num_alignments = 1, search_alignments = 1, total_cores = 1,
                      retry_times = 0, verbose = "silent")
  full <- extend_ties(r, steps = 2, verbose = "silent")
  # metadata rebuilt from the settings of a run, as metabarcodeR does (no check_n, task or uninformative):
  # check_n = NULL reached check_hits() and failed ("differing number of rows") up to c90948d
  m <- attr(r, "BLASTr_metadata")
  attr(r, "BLASTr_metadata") <- m[c("search_alignments", "db_path", "num_alignments", "perc_id", "perc_qcov_hsp",
                                     "search_qcov_hsp", "check_tolerance", "rank_by", "blast_type", "total_cores")]
  e <- extend_ties(r, steps = 2, verbose = "silent")
  testthat::expect_equal(e$subject, full$subject)
  testthat::expect_equal(blast_summary(e)$`At best truncated`, blast_summary(full)$`At best truncated`)
  testthat::expect_equal(attr(e, "BLASTr_metadata")$extend_ties$still_cut, 0L)
})
