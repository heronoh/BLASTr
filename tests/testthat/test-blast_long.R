hits_df <- function() {
  data.frame(
    query = c("s1", "s1", "s1", "s2"),
    blast_rank = c(1L, 2L, 3L, 1L),
    subject = c("A", "B", "C", "D"),
    `subject header` = c("a", "b", "c", "d"),
    staxid = c("1", "2", "1", "3"),
    identity = c(99, 100, 100, 97),
    qcovhsp = c(100, 100, 100, 90),
    bitscore = c(500, 480, 480, 300),
    check.names = FALSE
  )
}

testthat::test_that("blast_long ranks hits, marks ties and keeps sequences without hits", {
  h <- hits_df()
  h$`Similarity score` <- similarity_score(h$identity, h$qcovhsp)
  long <- blast_long(h, c("s1", "s2", "s3"), c("AAA", "CCC", "GGG"), num_alignments = 10L)
  testthat::expect_equal(names(long), long_cols)
  testthat::expect_equal(long$Sequence, c("AAA", "AAA", "AAA", "CCC", "GGG"))
  testthat::expect_equal(long$subject, c("B", "C", "A", "D", NA))
  testthat::expect_equal(long$rank, c(1L, 1L, 3L, 1L, NA))
  testthat::expect_equal(long$tie, c(TRUE, TRUE, FALSE, FALSE, NA))
  testthat::expect_equal(long$at_best, c(TRUE, TRUE, FALSE, TRUE, NA))
  testthat::expect_equal(long$blast_rank, c(2L, 3L, 1L, 1L, NA))
  testthat::expect_true(all(is.na(long$low_qcov)))
  long <- blast_long(h, c("s1", "s2", "s3"), c("AAA", "CCC", "GGG"), perc_qcov_hsp = 95)
  testthat::expect_equal(long$low_qcov, c(FALSE, FALSE, FALSE, TRUE, NA))
  testthat::expect_equal(blast_summary(long)$`Best low qcov`, c(FALSE, TRUE, NA))
})

testthat::test_that("blast_long keeps all hits at best beyond num_alignments", {
  h <- hits_df()
  long <- blast_long(h, c("s1", "s2"), c("AAA", "CCC"), num_alignments = 1L)
  testthat::expect_equal(long$subject, c("B", "C", "D"))
})

testthat::test_that("blast_summary, wide and as_blast_long agree", {
  h <- hits_df()
  long <- blast_long(h, c("s1", "s2", "s3"), c("AAA", "CCC", "GGG"))
  s <- blast_summary(long, search_alignments = 50L)
  testthat::expect_equal(s$Sequence, c("AAA", "CCC", "GGG"))
  testthat::expect_equal(s$`N hits`, c(3L, 1L, 0L))
  testthat::expect_equal(s$`Check ID`, c("check ID", "best ID", NA))
  testthat::expect_equal(s$`Taxids at best`, c("2;1", "3", NA))
  wide <- widen_blast_hits(long, s, 2L)
  testthat::expect_equal(wide$`1_subject`, c("B", "D", NA))
  testthat::expect_equal(wide$`1_blast_rank`, c(2L, 1L, NA))
  back <- as_blast_long(wide)
  testthat::expect_equal(back$subject, c("B", "C", "D", NA))
  testthat::expect_equal(back$blast_rank, c(2L, 3L, 1L, NA))
})

testthat::test_that("as_blast_long reads old wide results (k_indentity, BLAST order)", {
  wide <- data.frame(
    Sequence = c("AAA", "CCC"),
    `1_subject` = c("A", NA), `1_indentity` = c(99, NA), `1_qcovhsp` = c(100, NA), `1_staxid` = c("1", NA),
    `2_subject` = c("B", NA), `2_indentity` = c(100, NA), `2_qcovhsp` = c(100, NA), `2_staxid` = c("2", NA),
    check.names = FALSE
  )
  long <- as_blast_long(wide)
  testthat::expect_equal(long$subject, c("B", "A", NA))
  testthat::expect_equal(long$blast_rank, c(2L, 1L, NA))
  testthat::expect_equal(long$rank, c(1L, 2L, NA))
  testthat::expect_equal(blast_summary(long)$`N hits`, c(2L, 0L))
})

testthat::test_that("blast_cmd_line hides the sequences and quotes arguments", {
  cmd <- blast_cmd_line("blastn", c("-db", "/x/core_nt", "-outfmt", "6 qaccver saccver"), 32L)
  testthat::expect_equal(
    cmd,
    "blastn -db /x/core_nt -outfmt '6 qaccver saccver' -query <batch.fasta> -out <batch.tsv> -num_threads 32"
  )
})

testthat::test_that("blast_summary counts all the subjects of the search, kept in the metadata", {
  h <- data.frame(
    query = "q1", blast_rank = 1:30, subject = paste0("S", 1:30), `subject header` = "x",
    staxid = as.character(c(1, 1, 2:29)), identity = seq(100, 85.5, by = -0.5), qcovhsp = 100,
    bitscore = 300:271, check.names = FALSE
  )
  h$`Similarity score` <- similarity_score(h$identity, h$qcovhsp)
  long <- blast_long(h, "q1", "ACGT", num_alignments = 10L)
  testthat::expect_equal(sum(!is.na(long$blast_rank)), 10L)
  # without the counts of the search: the rows of x
  testthat::expect_equal(blast_summary(long)$`N hits`, 10L)
  full <- blast_summary(blast_long(h, "q1", "ACGT", num_alignments = Inf))
  attr(long, "BLASTr_metadata") <- list(rank_by = "similarity", hit_counts = full[, c("Sequence", hit_count_cols)])
  s <- blast_summary(long)
  testthat::expect_equal(s$`N hits`, 30L)
  testthat::expect_equal(s$`N taxids`, 29L)
  testthat::expect_equal(s$`N hits same taxid as 1st`, 2L)
  testthat::expect_equal(s$`Check ID`, "best ID")
  # another rank_by: the counts that depend on the ranking come from the rows
  testthat::expect_equal(blast_summary(long, rank_by = "bitscore")$`N hits`, 30L)
  # flagged again with another table: the counts of the search no longer apply
  re <- as_blast_long(long, uninformative = uninformative_references())
  testthat::expect_null(attr(re, "BLASTr_metadata")$hit_counts)
})

testthat::test_that("as_blast_long ranks again the hits of two searches put together (given a table, even empty)", {
  # metabarcodeR joins the hits of the main database and of an extension database (SILVA...) and ranks them again
  # this way, with blast_rank as the key of each row (1e6 x database + rank)
  one_search <- function(subject, identity, taxid) {
    h <- data.frame(
      query = "s1", blast_rank = seq_along(subject), subject = subject, `subject header` = tolower(subject),
      staxid = taxid, identity = identity, qcovhsp = 100, bitscore = 500 - seq_along(subject), check.names = FALSE
    )
    h$`Similarity score` <- similarity_score(h$identity, h$qcovhsp)
    blast_long(h, "s1", "ACGT", num_alignments = 10L)
  }
  x <- dplyr::bind_rows(
    one_search(c("M1", "M2", "M3"), c(97, 96, 95), c("1", "2", "3")),
    one_search(c("X1", "X2"), c(99, 97), c("4", "1"))
  )
  x$blast_rank <- c(1, 2, 3, 1e6 + 1, 1e6 + 2)
  # without a table, a long result comes back as it is
  testthat::expect_equal(as_blast_long(x)$rank, c(1L, 2L, 3L, 1L, 2L))
  y <- as_blast_long(x, uninformative = uninformative_references()[0, ])
  testthat::expect_equal(y$subject, c("X1", "M1", "X2", "M2", "M3"))
  testthat::expect_equal(y$rank, c(1L, 2L, 2L, 4L, 5L))
  testthat::expect_equal(y$tie, c(FALSE, TRUE, TRUE, FALSE, FALSE))
  testthat::expect_equal(y$at_best, c(TRUE, FALSE, FALSE, FALSE, FALSE))
  testthat::expect_true(all(y$informative))
  testthat::expect_equal(y$blast_rank, c(1e6 + 1, 1, 1e6 + 2, 2, 3))
  testthat::expect_equal(blast_summary(y)$`N hits`, 5L)
})
