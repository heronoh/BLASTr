#' @title Search again the sequences whose tie was cut
#'
#' @description
#' BLAST returns at most `search_alignments` subjects per sequence. When the
#' hits tied with the best one reach the last of them (`At best truncated` in
#' [blast_summary()]), more tied references may exist beyond the cut, and
#' among the subjects with the same score BLAST keeps the ones at the end of
#' the database, whatever their taxon. `extend_ties()` searches only those
#' sequences again, with more subjects (`steps`: 1,000 and then 5,000 by
#' default), each sequence until its tie ends before the last subject; the
#' ones whose tie still reaches the last subject of the largest step stay cut.
#'
#' The searches use the settings and databases of the search of `x` (its
#' `BLASTr_metadata`, as returned by [parallel_blast()]); only the number of
#' subjects changes. A setting missing from the metadata (for example, when
#' it was rebuilt from a store of results) takes the default of
#' [parallel_blast()]. Keep the database in RAM: these searches return many
#' subjects per sequence.
#'
#' @param x Long results of [parallel_blast()] (or of an earlier
#'   `extend_ties()`), with their `BLASTr_metadata`.
#' @param steps Numbers of subjects of the new searches, in increasing order.
#'   A sequence goes to the next step only while its tie reaches the last
#'   subject.
#' @param total_cores Number of threads in total. `NULL` (default) uses the
#'   ones of the search of `x`.
#' @param num_threads,batch_size,mt_mode,env_name,verbose Passed to
#'   [parallel_blast()].
#' @param log_dir Passed to [parallel_blast()]: each step is one search in
#'   the log, with its number of subjects (`search_alignments`). `NULL`
#'   (default) uses the option `BLASTr.log_dir` or the environment variable
#'   `BLASTR_LOG_DIR`, as [parallel_blast()]; the `log_dir` of the search of
#'   `x` is not reused.
#' @param db_path Database(s) to search. `NULL` (default) uses the ones of
#'   the search of `x`.
#'
#' @returns `x` with the rows of the sequences searched again replaced by
#'   their last search, and a column `search_alignments` at the end: the
#'   number of subjects of the search each row comes from. A sequence whose
#'   tie was cut is `"extended to <N>"` when its `search_alignments` is larger
#'   than the one of the first search and `At best truncated` is `FALSE`, and
#'   still `"cut at <N>"` when `At best truncated` is `TRUE` (see
#'   [blast_summary()], which reads that column). The `BLASTr_metadata` keeps
#'   the settings of the first search, the counts of [blast_summary()] of the
#'   new searches and, in `extend_ties`, one row per step (`search_alignments`,
#'   `n_seqs`, `elapsed_s`, `cpu_s`, `still_cut`).
#'
#' @examples
#' # needs BLAST+ (see install_dependencies())
#' if (has_blast()) {
#'   fasta <- system.file("extdata", "minimal_db_blast.fasta", package = "BLASTr")
#'   db <- file.path(tempdir(), "minimal_db_blast")
#'   make_blast_db(fasta, db_path = db)
#'   seqs <- readLines(system.file("extdata", "seqs_test.txt", package = "BLASTr"))
#'   res <- parallel_blast(seqs, db, num_alignments = 1, search_alignments = 1)
#'   ext <- extend_ties(res, steps = c(2, 5))
#'   blast_summary(ext)[, c("Sequence", "N hits at best", "At best truncated")]
#' }
#'
#' @family result functions
#' @export
extend_ties <- function(x, steps = c(1000L, 5000L), total_cores = NULL, num_threads = NULL, batch_size = NULL,
                        mt_mode = NULL, db_path = NULL, env_name = "blastr-blast-env", log_dir = NULL,
                        verbose = c("progress", "silent", "cmd", "output", "full")) {
  verbose <- rlang::arg_match(verbose)
  meta <- attr(x, "BLASTr_metadata")
  if (is.null(meta) || is.null(meta$search_alignments) || is.null(meta$db_path)) {
    cli::cli_abort(
      c(
        `x` = "{.arg x} has no search settings ({.field BLASTr_metadata}).",
        `i` = "Use the results of {.fun parallel_blast}."
      ),
      class = "blastr_no_metadata_error"
    )
  }
  steps <- sort(unique(as.integer(steps)))
  if (!length(steps) || anyNA(steps) || any(steps < 1L)) {
    cli::cli_abort(c(`x` = "{.arg steps} must be positive numbers of subjects."))
  }
  x <- as_blast_long(x)
  if (is.null(x[["search_alignments"]])) x$search_alignments <- as.integer(meta$search_alignments)
  if (is.null(db_path)) db_path <- meta$db_path
  if (is.null(total_cores)) total_cores <- if (is.null(meta$total_cores)) 1L else meta$total_cores
  cut_seqs <- function(x) {
    w <- x$at_best %in% TRUE & !is.na(x$blast_rank) & x$blast_rank >= x$search_alignments
    unique(x$Sequence[w])
  }
  # the settings of the search of x; one missing from the metadata (NULL, empty or NA) takes the default of
  # parallel_blast() instead of reaching it as NULL (check_n = NULL failed in check_hits(), up to c90948d).
  # `uninformative` = NULL in the metadata means no table and is kept; absent, the default table.
  given <- function(v) !is.null(v) && length(v) > 0L && !all(is.na(v))
  settings <- meta[intersect(c("num_alignments", "perc_id", "perc_qcov_hsp", "search_qcov_hsp", "check_n",
                               "check_tolerance", "rank_by", "task", "blast_type"), names(meta))]
  settings <- settings[vapply(settings, given, logical(1L))]
  if ("uninformative" %in% names(meta)) settings["uninformative"] <- list(meta$uninformative)
  log <- list()
  q <- cut_seqs(x)
  for (s in steps) {
    q <- q[x$search_alignments[match(q, x$Sequence)] < s]
    if (!length(q)) break
    if (!identical(verbose, "silent")) {
      cli::cli_inform(c(`i` = "{.fun extend_ties}: {length(q)} sequence{?s} with the tie cut; searching {s} subjects."))
    }
    r <- do.call(parallel_blast, c(
      list(q,
        db_path = db_path, total_cores = total_cores, num_threads = num_threads, batch_size = batch_size,
        mt_mode = mt_mode, search_alignments = s, env_name = env_name, log_dir = log_dir, verbose = verbose
      ),
      settings
    ))
    rm <- attr(r, "BLASTr_metadata")
    r$search_alignments <- s
    order0 <- unique(x$Sequence)
    x <- dplyr::bind_rows(x[!x$Sequence %in% q, , drop = FALSE], r)
    x <- x[order(match(x$Sequence, order0)), , drop = FALSE]
    if (is.data.frame(meta$hit_counts) && is.data.frame(rm$hit_counts)) {
      keep <- !meta$hit_counts$Sequence %in% q
      meta$hit_counts <- dplyr::bind_rows(meta$hit_counts[keep, , drop = FALSE], rm$hit_counts)
    }
    q <- cut_seqs(x[x$Sequence %in% q, , drop = FALSE])
    num <- function(v) if (is.null(v)) NA_real_ else as.numeric(v)
    log[[length(log) + 1L]] <- tibble::tibble(
      search_alignments = s, n_seqs = length(unique(r$Sequence)), elapsed_s = num(rm$elapsed_s),
      cpu_s = num(rm$cpu_s), still_cut = length(q)
    )
  }
  meta$extend_ties <- dplyr::bind_rows(meta$extend_ties, log)
  x <- tibble::as_tibble(x)
  attr(x, "BLASTr_metadata") <- meta
  x
}
