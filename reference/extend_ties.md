# Search again the sequences whose tie was cut

BLAST returns at most `search_alignments` subjects per sequence. When
the hits tied with the best one reach the last of them
(`At best truncated` in
[`blast_summary()`](https://heronoh.github.io/BLASTr/reference/blast_summary.md)),
more tied references may exist beyond the cut, and among the subjects
with the same score BLAST keeps the ones at the end of the database,
whatever their taxon. `extend_ties()` searches only those sequences
again, with more subjects (`steps`: 1,000 and then 5,000 by default),
each sequence until its tie ends before the last subject; the ones whose
tie still reaches the last subject of the largest step stay cut.

The searches use the settings and databases of the search of `x` (its
`BLASTr_metadata`, as returned by
[`parallel_blast()`](https://heronoh.github.io/BLASTr/reference/parallel_blast.md));
only the number of subjects changes. A setting missing from the metadata
(for example, when it was rebuilt from a store of results) takes the
default of
[`parallel_blast()`](https://heronoh.github.io/BLASTr/reference/parallel_blast.md).
Keep the database in RAM: these searches return many subjects per
sequence.

## Usage

``` r
extend_ties(
  x,
  steps = c(1000L, 5000L),
  total_cores = NULL,
  num_threads = NULL,
  batch_size = NULL,
  mt_mode = NULL,
  db_path = NULL,
  env_name = "blastr-blast-env",
  log_dir = NULL,
  verbose = c("progress", "silent", "cmd", "output", "full")
)
```

## Arguments

- x:

  Long results of
  [`parallel_blast()`](https://heronoh.github.io/BLASTr/reference/parallel_blast.md)
  (or of an earlier `extend_ties()`), with their `BLASTr_metadata`.

- steps:

  Numbers of subjects of the new searches, in increasing order. A
  sequence goes to the next step only while its tie reaches the last
  subject.

- total_cores:

  Number of threads in total. `NULL` (default) uses the ones of the
  search of `x`.

- num_threads, batch_size, mt_mode, env_name, verbose:

  Passed to
  [`parallel_blast()`](https://heronoh.github.io/BLASTr/reference/parallel_blast.md).

- db_path:

  Database(s) to search. `NULL` (default) uses the ones of the search of
  `x`.

- log_dir:

  Passed to
  [`parallel_blast()`](https://heronoh.github.io/BLASTr/reference/parallel_blast.md):
  each step is one search in the log, with its number of subjects
  (`search_alignments`). `NULL` (default) uses the option
  `BLASTr.log_dir` or the environment variable `BLASTR_LOG_DIR`, as
  [`parallel_blast()`](https://heronoh.github.io/BLASTr/reference/parallel_blast.md);
  the `log_dir` of the search of `x` is not reused.

## Value

`x` with the rows of the sequences searched again replaced by their last
search, and a column `search_alignments` at the end: the number of
subjects of the search each row comes from. A sequence whose tie was cut
is `"extended to <N>"` when its `search_alignments` is larger than the
one of the first search and `At best truncated` is `FALSE`, and still
`"cut at <N>"` when `At best truncated` is `TRUE` (see
[`blast_summary()`](https://heronoh.github.io/BLASTr/reference/blast_summary.md),
which reads that column). The `BLASTr_metadata` keeps the settings of
the first search, the counts of
[`blast_summary()`](https://heronoh.github.io/BLASTr/reference/blast_summary.md)
of the new searches and, in `extend_ties`, one row per step
(`search_alignments`, `n_seqs`, `elapsed_s`, `cpu_s`, `still_cut`).

## See also

Other result functions:
[`as_blast_long()`](https://heronoh.github.io/BLASTr/reference/as_blast_long.md),
[`blast_lca()`](https://heronoh.github.io/BLASTr/reference/blast_lca.md),
[`blast_summary()`](https://heronoh.github.io/BLASTr/reference/blast_summary.md),
[`check_hits()`](https://heronoh.github.io/BLASTr/reference/check_hits.md),
[`similarity_score()`](https://heronoh.github.io/BLASTr/reference/similarity_score.md),
[`uninformative_references()`](https://heronoh.github.io/BLASTr/reference/uninformative_references.md)

## Examples

``` r
# needs BLAST+ (see install_dependencies())
if (has_blast()) {
  fasta <- system.file("extdata", "minimal_db_blast.fasta", package = "BLASTr")
  db <- file.path(tempdir(), "minimal_db_blast")
  make_blast_db(fasta, db_path = db)
  seqs <- readLines(system.file("extdata", "seqs_test.txt", package = "BLASTr"))
  res <- parallel_blast(seqs, db, num_alignments = 1, search_alignments = 1)
  ext <- extend_ties(res, steps = c(2, 5))
  blast_summary(ext)[, c("Sequence", "N hits at best", "At best truncated")]
}
```
