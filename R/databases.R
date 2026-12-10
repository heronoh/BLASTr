#' @title BLAST databases of the NCBI
#'
#' @description
#' `list_ncbi_blast_dbs()` lists the preformatted BLAST databases the NCBI
#' publishes (<https://ftp.ncbi.nlm.nih.gov/blast/db/>), with their size and
#' date. `download_blast_db()` downloads one of them (e.g. `"core_nt"`,
#' `"16S_ribosomal_RNA"`, `"ITS_eukaryote_sequences"`), checks the md5 of each
#' file, unpacks it and returns the path to give to [parallel_blast()].
#'
#' The database goes to `<dir>/<db>_<date>/` (the NCBI date of the
#' database), so a newer release does not overwrite the one older results
#' were searched against. An interrupted download is resumed: files already
#' unpacked (with a matching md5) are not downloaded again. With
#' `taxonomy = TRUE`, the taxonomy database of [get_tax()] matching the date
#' of the BLAST database is built too, so the identifications can be made
#' offline.
#'
#' `core_nt` has about 300 GB unpacked (and is downloaded in volumes of a few
#' GB, unpacked one at a time); see `list_ncbi_blast_dbs()` for the sizes.
#'
#' @param db Name of the database, as in `list_ncbi_blast_dbs()$db`.
#' @param dir Directory where the database directory is created.
#' @param taxdb Also download `taxdb` (scientific names of the taxids, used by
#'   BLAST in `sscinames`) into the same directory.
#' @param taxonomy Build the local taxonomy database of [get_tax()] for the
#'   date of this database (kept in the BLASTr cache).
#' @param keep_archives Keep the `.tar.gz` files after unpacking.
#' @param check_space Stop when the disk does not have room for the
#'   unpacked database plus one archive.
#'
#' @returns `list_ncbi_blast_dbs()`: a tibble with `db`, `type`
#'   (`"nucl"`/`"prot"`), `description`, `n_seqs`, `n_letters`, `n_volumes`,
#'   `size_gb` (unpacked), `download_gb` and `last_updated`.
#'   `download_blast_db()`: the path of the database (directory and name, as
#'   `db_path` of [parallel_blast()]), invisibly.
#'
#' @examples
#' \donttest{
#' # needs internet
#' if (requireNamespace("curl", quietly = TRUE) && curl::has_internet()) {
#'   dbs <- list_ncbi_blast_dbs()
#'   dbs[dbs$download_gb < 1, c("db", "type", "description", "download_gb")]
#' }
#' }
#' \dontrun{
#' # downloads the database and the taxonomy of the same date
#' db <- download_blast_db("16S_ribosomal_RNA", dir = "~/blast_databases")
#' parallel_blast(seqs, db_path = db, total_cores = 8)
#' }
#'
#' @family database functions
#' @name ncbi_blast_dbs
NULL

ncbi_blast_url <- "https://ftp.ncbi.nlm.nih.gov/blast/db/"

#' @rdname ncbi_blast_dbs
#' @export
list_ncbi_blast_dbs <- function() {
  js <- read_json_url(paste0(ncbi_blast_url, "blastdb-metadata-1-1.json"))
  num <- function(x, k) vapply(x, function(e) as.numeric(null_to(e[[k]], NA_real_)), numeric(1L))
  chr <- function(x, k) vapply(x, function(e) as.character(null_to(e[[k]], NA_character_)), character(1L))
  out <- tibble::tibble(
    db = chr(js, "dbname"),
    type = ifelse(chr(js, "dbtype") == "Protein", "prot", "nucl"),
    description = chr(js, "description"),
    n_seqs = num(js, "number-of-sequences"),
    n_letters = num(js, "number-of-letters"),
    n_volumes = as.integer(num(js, "number-of-volumes")),
    size_gb = round(num(js, "bytes-total") / 1e9, 2),
    download_gb = round(num(js, "bytes-total-compressed") / 1e9, 2),
    last_updated = as.Date(substr(chr(js, "last-updated"), 1L, 10L))
  )
  out[order(out$type, out$db), ]
}

#' @rdname ncbi_blast_dbs
#' @export
download_blast_db <- function(
  db = "core_nt",
  dir,
  taxdb = TRUE,
  taxonomy = TRUE,
  keep_archives = FALSE,
  check_space = TRUE
) {
  rlang::check_required(dir)
  dbs <- list_ncbi_blast_dbs()
  if (!db %in% dbs$db) {
    cli::cli_abort(c(`x` = "{.val {db}} is not a BLAST database of the NCBI.", `i` = "See {.fun list_ncbi_blast_dbs}."))
  }
  meta_url <- sprintf("%s%s-%s-metadata.json", ncbi_blast_url, db, dbs$type[dbs$db == db])
  meta <- read_json_url(meta_url)
  date <- substr(meta[["last-updated"]], 1L, 10L)
  out_dir <- fs::path(dir, paste0(db, "_", date))
  fs::dir_create(out_dir)
  db_path <- fs::path(out_dir, db)
  files <- sub("^ftp://", "https://", unlist(meta$files))
  if (isTRUE(taxdb)) files <- c(files, paste0(ncbi_blast_url, "taxdb.tar.gz"))

  done_file <- fs::path(out_dir, "BLASTr_download.tsv")
  done <- if (fs::file_exists(done_file)) utils::read.delim(done_file, colClasses = "character") else data.frame(file = character(0L), md5 = character(0L))
  todo <- files[!basename(files) %in% done$file]

  if (isTRUE(check_space) && length(todo) > 0L) {
    need <- as.numeric(meta[["bytes-total"]]) * length(todo) / length(files) +
      as.numeric(meta[["bytes-total-compressed"]]) / max(1L, length(unlist(meta$files)))
    free <- disk_free(out_dir)
    if (!is.na(free) && free < need) {
      cli::cli_abort(c(
        `x` = "Not enough disk in {.path {out_dir}}: {round(free / 1e9, 1)} GB free, {round(need / 1e9, 1)} GB needed.",
        `i` = "Free space or choose another {.arg dir} (or {.code check_space = FALSE})."
      ))
    }
  }
  cli::cli_inform(c(`i` = "{.val {db}} of {date}: {length(files)} file{?s}, {length(todo)} to download, into {.path {out_dir}}."))
  for (u in todo) {
    md5 <- sub("\\s.*$", "", trimws(read_text_url(paste0(u, ".md5"))[1L]))
    tar <- fs::path(out_dir, basename(u))
    if (!fs::file_exists(tar) || unname(tools::md5sum(tar)) != md5) {
      download_checked(u, tar, md5)
    }
    utils::untar(tar, exdir = out_dir)
    if (!isTRUE(keep_archives)) fs::file_delete(tar)
    done <- rbind(done, data.frame(file = basename(u), md5 = md5))
    utils::write.table(done, done_file, sep = "\t", quote = FALSE, row.names = FALSE)
    cli::cli_inform(c(`v` = "{basename(u)} ({nrow(done)}/{length(files)})"))
  }
  writeLines(read_text_url(meta_url), fs::path(out_dir, paste0(db, "-metadata.json")))
  if (isTRUE(taxonomy)) resolve_taxonomy_db(db_dates = date, download = TRUE)
  cli::cli_inform(c(`v` = "BLAST database ready: {.path {db_path}}"))
  invisible(as.character(db_path))
}

#' @title UNITE and SILVA as BLAST databases
#'
#' @description
#' Download the reference databases UNITE (ITS of fungi and other
#' eukaryotes) and SILVA (SSU rRNA, 16S/18S) and format them as BLAST
#' databases that work like the ones of the NCBI in BLASTr: each sequence has
#' an NCBI taxid (so [get_tax()], [blast_lca()] and the summaries work), its
#' accession as the subject id, and the NCBI name of its taxid as the
#' subject header.
#'
#' The taxid comes from the classification curated by UNITE or SILVA (rules
#' in [reference_taxids()]):
#' * `make_unite_db()`: the UNITE "general FASTA release" (representative and
#'   reference sequences of the species hypotheses, SH), for all eukaryotes or
#'   only fungi. The taxid is that of the species when it has a formal name,
#'   else that of the deepest level of the UNITE classification found in the
#'   NCBI taxonomy (the genus, the family...).
#' * `make_silva_db()`: SILVA SSU Ref NR99, with RNA converted to DNA. The
#'   SILVA path is curated down to the genus, but the organism of the record
#'   is not (often "uncultured bacterium", sometimes the host): the taxid is
#'   that of the species when the organism is a species of the genus of the
#'   path (for chloroplasts and mitochondria, the owner of the organelle),
#'   else that of the deepest name of the path found in the NCBI taxonomy.
#'
#' The table `<name>_taxids.tsv`, next to the database, records for each
#' sequence the taxid, its NCBI name and rank, the rule that gave it, the
#' name it was found by, and the UNITE or SILVA classification.
#'
#' Both databases are licensed under CC BY 4.0: cite the release (the DOI is
#' printed and kept in `<name>_source.txt`).
#'
#' @param dir Directory where the database directory is created.
#' @param set UNITE: `"eukaryotes"` (all eukaryotes) or `"fungi"`.
#' @param doi UNITE: the DOI of a general FASTA release (e.g.
#'   `"10.15156/BIO/3671843"`); `NULL` takes the newest one of `set` listed at
#'   <https://unite.ut.ee/repository.php>.
#' @param singletons UNITE: the release that also has the singletons
#'   ("eukaryotes 2" or "Fungi 2" in the UNITE repository), with more
#'   species. Used when `doi` is `NULL`.
#' @param untrimmed UNITE: the sequences as deposited, with the flanking
#'   rRNA (the "_dev" file of the release), so amplicons that reach the 18S,
#'   the 5.8S or the 28S are covered; `FALSE` keeps only the ITS, as
#'   extracted by UNITE.
#' @param release SILVA: release number (e.g. `"138.2"`), or `"current"`.
#' @param taxonomy_db Taxonomy database to find the taxids from names (see
#'   [get_tax()]); `NULL` uses (or builds) the current one.
#'
#' @returns The path of the database (as `db_path` of [parallel_blast()]),
#'   invisibly.
#'
#' @examples
#' \dontrun{
#' # downloads UNITE and SILVA and builds the BLAST databases
#' its <- make_unite_db("~/blast_databases")
#' ssu <- make_silva_db("~/blast_databases")
#' parallel_blast(seqs, db_path = its, total_cores = 8)
#' }
#'
#' @family database functions
#' @name reference_dbs
NULL

#' @rdname reference_dbs
#' @export
make_unite_db <- function(dir, set = c("eukaryotes", "fungi"), doi = NULL, singletons = FALSE, untrimmed = FALSE,
                          taxonomy_db = NULL) {
  rlang::check_required(dir)
  set <- rlang::arg_match(set)
  if (is.null(doi)) doi <- unite_latest_doi(set, isTRUE(singletons))
  api <- read_json_url(paste0(
    "https://api.plutof.ut.ee/v1/public/dois/?format=vnd.api%2Bjson&identifier=",
    utils::URLencode(doi, reserved = TRUE)
  ))
  att <- api$data[[1L]]$attributes
  media <- att$media[[1L]]
  version <- regmatches(media$name, regexpr("[0-9]{2}\\.[0-9]{2}\\.[0-9]{4}", media$name))
  date <- if (length(version)) format(as.Date(version, "%d.%m.%Y")) else format(Sys.Date())
  name <- paste0("unite_", set, if (isTRUE(singletons)) "2", "_", date, if (isTRUE(untrimmed)) "_untrimmed")
  out_dir <- fs::path(dir, name)
  fs::dir_create(out_dir)

  tmp <- fs::file_temp(pattern = "unite_")
  fs::dir_create(tmp)
  on.exit(fs::dir_delete(tmp), add = TRUE)
  tgz <- fs::path(tmp, media$name)
  download_checked(media$url, tgz)
  utils::untar(tgz, exdir = tmp)
  fa <- fs::dir_ls(tmp, recurse = TRUE, glob = "*.fasta")
  fa <- if (isTRUE(untrimmed)) fa[grepl("_dev\\.fasta$", fa)] else fa[!grepl("_dev\\.fasta$", fa)]
  if (length(fa) != 1L) cli::cli_abort(c(`x` = "Unexpected files in the UNITE release: {.file {basename(fa)}}."))

  x <- read_fasta_records(fa)
  tax <- reference_taxids(x$header, "UNITE", taxonomy_db = resolve_taxonomy_db(taxonomy_db, download = TRUE))
  f <- strsplit(x$header, "|", fixed = TRUE)
  sh <- vapply(f, `[`, character(1L), 3L)
  cls <- vapply(f, function(v) v[length(v)], character(1L))
  db <- write_ref_db(out_dir, name, make_unique_ids(tax$subject), x$seq, tax, extra = data.frame(sh = sh, unite = cls))
  src <- c(
    unite_release_label(att$citation, set), paste("DOI:", doi),
    paste("File:", basename(fa)), paste("Citation:", att$citation),
    paste("License:", att$licence$rights, att$licence$rights_uri)
  )
  writeLines(src, fs::path(out_dir, paste0(name, "_source.txt")))
  cli::cli_inform(c(`v` = "UNITE database ready: {.path {db}}", `i` = "Cite: {att$citation}"))
  invisible(db)
}

#' @rdname reference_dbs
#' @export
make_silva_db <- function(dir, release = "current", taxonomy_db = NULL) {
  rlang::check_required(dir)
  base <- "https://ftp.arb-silva.de/"
  exports <- if (identical(release, "current")) paste0(base, "current/Exports/") else paste0(base, "release_", release, "/Exports/")
  listing <- paste(read_text_url(exports), collapse = "\n")
  hit <- regmatches(listing, regexpr("SILVA_[0-9.]+_SSURef_NR99_tax_silva_trunc\\.fasta\\.gz", listing))
  if (length(hit) == 0L) cli::cli_abort(c(`x` = "No SSU Ref NR99 FASTA in {.url {exports}}."))
  rel <- sub("^SILVA_([0-9.]+)_.*$", "\\1", hit)
  name <- paste0("silva_ssu_nr99_", rel)
  out_dir <- fs::path(dir, name)
  fs::dir_create(out_dir)

  tmp <- fs::file_temp(pattern = "silva_")
  fs::dir_create(tmp)
  on.exit(fs::dir_delete(tmp), add = TRUE)
  get <- function(url) {
    md5 <- sub("\\s.*$", "", trimws(read_text_url(paste0(url, ".md5"))[1L]))
    f <- fs::path(tmp, basename(url))
    download_checked(url, f, md5)
    f
  }
  fa <- get(paste0(exports, hit))
  ranks <- get(sprintf("%staxonomy/tax_slv_ssu_%s.txt.gz", exports, rel))

  x <- read_fasta_records(fa)
  tax <- reference_taxids(
    x$header, "SILVA", silva_taxonomy = ranks, taxonomy_db = resolve_taxonomy_db(taxonomy_db, download = TRUE)
  )
  cls <- sub("^\\S+\\s*", "", x$header)
  seq <- chartr("Uu", "Tt", x$seq)
  db <- write_ref_db(
    out_dir, name, gsub(".", "_", tax$subject, fixed = TRUE), seq, tax, extra = data.frame(silva_id = tax$subject, silva = cls)
  )
  doi <- tryCatch(trimws(read_text_url(paste0(exports, hit, ".doi"))[1L]), error = function(e) NA_character_)
  src <- c(
    paste("SILVA SSU Ref NR99 release", rel), paste("File:", hit), paste("DOI:", doi),
    "License: CC BY 4.0 https://creativecommons.org/licenses/by/4.0/",
    "Cite SILVA: https://www.arb-silva.de/contact/citation"
  )
  writeLines(src, fs::path(out_dir, paste0(name, "_source.txt")))
  cli::cli_inform(c(`v` = "SILVA database ready: {.path {db}}", `i` = "SILVA is CC BY 4.0; cite the release ({doi})."))
  invisible(db)
}

# --- helpers ---------------------------------------------------------------

null_to <- function(x, y) if (is.null(x)) y else x

# DOI of the newest UNITE general FASTA release of a set, from the list at
# unite.ut.ee ("eukaryotes 2" and "Fungi 2" are the releases with the
# singletons).
unite_latest_doi <- function(set, singletons = FALSE) {
  page <- paste(read_text_url("https://unite.ut.ee/repository.php"), collapse = " ")
  unite_doi_in_page(page, set, singletons)
}

unite_doi_in_page <- function(page, set, singletons = FALSE) {
  page <- gsub("\\s+", " ", gsub("<[^>]*>", " ", page))
  lab <- paste0(if (set == "fungi") "Fungi" else "eukaryotes", if (isTRUE(singletons)) " 2" else "")
  re <- sprintf("UNITE general FASTA release for %s\\. Version [0-9.]+\\. UNITE Community\\. https://doi\\.org/10\\.15156/BIO/[0-9]+", lab)
  m <- regmatches(page, gregexpr(re, page))[[1L]]
  if (length(m) == 0L) {
    cli::cli_abort(c(`x` = "Could not find the UNITE general FASTA release for {lab} at {.url https://unite.ut.ee/repository.php}.", `i` = "Give the release with {.arg doi}."))
  }
  d <- as.Date(sub("^.* Version ([0-9.]+)\\..*$", "\\1", m), "%d.%m.%Y")
  sub("^.*doi\\.org/", "", m[order(d, decreasing = TRUE)][1L])
}

# Name of the UNITE release, from its citation ("UNITE general FASTA release
# for eukaryotes 2"), so it is right also for a `doi` given by the user.
unite_release_label <- function(citation, set) {
  citation <- paste(null_to(citation, ""), collapse = " ")
  m <- regmatches(citation, regexpr("UNITE general FASTA release for [^.]+", citation))
  if (length(m)) m else paste("UNITE general FASTA release for", set)
}

read_text_url <- function(url) {
  tmp <- tempfile()
  on.exit(unlink(tmp), add = TRUE)
  download_checked(url, tmp)
  readLines(tmp, warn = FALSE)
}

read_json_url <- function(url) {
  jsonlite::fromJSON(paste(read_text_url(url), collapse = "\n"), simplifyVector = FALSE)
}

# Download with retries; when `md5` is given, the file must match it.
download_checked <- function(url, dest, md5 = NULL, tries = 3L) {
  withr::local_options(timeout = max(24 * 3600, getOption("timeout")))
  for (i in seq_len(tries)) {
    ok <- tryCatch(
      {
        utils::download.file(url, dest, mode = "wb", quiet = TRUE)
        TRUE
      },
      error = function(e) FALSE, warning = function(w) FALSE
    )
    if (ok && (is.null(md5) || unname(tools::md5sum(dest)) == md5)) return(invisible(dest))
    Sys.sleep(5 * i)
  }
  cli::cli_abort(
    c(`x` = "Download failed{if (!is.null(md5)) ' or md5 did not match'}: {.url {url}}"),
    class = "blastr_error_download"
  )
}

disk_free <- function(path) {
  tryCatch(as.numeric(ps::ps_disk_usage(as.character(path))$available), error = function(e) NA_real_)
}

# Records of a FASTA file (any line length): header (without ">") and seq.
read_fasta_records <- function(path) {
  x <- readr::read_lines(path, progress = FALSE)
  h <- startsWith(x, ">")
  grp <- cumsum(h)
  seq <- vapply(split(x[!h], factor(grp[!h], levels = seq_len(sum(h)))), paste, character(1L), collapse = "")
  data.frame(header = substring(x[h], 2L), seq = toupper(gsub("[^A-Za-z]", "", unname(seq))))
}

make_unique_ids <- function(x) {
  x <- gsub("[^A-Za-z0-9_.-]", "_", x)
  d <- stats::ave(seq_along(x), x, FUN = seq_along)
  ifelse(d > 1L, paste0(x, "_", d), x)
}

# Write FASTA + taxid map, run makeblastdb, write the taxid table. `tax`:
# reference_taxids(), one row per sequence; the title is the NCBI name.
write_ref_db <- function(out_dir, name, ids, seq, tax, extra = NULL) {
  fasta <- fs::path(out_dir, paste0(name, ".fasta"))
  map <- fs::path(out_dir, paste0(name, ".txt"))
  ok <- nzchar(seq)
  title <- ifelse(is.na(tax$ncbi_name), tax$source_name, tax$ncbi_name)
  title <- gsub("[\t\r\n]", " ", ifelse(is.na(title), "", title))
  writeLines(paste0(">", ids[ok], " ", title[ok], "\n", seq[ok]), fasta)
  tid <- ifelse(is.na(tax$ncbi_taxid) | tax$ncbi_taxid == "", "0", tax$ncbi_taxid)
  writeLines(paste(ids[ok], tid[ok]), map)
  report <- data.frame(
    id = ids, taxid = tid, ncbi_name = tax$ncbi_name, ncbi_rank = tax$ncbi_rank, rule = tax$rule,
    found_by = tax$matched_name, source_name = tax$source_name
  )
  if (!is.null(extra)) report <- cbind(report, extra)
  readr::write_tsv(report, fs::path(out_dir, paste0(name, "_taxids.tsv")), na = "")
  n0 <- sum(tid[ok] == "0")
  if (n0 > 0L) cli::cli_warn(c(`!` = "{n0} of {sum(ok)} sequences without an NCBI taxid (see {.file {name}_taxids.tsv})."))
  db <- fs::path(out_dir, name)
  make_blast_db(fasta_path = fasta, db_path = db, db_type = "nucl", taxid_map = map, parse_seqids = TRUE)
  as.character(db)
}
