#' @title Consensus lowest common ancestor of the best BLAST hits
#'
#' @description
#' For each sequence, the taxon shared by the hits tied with the best one
#' (`at_best`, see [parallel_blast()]): the deepest node of the NCBI
#' taxonomy that contains at least `consensus` of the votes. With
#' `consensus = 1` it is the strict lowest common ancestor; below 1, a few
#' dissenting votes among many do not push the identification up to a high
#' rank.
#'
#' **One vote per species** (`vote = "species"`, the default). The tied hits
#' of a species vote once, whatever the number of its references: a species
#' with few references is not hidden by one with many. Subspecies and strains
#' vote with their species. A species in open nomenclature within a genus
#' ("Canis sp. X") is a species of its own and votes. A hit with a taxid above
#' species votes once for that taxon.
#'
#' **Open names without genus** ("Bacterium", "Megascolecidae sp.",
#' "Arachnida sp."): with `named_first = TRUE`, when a named species is tied
#' with them, they vote only when they are of another phylum than every named
#' species tied (of another kingdom or domain, when they have no phylum).
#' Their lineage is right but shallow: of the phylum of the named species,
#' they would only pull the ancestor up; of another phylum, they are a
#' conflict, and the ancestor goes above it. The ones that do not vote are
#' listed in `Tied taxa` as `"not voting"`. An open name without genus and
#' without phylum ("Eukaryota sp.", "fungal sp.", "uncultured bacterium") does
#' not vote when a voter with phylum is tied with it, named or not ("Pterula
#' sp."): its lineage is short for lack of a classification, not because it
#' is of another phylum.
#'
#' **Taxa of a minor phylum** (`minor_phylum`, with one vote per species). The
#' main phylum of a sequence is the one with the most tied references among the
#' voters. A voting taxon of another phylum, or without phylum, does not vote
#' when it has at most `minor_phylum` (one tenth by default) of the references
#' of the main phylum: a few references of other phyla tied with thousands of
#' one species (contaminated or mislabeled) would otherwise take the ancestor
#' above phylum. It is listed in `Tied taxa` as `"not voting"`. Open names
#' without genus that do not vote beside a named species of their phylum still
#' do not vote when that species is set aside this way.
#'
#' **Taxa beside a main order of one genus** (`minor_order`, with one vote per
#' species). After the minor phylum, the main order is the one with the most
#' tied references among the voters left. When all its voters are of one genus,
#' a voting taxon of another order, or without order, does not vote when it has
#' at most `minor_order` (one hundredth by default) of the references of the
#' main order: one reference of a porcupine tied with more than 1,000 of *Bos*
#' would otherwise take the ancestor to Mammalia. When the main order has
#' voters of more than one genus, the tie may be real and nothing changes. It
#' is listed in `Tied taxa` as `"not voting"`.
#'
#' **Tie group.** When the votes fall in more than one taxon, `Tie key names`
#' and `Tie key` tell the group of the tie: the taxa just below the ancestor
#' where the voters fall, on the ranks domain, kingdom, phylum, class, order,
#' family, genus and species (not on intermediate ones such as subfamily, tribe
#' or clades without rank): an ancestor in Felidae is keyed by genera
#' ("Panthera; Puma"), one in a genus by species. A voter without that rank goes
#' by the next one below it, or by its own taxon when it has none below the
#' ancestor. Voters outside the ancestor (possible only with at least 10
#' voting taxa, by the consensus) are not in the key; `Tied taxa` marks them
#' `"outside LCA"`. Sequences whose ties differ only within those taxa share
#' the key.
#'
#' **References and haplotypes** are shown in `Tied taxa`, with no weight in
#' the vote: the number of tied references of each taxon and, when `x` has
#' the `btop` of the hits, the number of variants among them (references with
#' the same differences to the query on the region both cover are one
#' variant, so a reference only shorter at one end is the same variant).
#'
#' With `ties = "at_best_refs"`, the tied hits are the ones of the tie rule by
#' references (`at_best_refs`, see [parallel_blast()]), and two columns are
#' added: `Species flag` and `Flagged species`. When the query differs from its
#' closest reference and the closest references are of one named species, the
#' flag is `"single reference"` when that species has only references
#' identical to the closest one among the hits kept, and `"beyond spread"` when
#' the query is farther from the closest reference than the references of the
#' species are from each other: in both cases the species of the reference may
#' not be the one of the query (its own species may be missing from the
#' database). `NA` otherwise. The flag does not change the ancestor.
#'
#' The lineages come from [get_tax()] (`lineage_taxids`), so the ancestor is
#' exact even with homonyms and clades without rank. Hits without a known
#' taxid (`0`, empty, not in the taxonomy) do not vote, nor do the hits
#' flagged as not `informative` (see [uninformative_references()]). A hit
#' with several taxids votes with the first one.
#'
#' The default `0.9` was chosen on sequences of known taxonomy, with one vote
#' per hit (see `dev/benchmark/R/10_rank_calibration.R`): compared with the
#' strict ancestor it resolved 3 points more genera with almost no more
#' errors. With up to 9 votes, `0.9` is the strict ancestor.
#'
#' @param x BLASTr results: long, as returned by [parallel_blast()], or wide
#'   (converted with [as_blast_long()]). With the `btop`, `query start` and
#'   `query end` of the hits (the long format of [parallel_blast()] has them),
#'   `Tied taxa` also counts the haplotypes.
#' @param consensus Fraction of the votes that the ancestor must contain,
#'   above 0.5. Defaults to `0.9`.
#' @param named_first If `TRUE` (default), the tied hits named only above
#'   genus (e.g. "Bacterium", "alpha proteobacterium XYZ", "Entolomataceae
#'   sp.") do not vote when a named species of the same phylum is tied with
#'   them (see Description); with `vote = "hit"`, when any named species is
#'   tied with them. Hits in open nomenclature within a genus ("Picea sp.",
#'   "Carex cf. flava") still vote: they are other species of that genus.
#'   With one vote per species, the open names without genus and without
#'   phylum also do not vote when any voter with phylum is tied with them.
#'   They all count in `N tied`.
#' @param ties Column of `x` with the tied hits: `"at_best"` (default, the
#'   rule of `check_tolerance` in [parallel_blast()]) or `"at_best_refs"` (the
#'   rule by references; needs results of [parallel_blast()] with `btop`).
#' @param taxonomy The table of [get_tax()] for the taxids of `x` (with
#'   `ties = "at_best_refs"`, of all its ranked hits, for the species flag). `NULL`
#'   (default) calls `get_tax(x, taxonomy_db, taxdump = taxdump)`. Its rank
#'   columns define the ranks of `LCA ranked ...`: keep only some (e.g.
#'   `species`, `genus`, `family`, `order`) to place the ranked ancestor on
#'   them. The vote uses its `species` and `genus` columns, `phylum`,
#'   `kingdom` and `domain` (or `superkingdom`) for the open names,
#'   `phylum` for `minor_phylum`, and `order` and `genus` for `minor_order`;
#'   the tie key, the ranks listed in Description that it has.
#' @param taxonomy_db,taxdump Passed to [get_tax()].
#' @param vote `"species"` (default): one vote per species (see Description).
#'   `"hit"`: one vote per tied hit, and open names without genus never vote
#'   beside a named species, as in BLASTr up to the end of 2026-11 (for
#'   comparisons; `minor_phylum` and `minor_order` are not used).
#' @param minor_phylum With `vote = "species"`, a voting taxon of another phylum
#'   than the main one, or without phylum, does not vote when it has at most
#'   this fraction of the tied references of the main phylum (see
#'   Description). Defaults to `0.1`; `0` turns it off. Needs the `phylum`
#'   column of `taxonomy`.
#' @param minor_order With `vote = "species"`, when the voters of the main
#'   order are all of one genus, a voting taxon of another order, or without
#'   order, does not vote when it has at most this fraction of the tied
#'   references of the main order (see Description). Defaults to `0.01`; `0`
#'   turns it off. Needs the `order` and `genus` columns of `taxonomy`.
#'
#' @returns A tibble with one row per sequence: `Sequence`, `LCA taxid`,
#'   `LCA name`, `LCA rank` (`"genus"`, `"family"`, ...; `NA` for a node
#'   without one of the ranks of [get_tax()], e.g. a clade or a superfamily),
#'   `LCA ranked taxid`, `LCA ranked name`, `LCA ranked rank` (the ancestor
#'   itself when it has one of those ranks, otherwise the deepest node above
#'   it that has one; a species in open nomenclature, e.g. "Picea sp. X",
#'   goes to its genus: for tables by rank), `LCA support` (fraction of the
#'   votes it contains), `N tied` (hits at best, voting or not),
#'   `N tied no taxid`, `N tied taxa` (taxa that vote), `Tied taxa` (the
#'   taxa of the tied hits with known taxid, as "Puma concolor (86 refs;
#'   3 hap); Panthera onca (2 refs; 1 hap)": the ones that vote, by number of
#'   references and then by the position of their best hit, those outside the
#'   ancestor marked `"outside LCA"`, then the ones that do not vote, marked
#'   `"not voting"`), `Tie key names` (the taxa of the key, sorted,
#'   separated by `"; "`) and `Tie key` (MD5 of their taxids, sorted as numbers
#'   and separated by `";"`; both `NA` when the votes fall in one taxon).
#'   `NA` for sequences without hits. Join `get_tax(result$`LCA taxid`)` for
#'   its ranks and lineage. With `ties = "at_best_refs"`, also
#'   `Species flag` and `Flagged species` (see Description).
#'
#'   The attribute `"tied_hits"` has one row per tied hit (in the order of
#'   `x`): `Sequence`, `blast_rank` and `subject` (when `x` has them),
#'   `staxid`, `Tied taxon` and `Tied taxon taxid` (its entry in `Tied taxa`),
#'   `Vote` (`"yes"`, `"outside LCA"`, `"not voting"`; `NA` without known
#'   taxid) and `Haplotype` (its variant within the taxon, `1` for the one of
#'   the longest alignment; `NA` without `btop`).
#'
#' @examples
#' # a simplified NCBI taxdump: Hominidae with the genera Homo and Pan
#' taxdump <- file.path(tempdir(), "taxdump")
#' dir.create(taxdump, showWarnings = FALSE)
#' dmp <- function(...) paste0(paste(..., sep = "\t|\t"), "\t|")
#' writeLines(c(
#'   dmp(1, 1, "no rank"), dmp(2759, 1, "superkingdom"), dmp(9604, 2759, "family"),
#'   dmp(9605, 9604, "genus"), dmp(9606, 9605, "species"),
#'   dmp(9596, 9604, "genus"), dmp(9598, 9596, "species")
#' ), file.path(taxdump, "nodes.dmp"))
#' writeLines(c(
#'   dmp(1, "root", "", "scientific name"), dmp(2759, "Eukaryota", "", "scientific name"),
#'   dmp(9604, "Hominidae", "", "scientific name"), dmp(9605, "Homo", "", "scientific name"),
#'   dmp(9606, "Homo sapiens", "", "scientific name"), dmp(9596, "Pan", "", "scientific name"),
#'   dmp(9598, "Pan troglodytes", "", "scientific name")
#' ), file.path(taxdump, "names.dmp"))
#' tax_db <- make_taxonomy_db(tempfile(fileext = ".sqlite"), taxdump = taxdump)
#'
#' # hits of two sequences: the first one tied between Homo and Pan
#' wide <- data.frame(
#'   Sequence = c("ACGT", "TTGA"),
#'   `1_subject` = c("A1", "B1"), `1_identity` = c(100, 99), `1_qcovhsp` = 100,
#'   `1_staxid` = "9606",
#'   `2_subject` = c("A2", "B2"), `2_identity` = c(99.8, 90), `2_qcovhsp` = 100,
#'   `2_staxid` = "9598",
#'   check.names = FALSE
#' )
#' hits <- as_blast_long(wide)
#' lca <- blast_lca(hits, taxonomy_db = tax_db)
#' lca
#' # ranks and lineage of each ancestor
#' dplyr::left_join(lca, get_tax(lca$`LCA taxid`, taxonomy_db = tax_db), by = c(`LCA taxid` = "taxid"))
#'
#' @family result functions
#' @export
blast_lca <- function(x, consensus = 0.9, named_first = TRUE, ties = c("at_best", "at_best_refs"), taxonomy = NULL,
                      taxonomy_db = NULL, taxdump = NULL, vote = c("species", "hit"), minor_phylum = 0.1,
                      minor_order = 0.01) {
  if (!is.numeric(consensus) || length(consensus) != 1L || consensus <= 0.5 || consensus > 1) {
    cli::cli_abort(c(`x` = "{.arg consensus} must be a number above 0.5 and at most 1."))
  }
  if (!is.numeric(minor_phylum) || length(minor_phylum) != 1L || is.na(minor_phylum) || minor_phylum < 0 ||
      minor_phylum >= 1) {
    cli::cli_abort(c(`x` = "{.arg minor_phylum} must be a number from 0 to below 1."))
  }
  if (!is.numeric(minor_order) || length(minor_order) != 1L || is.na(minor_order) || minor_order < 0 ||
      minor_order >= 1) {
    cli::cli_abort(c(`x` = "{.arg minor_order} must be a number from 0 to below 1."))
  }
  ties <- rlang::arg_match(ties)
  vote <- rlang::arg_match(vote)
  by_species <- identical(vote, "species")
  meta <- attr(x, "BLASTr_metadata")
  x <- as_blast_long(x)
  seqs <- unique(x$Sequence)
  refs <- identical(ties, "at_best_refs")
  if (refs && (is.null(x[["at_best_refs"]]) || all(is.na(x$at_best_refs[!is.na(x$rank)])))) {
    cli::cli_abort(
      c(
        `x` = "{.arg x} has no {.field at_best_refs}: the tie rule by references needs the {.field btop} of the hits.",
        `i` = "Search again with {.fun parallel_blast} of this version of {.pkg BLASTr}."
      ),
      class = "blastr_no_btop_error"
    )
  }
  taxid_of <- function(v) {
    t <- trimws(sub(";.*", "", as.character(v)))
    t[is.na(t) | t %in% unknown_taxids] <- NA_character_
    t
  }
  is_tied <- !is.na(x[[ties]]) & x[[ties]]
  if (!is.null(x[["informative"]])) is_tied <- is_tied & !(x[["informative"]] %in% FALSE)
  sel <- which(is_tied)
  tied <- x[sel, c("Sequence", "staxid"), drop = FALSE]
  tied$taxid <- taxid_of(tied$staxid)

  if (is.null(taxonomy)) {
    q <- tied[!is.na(tied$taxid), "taxid", drop = FALSE]
    if (refs) {
      q <- unique(rbind(q, data.frame(taxid = as.character(stats::na.omit(taxid_of(x$staxid[!is.na(x$rank)]))))))
    }
    names(q) <- "staxid"
    attr(q, "BLASTr_metadata") <- meta
    taxonomy <- if (nrow(q) > 0L) {
      get_tax(q, taxonomy_db = taxonomy_db, taxdump = taxdump)
    } else {
      tibble::tibble(taxid = character(0L), lineage_taxids = character(0L))
    }
  }
  ti <- lca_tax_index(taxonomy)
  k <- match(tied$taxid, as.character(taxonomy$taxid))
  has_tax <- !is.na(k)
  has_tax[has_tax] <- ti$known[k[has_tax]]
  # hits named only above genus ("Bacterium", "Entolomataceae sp.") do not
  # vote when a named species is tied with them, unless (one vote per species)
  # they are of another phylum; "Picea sp." still votes (another species of Picea)
  excluded <- rep(FALSE, nrow(tied))
  if (isTRUE(named_first) && nrow(tied) > 0L) {
    sp <- ti$species[k]
    named <- has_tax & !is.na(sp) & !grepl(open_nomenclature_pattern, sp, perl = TRUE)
    in_genus <- if (!is.null(taxonomy[["genus"]])) !is.na(taxonomy$genus[k]) else rep(TRUE, length(k))
    has_named <- stats::ave(named, factor(tied$Sequence), FUN = any)
    excluded <- has_tax & !(named | in_genus) & has_named
    if (by_species && any(excluded)) {
      ex <- which(excluded)
      excluded[ex[open_name_votes(tied$Sequence, k, ex, named, taxonomy)]] <- FALSE
    }
    # open names without genus and without phylum ("Eukaryota sp.", "uncultured
    # bacterium") do not vote when a voter with phylum is tied with them (D27)
    if (by_species && !is.null(taxonomy[["phylum"]])) {
      ph <- !is.na(taxonomy$phylum[k])
      v <- has_tax & !excluded
      with_ph <- stats::ave(v & ph, factor(tied$Sequence), FUN = any)
      excluded <- excluded | (v & !(named | in_genus) & !ph & with_ph)
    }
  }
  voter <- has_tax & !excluded
  # the taxon of each tied hit (its species, or itself above species) and its variant
  unit <- ifelse(has_tax, ti$unit_taxid[k], NA_character_)
  unit_name <- ifelse(has_tax, ti$unit_name[k], NA_character_)
  # taxa of a minor phylum (a few references of other phyla beside many of one) do not vote
  if (by_species && minor_phylum > 0 && !is.null(taxonomy[["phylum"]])) {
    voter[minor_phylum_rows(tied$Sequence, unit, taxonomy$phylum[k], voter, minor_phylum)] <- FALSE
  }
  # taxa of another order beside a main order of one genus with many references do not vote
  if (by_species && minor_order > 0 && !is.null(taxonomy[["order"]]) && !is.null(taxonomy[["genus"]])) {
    voter[minor_order_rows(tied$Sequence, unit, taxonomy$order[k], taxonomy$genus[k], voter, minor_order)] <- FALSE
  }
  hap <- rep(NA_integer_, nrow(tied))
  if (all(c("btop", "query start", "query end") %in% names(x))) {
    w <- which(has_tax)
    hap[w] <- tie_haplotypes(paste(tied$Sequence[w], unit[w], sep = "\r"), as.character(x$btop[sel][w]),
                             x[["query start"]][sel][w], x[["query end"]][sel][w])
  }
  pos <- if (!is.null(x[["blast_rank"]])) as.numeric(x$blast_rank[sel]) else as.numeric(seq_along(sel))
  vunit <- if (by_species) unit else as.character(seq_len(nrow(tied)))
  status <- ifelse(has_tax, ifelse(voter, "yes", "not voting"), NA_character_)

  by_seq <- split(seq_len(nrow(tied)), factor(tied$Sequence, levels = seqs))
  lin_of <- function(rows) {
    kk <- unique(k[rows])
    if (length(kk) == 1L) ti$lin[[kk]] else common_prefix(ti$lin[kk])
  }
  res <- lapply(seqs, function(s) {
    i <- by_seq[[s]]
    r <- list(taxid = NA_character_, support = NA_real_, n_tied = length(i), n_unknown = sum(!has_tax[i]),
              kh = NA_integer_, n_taxa = NA_integer_, taxa = NA_character_, key_names = NA_character_,
              key = NA_character_, outside = integer(0L))
    iv <- i[voter[i]]
    if (!length(iv)) {
      return(c(r, list(i = i)))
    }
    grp <- split(iv, factor(vunit[iv], levels = unique(vunit[iv])))
    ul <- lapply(grp, lin_of)
    n <- length(ul)
    counts <- table(unlist(ul, use.names = FALSE))
    ok <- names(counts)[counts >= ceiling(consensus * n - 1e-9)]
    if (length(ok)) {
      # nodes held by more than half of the votes lie on one path: the deepest
      nodes <- unlist(ul, use.names = FALSE)
      depth <- unlist(lapply(ul, seq_along), use.names = FALSE)[match(ok, nodes)]
      best <- ok[which.max(depth)]
      inside <- vapply(ul, function(l) best %in% l, logical(1L))
      r$taxid <- best
      r$support <- sum(inside) / n
      r$kh <- k[grp[[which(inside)[1L]]][1L]]
      r$outside <- unlist(grp[!inside], use.names = FALSE)
    }
    c(r, list(i = i))
  })
  out_rows <- unlist(lapply(res, `[[`, "outside"), use.names = FALSE)
  if (length(out_rows)) status[out_rows] <- "outside LCA"

  # the taxa of the tied hits, the key of the group
  key_rank_cols <- intersect(tie_key_ranks, names(taxonomy))
  for (r in seq_along(res)) {
    i <- res[[r]]$i
    j <- i[has_tax[i]]
    if (length(i)) res[[r]]$n_taxa <- 0L
    if (!length(j)) next
    g <- split(j, factor(unit[j], levels = unique(unit[j])))
    st <- vapply(g, function(m) {
      if (any(status[m] %in% "yes")) "yes" else if (any(status[m] %in% "outside LCA")) "outside LCA" else "not voting"
    }, character(1L))
    nref <- lengths(g)
    nhap <- vapply(g, function(m) if (anyNA(hap[m])) NA_integer_ else max(hap[m]), integer(1L))
    first <- vapply(g, function(m) min(pos[m]), numeric(1L))
    o <- order(match(st, c("yes", "outside LCA", "not voting")), -nref, first)
    nm <- vapply(g, function(m) unit_name[m[1L]], character(1L))
    res[[r]]$taxa <- paste(tied_taxon_label(nm[o], nref[o], nhap[o], st[o]), collapse = "; ")
    res[[r]]$n_taxa <- sum(st != "not voting")
    best <- res[[r]]$taxid
    if (is.na(best)) next
    yes <- which(st == "yes")
    kt <- character(length(yes))
    kn <- character(length(yes))
    for (y in seq_along(yes)) {
      m <- g[[yes[y]]]
      m <- m[status[m] %in% "yes"]
      l <- lin_of(m)
      p <- match(best, l)
      k1 <- k[m[1L]]
      mp <- if (length(key_rank_cols)) ti$main_pos[k1, ] else integer(0L)
      mp <- mp[!is.na(mp) & mp > p & mp <= length(l)]
      q <- if (length(mp)) min(mp) else length(l)
      kt[y] <- l[[q]]
      kn[y] <- ti$nms[[k1]][[q]]
    }
    u <- !duplicated(kt)
    if (sum(u) >= 2L) {
      kt <- kt[u]
      kn <- kn[u]
      res[[r]]$key_names <- paste(sort(kn, method = "radix"), collapse = "; ")
      res[[r]]$key <- cli::hash_md5(paste(kt[order(as.numeric(kt))], collapse = ";"))
    }
  }

  out <- tibble::tibble(
    Sequence = seqs,
    `LCA taxid` = vapply(res, `[[`, character(1L), "taxid"),
    `LCA support` = round(vapply(res, `[[`, numeric(1L), "support"), 4),
    `N tied` = vapply(res, function(r) as.integer(r$n_tied), integer(1L)),
    `N tied no taxid` = vapply(res, function(r) as.integer(r$n_unknown), integer(1L)),
    `N tied taxa` = vapply(res, function(r) as.integer(r$n_taxa), integer(1L)),
    `Tied taxa` = vapply(res, `[[`, character(1L), "taxa"),
    `Tie key names` = vapply(res, `[[`, character(1L), "key_names"),
    `Tie key` = vapply(res, `[[`, character(1L), "key")
  )
  # name and rank of each ancestor, from the lineage of one of its voters
  rank_cols <- intersect(c(tax_ranks_default, "superkingdom"), names(taxonomy))
  # and the deepest node at or above it with one of those ranks
  none <- rep(NA_character_, 5L)
  info <- lapply(res, function(rr) {
    t <- rr$taxid
    if (is.na(t)) return(none)
    h <- rr$kh
    p <- match(t, ti$lin[[h]])
    row <- taxonomy[h, , drop = FALSE]
    nms <- ti$nms[[h]]
    rank_of <- function(q) {
      rk <- rank_cols[vapply(rank_cols, function(cc) identical(as.character(row[[cc]]), nms[q]), logical(1L))]
      if (q == length(nms) && "rank" %in% names(row)) rk <- row$rank
      if (length(rk)) rk[1L] else NA_character_
    }
    rk <- rank_of(p)
    q <- p
    # a species in open nomenclature ("Picea sp. X") is placed on its genus
    while (q > 0L && (!rank_of(q) %in% rank_cols ||
      (rank_of(q) %in% "species" && grepl(open_nomenclature_pattern, nms[q], perl = TRUE)))) {
      q <- q - 1L
    }
    if (q == 0L) return(c(nms[p], rk, NA_character_, NA_character_, NA_character_))
    c(nms[p], rk, ti$lin[[h]][q], nms[q], rank_of(q))
  })
  out$`LCA name` <- vapply(info, `[`, character(1L), 1L)
  out$`LCA rank` <- vapply(info, `[`, character(1L), 2L)
  out$`LCA ranked taxid` <- vapply(info, `[`, character(1L), 3L)
  out$`LCA ranked name` <- vapply(info, `[`, character(1L), 4L)
  out$`LCA ranked rank` <- vapply(info, `[`, character(1L), 5L)
  out$`N tied`[out$`N tied` == 0L] <- NA_integer_
  cols <- c(
    "Sequence", "LCA taxid", "LCA name", "LCA rank", "LCA ranked taxid", "LCA ranked name", "LCA ranked rank",
    "LCA support", "N tied", "N tied no taxid", "N tied taxa", "Tied taxa", "Tie key names", "Tie key"
  )
  if (refs) {
    kk <- match(taxid_of(x$staxid), taxonomy$taxid)
    sp <- if (!is.null(taxonomy[["species"]])) taxonomy$species[kk] else rep(NA_character_, nrow(x))
    fl <- reference_species_flag(
      x$Sequence, !is.na(x$rank), x$btop, as.numeric(x[["query start"]]), as.numeric(x[["query end"]]),
      as.numeric(x$length), as.numeric(x$nident), nchar(as.character(x$Sequence)),
      species = sp, named = !is.na(sp) & !grepl(open_nomenclature_pattern, sp, perl = TRUE)
    )
    i <- match(out$Sequence, fl$query)
    out$`Species flag` <- fl$`Species flag`[i]
    out$`Flagged species` <- fl$`Flagged species`[i]
    cols <- c(cols, "Species flag", "Flagged species")
  }
  out <- out[, cols]
  th <- tibble::tibble(Sequence = tied$Sequence)
  if (!is.null(x[["blast_rank"]])) th$blast_rank <- x$blast_rank[sel]
  if (!is.null(x[["subject"]])) th$subject <- x$subject[sel]
  th$staxid <- tied$staxid
  th$`Tied taxon` <- unit_name
  th$`Tied taxon taxid` <- unit
  th$Vote <- status
  th$Haplotype <- hap
  attr(out, "tied_hits") <- th
  out
}
