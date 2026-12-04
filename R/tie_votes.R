# Who votes among the tied hits, and what blast_lca() shows of them: one vote
# per species, open names without genus, the tie key and the haplotypes.

# Ranks of the tie key: the taxon of each voter just below the ancestor, on
# these ranks only (subfamily, tribe, superfamily or clades without rank are
# skipped), so "Felidae" is keyed by genera (Panthera, Puma) and a genus by
# species.
tie_key_ranks <- c("superkingdom", "domain", "kingdom", "phylum", "class", "order", "family", "genus", "species")

# Ranks that tell an open name without genus apart from the named species tied
# with it: the deepest one it has (phylum; kingdom or domain when it has no
# phylum).
open_vote_ranks <- c("superkingdom", "domain", "kingdom", "phylum")

# Per row of a get_tax() table: the lineage (taxids and names), whether it is
# known, the species name, the species unit of the vote (the species node,
# where subspecies and strains meet; the taxon itself above species) and the
# position in the lineage of each rank of tie_key_ranks.
lca_tax_index <- function(taxonomy) {
  n <- nrow(taxonomy)
  lin <- strsplit(as.character(taxonomy$lineage_taxids), "; ", fixed = TRUE)
  nms <- if (!is.null(taxonomy[["lineage"]])) strsplit(as.character(taxonomy$lineage), "; ", fixed = TRUE) else lin
  known <- !vapply(lin, function(l) length(l) == 0L || all(is.na(l)), logical(1L))
  own <- vapply(nms, function(l) if (length(l)) l[[length(l)]] else NA_character_, character(1L))
  if (!is.null(taxonomy[["sci_name"]])) own <- ifelse(is.na(taxonomy$sci_name), own, as.character(taxonomy$sci_name))
  sp <- if (!is.null(taxonomy[["species"]])) {
    as.character(taxonomy$species)
  } else if (!is.null(taxonomy[["rank"]])) {
    ifelse(taxonomy$rank %in% "species", own, NA_character_)
  } else {
    rep(NA_character_, n)
  }
  sp_pos <- mapply(function(s, l) if (is.na(s)) NA_integer_ else match(s, l), sp, nms, USE.NAMES = FALSE)
  if (!length(sp_pos)) sp_pos <- integer(0L)
  unit_taxid <- as.character(taxonomy$taxid)
  w <- which(!is.na(sp_pos))
  unit_taxid[w] <- vapply(w, function(r) lin[[r]][[sp_pos[[r]]]], character(1L))
  cols <- intersect(tie_key_ranks, names(taxonomy))
  main_pos <- matrix(NA_integer_, n, length(cols))
  for (j in seq_along(cols)[n > 0L]) {
    v <- as.character(taxonomy[[cols[j]]])
    main_pos[, j] <- mapply(function(v, l) if (is.na(v)) NA_integer_ else match(v, l), v, nms, USE.NAMES = FALSE)
  }
  list(lin = lin, nms = nms, known = known, species = sp, unit_taxid = unit_taxid,
       unit_name = ifelse(is.na(sp), own, sp), main_pos = main_pos)
}

# Common start of several lineages (the node where they part, and above).
common_prefix <- function(ls) {
  a <- ls[[1L]]
  for (l in ls[-1L]) {
    m <- min(length(a), length(l))
    d <- which(a[seq_len(m)] != l[seq_len(m)])
    a <- a[seq_len(if (length(d)) d[[1L]] - 1L else m)]
  }
  a
}

# Open names without genus that vote: the ones whose phylum (or kingdom, or
# domain, when they have no phylum) is not that of any named species tied with
# them. `ex`: rows of the open names set aside; `named`: rows of named species.
open_name_votes <- function(seq, k, ex, named, taxonomy) {
  cols <- intersect(open_vote_ranks, names(taxonomy))
  rc <- rep(NA_character_, length(ex))
  nm <- rep(NA_character_, length(ex))
  for (cc in cols) {
    v <- as.character(taxonomy[[cc]][k[ex]])
    ok <- !is.na(v)
    rc[ok] <- cc
    nm[ok] <- v[ok]
  }
  nmd <- which(named)
  shared <- rep(TRUE, length(ex))
  for (cc in unique(stats::na.omit(rc))) {
    keys <- paste(seq[nmd], taxonomy[[cc]][k[nmd]], sep = "\r")
    w <- which(rc %in% cc)
    shared[w] <- paste(seq[ex[w]], nm[w], sep = "\r") %in% keys
  }
  !shared
}

# Voting taxa of a minor phylum (hub 2026-12-04-0708, D16): of another phylum
# than the main one, or without phylum, with at most `share` of the tied
# references of the main phylum. The main phylum of a sequence is the one with
# the most references among its voters (the first in the order of the hits on
# a tie); a taxon has the phylum of its first hit with one. Returns the rows of
# the voters that stop voting.
minor_phylum_rows <- function(seq, unit, phylum, voter, share) {
  w <- which(voter)
  if (!length(w) || share <= 0) return(integer(0L))
  g <- paste(seq[w], unit[w], sep = "\r")
  ug <- unique(g)
  gi <- match(g, ug)
  refs <- tabulate(gi, length(ug))
  useq <- seq[w][!duplicated(gi)]
  ph <- as.character(phylum[w])
  kp <- which(!is.na(ph))
  kp <- kp[!duplicated(gi[kp])]
  uph <- rep(NA_character_, length(ug))
  uph[gi[kp]] <- ph[kp]
  # references of each phylum in each sequence, then the main one
  has <- which(!is.na(uph))
  if (!length(has)) return(integer(0L))
  pk <- paste(useq[has], uph[has], sep = "\r")
  upk <- unique(pk)
  ptot <- tabulate(rep(match(pk, upk), refs[has]), length(upk))
  first <- match(upk, pk)
  pseq <- useq[has][first]
  pph <- uph[has][first]
  o <- order(match(pseq, unique(pseq)), -ptot, first)
  m <- o[!duplicated(pseq[o])]
  j <- match(useq, pseq[m])
  main <- pph[m][j]
  drop <- !is.na(j) & (is.na(uph) | uph != main) & refs <= share * ptot[m][j] + 1e-9
  w[drop[gi]]
}

# Voting taxa beside a main order of one genus (hub 2026-12-04-1730, D25 with
# the compact core of one genus and one hundredth): the main order of a
# sequence is the one with the most references among its voters (the first in
# the order of the hits on a tie); when all the voters of that order are of one
# genus, the voters of another order, or without order, with at most `share` of
# its references stop voting. A taxon has the order of its first hit with one
# and the genus of its first hit. Returns the rows of the voters that stop voting.
minor_order_rows <- function(seq, unit, ord, genus, voter, share) {
  w <- which(voter)
  if (!length(w) || share <= 0) return(integer(0L))
  g <- paste(seq[w], unit[w], sep = "\r")
  ug <- unique(g)
  gi <- match(g, ug)
  refs <- tabulate(gi, length(ug))
  first_row <- !duplicated(gi)
  useq <- seq[w][first_row]
  ugen <- as.character(genus[w])[first_row]
  od <- as.character(ord[w])
  ko <- which(!is.na(od))
  ko <- ko[!duplicated(gi[ko])]
  uod <- rep(NA_character_, length(ug))
  uod[gi[ko]] <- od[ko]
  # references of each order in each sequence, then the main one
  has <- which(!is.na(uod))
  if (!length(has)) return(integer(0L))
  ok <- paste(useq[has], uod[has], sep = "\r")
  uok <- unique(ok)
  otot <- tabulate(rep(match(ok, uok), refs[has]), length(uok))
  first <- match(uok, ok)
  oseq <- useq[has][first]
  ood <- uod[has][first]
  o <- order(match(oseq, unique(oseq)), -otot, first)
  m <- o[!duplicated(oseq[o])]
  j <- match(useq, oseq[m])
  main <- ood[m][j]
  in_main <- !is.na(j) & !is.na(uod) & uod == main
  # the main order is compact when all its voters are of one genus
  one_genus <- tapply(ugen[in_main], useq[in_main], function(v) !anyNA(v) && length(unique(v)) == 1L)
  compact <- !is.na(j) & useq %in% names(one_genus)[one_genus %in% TRUE]
  drop <- compact & (is.na(uod) | uod != main) & refs <= share * otot[m][j] + 1e-9
  w[drop[gi]]
}

# Haplotypes of the references of each group (a taxon of a query), from the
# alignment: references with the same differences to the query on the region
# both cover are one variant, so a reference only shorter at one end is the
# variant of the longer one. Variants are taken from the longest alignment
# down. Returns the variant (1, 2, ...) of each row within its group; NA for
# the groups with a row without btop.
tie_haplotypes <- function(group, btop, qstart, qend) {
  n <- length(group)
  hap <- rep(NA_integer_, n)
  if (!n) return(hap)
  qstart <- as.integer(qstart)
  qend <- as.integer(qend)
  ok <- !is.na(btop) & nzchar(btop) & !is.na(qstart) & !is.na(qend)
  sig <- rep(NA_character_, n)
  st <- vector("list", n)
  nodiff <- ok & grepl("^[0-9]+$", btop)
  sig[nodiff] <- ""
  d <- which(ok & !nodiff)
  if (length(d)) {
    key <- paste(btop[d], qstart[d])
    u <- !duplicated(key)
    su <- btop_states(btop[d][u], qstart[d][u])
    st[d] <- su[match(key, key[u])]
    sig[d] <- vapply(st[d], function(v) paste(names(v), v, collapse = ";"), character(1L))
  }
  g <- factor(group, levels = unique(group))
  bad <- as.logical(tapply(is.na(sig), g, any))
  gs <- paste(as.integer(g), sig, sep = "\r")
  nsig <- tabulate(as.integer(g)[!duplicated(gs)], nlevels(g))
  one <- !bad & nsig == 1L
  hap[one[as.integer(g)]] <- 1L
  none <- structure(character(0L), pos = integer(0L), ins = logical(0L))
  for (rows in split(seq_len(n), g)[which(!bad & nsig > 1L)]) {
    items <- rows[!duplicated(paste(sig[rows], qstart[rows], qend[rows], sep = "\r"))]
    items <- items[order(-(qend[items] - qstart[items]), items)]
    reps <- integer(0L)
    lab <- integer(length(items))
    for (j in seq_along(items)) {
      a <- items[[j]]
      sa <- if (is.null(st[[a]])) none else st[[a]]
      hit <- 0L
      for (r in seq_along(reps)) {
        b <- reps[[r]]
        lo <- max(qstart[a], qstart[b])
        hi <- min(qend[a], qend[b])
        if (hi < lo) next
        if (identical(sig[a], sig[b]) || state_diff(sa, if (is.null(st[[b]])) none else st[[b]], lo, hi) == 0L) {
          hit <- r
          break
        }
      }
      if (!hit) {
        reps <- c(reps, a)
        hit <- length(reps)
      }
      lab[j] <- hit
    }
    ik <- paste(sig[items], qstart[items], qend[items], sep = "\r")
    hap[rows] <- lab[match(paste(sig[rows], qstart[rows], qend[rows], sep = "\r"), ik)]
  }
  hap
}

# "Puma concolor (86 refs; 3 hap)", "Megascolecidae sp. (5 refs; not voting)".
tied_taxon_label <- function(name, refs, hap, vote) {
  n <- paste0(refs, ifelse(refs == 1L, " ref", " refs"))
  h <- ifelse(is.na(hap) | vote %in% "not voting", "", paste0("; ", hap, " hap"))
  v <- ifelse(vote %in% "yes", "", paste0("; ", vote))
  paste0(name, " (", n, h, v, ")")
}
