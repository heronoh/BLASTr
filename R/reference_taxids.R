#' NCBI taxids of the references of SILVA and UNITE
#'
#' Gives each reference of SILVA or UNITE an NCBI taxid by the classification
#' curated by the database, so its hits vote in [blast_lca()] like those of
#' the NCBI databases. Used by [make_silva_db()] and [make_unite_db()]; also
#' useful to build these databases another way (give the result to
#' [make_blast_db()] as `taxid_map`).
#'
#' **SILVA.** The SILVA path is curated down to the genus; the last name of
#' the header is the organism of the original record, which SILVA does not
#' curate (sometimes the host or the environment, often "uncultured
#' bacterium"). The taxid is, in this order:
#' * the NCBI species, when the organism is a species of the genus of the
#'   path (`rule` `"species"`);
#' * for chloroplasts and mitochondria, the organism of the record, the owner
#'   of the organelle (`"organelle_species"`, `"organelle_genus"`);
#' * the organism of the record, when it is a species with a formal name
#'   inside the clade of the path and, when the path has a genus, of that
#'   genus in the NCBI (genera renamed in the NCBI); a path without a genus
#'   only counts this way for eukaryotes, whose SILVA path stops above the
#'   genus in animals and plants (`"organism_in_path"`);
#' * otherwise the deepest name of the path that exists in the NCBI
#'   (`"silva_path"`): names that are not taxa ("uncultured", "Incertae
#'   Sedis") are skipped, and genera joined by SILVA ("Escherichia-Shigella")
#'   go to the common ancestor of the parts (`"silva_path_lca"`).
#'
#' So a reference named "uncultured bacterium" whose SILVA path reaches
#' *Pseudomonas* gets the taxid of *Pseudomonas*.
#'
#' **UNITE.** The UNITE classification is curated: the NCBI species when the
#' species has a formal name ("Genus epithet" of the genus of the path;
#' `"species"`), otherwise the deepest level that exists in the NCBI
#' (`"unite_path"`; a level such as `"Eukaryota_kgd_Incertae_sedis"`, an
#' unknown kingdom within Eukaryota, counts as `"Eukaryota"`).
#'
#' In both, the lineage is always the NCBI one (that of the taxid); the names
#' of the path only choose among homonyms: the one with more names of the
#' path in its NCBI lineage, in the same domain. References left without a
#' taxid have `rule` `"unmapped"` (or `"organelle_unmapped"`).
#'
#' @param headers FASTA headers of the database (with or without `">"`), in
#'   the format of the SILVA SSU Ref NR99 FASTA (`"<accession>.<start>.<end>
#'   <path;...;organism>"`) or of the UNITE general FASTA release
#'   (`"<name>|<accession>|<SH>|<type>|k__...;s__..."`).
#' @param db `"SILVA"` or `"UNITE"`.
#' @param silva_taxonomy SILVA: the taxonomy file of the release
#'   (`tax_slv_ssu_<release>.txt`, plain or gzipped, in
#'   `Exports/taxonomy/` of the SILVA site), which gives the rank of each
#'   level of the paths; or a data frame with its columns `path`, `taxid` and
#'   `rank`.
#' @param taxonomy_db NCBI taxonomy database (see [get_tax()]); `NULL` uses
#'   the current one. Use the one of the searches, so the taxids exist there.
#'
#' @returns A tibble with one row per header, in the same order: `subject`
#'   (the id of the header), `ncbi_taxid`, `ncbi_name` and `ncbi_rank` (`NA`
#'   when unmapped), `rule`, `matched_name` (the name the taxid was found by),
#'   `source_name` (SILVA: the organism of the record; UNITE: the species
#'   name) and `domain`.
#'
#' @examples
#' \dontrun{
#' h <- readLines(gzfile("SILVA_144_SSURef_NR99_tax_silva_trunc.fasta.gz"))
#' h <- h[startsWith(h, ">")]
#' tx <- reference_taxids(h, "SILVA", silva_taxonomy = "tax_slv_ssu_144.txt.gz")
#' table(tx$rule)
#' }
#'
#' @family database functions
#' @export
reference_taxids <- function(headers, db = c("SILVA", "UNITE"), silva_taxonomy = NULL, taxonomy_db = NULL) {
  rlang::check_required(headers)
  db <- rlang::arg_match(db)
  headers <- sub("^>", "", as.character(headers))
  ranks <- NULL
  if (db == "SILVA") {
    if (is.null(silva_taxonomy)) {
      cli::cli_abort(c(`x` = "SILVA needs {.arg silva_taxonomy} ({.file tax_slv_ssu_<release>.txt.gz} of the release)."))
    }
    ranks <- if (is.data.frame(silva_taxonomy)) silva_taxonomy else read_silva_taxonomy(silva_taxonomy)
  }
  ix <- ref_tax_index(resolve_taxonomy_db(taxonomy_db))
  on.exit(ix$close(), add = TRUE)
  res <- if (db == "SILVA") silva_ref_taxids(headers, ranks, ix) else unite_ref_taxids(headers, ix)
  k <- ix$node_of(res$ncbi_taxid)
  tibble::tibble(
    subject = res$subject, ncbi_taxid = as.character(res$ncbi_taxid), ncbi_name = ix$sci_name[k],
    ncbi_rank = ix$nodes$rank[k], rule = res$rule, matched_name = res$matched_name, source_name = res$source_name,
    domain = res$domain
  )
}

# The taxonomy file of a SILVA release: path, taxid, rank, remark, release.
read_silva_taxonomy <- function(path) {
  con <- if (grepl("\\.gz$", path)) gzfile(path) else file(path)
  utils::read.delim(con, header = FALSE, quote = "", stringsAsFactors = FALSE, col.names = c("path", "taxid", "rank", "remark", "release"))
}

# NCBI taxonomy (nodes, names, merged of the taxonomy database of get_tax()),
# indexed for the lineages of many taxids.
ref_tax_index <- function(tax_db) {
  con <- DBI::dbConnect(RSQLite::SQLite(), tax_db, flags = RSQLite::SQLITE_RO)
  nodes <- DBI::dbGetQuery(con, "SELECT id, rank, parent FROM nodes")
  sci <- DBI::dbGetQuery(con, "SELECT id, name FROM names WHERE scientific = 1")
  merged <- DBI::dbGetQuery(con, "SELECT old_id, new_id FROM merged")
  pos <- integer(max(nodes$id))
  pos[nodes$id] <- seq_along(nodes$id)
  node_of <- function(id) {
    k <- pos[id]
    k[is.na(k) | k == 0L] <- NA_integer_
    k
  }
  pidx <- node_of(nodes$parent)
  sci_name <- sci$name[match(nodes$id, sci$id)]
  # rows of nodes, from the root to the node
  lineage_idx <- function(i) {
    out <- integer()
    k <- i
    n <- 0L
    while (!is.na(k) && n < 100L) {
      out <- c(k, out)
      if (nodes$id[k] == nodes$parent[k]) break
      k <- pidx[k]
      n <- n + 1L
    }
    out
  }
  cache <- new.env(hash = TRUE, parent = emptyenv())
  lineage_names <- function(id) {
    key <- as.character(id)
    v <- cache[[key]]
    if (is.null(v)) {
      k <- node_of(id)
      v <- if (is.na(k)) NA_character_ else sci_name[lineage_idx(k)]
      cache[[key]] <- v
    }
    v
  }
  # candidates for names (scientific and other names); merged taxids go to the current one
  lookup <- function(nm) {
    nm <- unique(nm[!is.na(nm) & nzchar(nm)])
    if (!length(nm)) return(data.frame(name = character(), id = integer(), scientific = integer()))
    DBI::dbWriteTable(con, "q", data.frame(name = nm), temporary = TRUE, overwrite = TRUE)
    r <- DBI::dbGetQuery(con, "SELECT q.name AS name, n.id AS id, n.scientific AS scientific FROM q JOIN names n ON n.name = q.name")
    r$id <- ifelse(r$id %in% merged$old_id, merged$new_id[match(r$id, merged$old_id)], r$id)
    unique(r)
  }
  # the candidate with more names of the path in its NCBI lineage (the domain must match); ties: scientific name, lower id
  choose <- function(cands, path, domain) {
    if (is.null(cands) || !nrow(cands)) return(NA_integer_)
    sc <- vapply(seq_len(nrow(cands)), function(j) {
      ln <- lineage_names(cands$id[j])
      if (all(is.na(ln))) return(-1L)
      if (!is.na(domain) && !domain %in% ln) return(-1L)
      sum(path %in% ln)
    }, 1L)
    ok <- sc >= 0
    if (!any(ok)) return(NA_integer_)
    o <- order(-sc, -cands$scientific, cands$id)
    as.integer(cands$id[o[ok[o]][1]])
  }
  lca <- function(ids) {
    common <- Reduce(intersect, lapply(node_of(ids), lineage_idx))
    if (!length(common)) NA_integer_ else as.integer(nodes$id[common[length(common)]])
  }
  list(
    nodes = nodes, node_of = node_of, sci_name = sci_name, lineage_idx = lineage_idx, lookup = lookup,
    choose = choose, lca = lca, close = function() DBI::dbDisconnect(con)
  )
}

ref_placeholder <- "^(uncultured|unidentified|unknown|unclassified|metagenome|environmental|Incertae[ -][Ss]edis)|Incertae[ -][Ss]edis"
ref_clean_name <- function(x) sub(" sensu stricto( [0-9]+)?$", "", x)
ref_hyphen <- "^[A-Z][a-z]+(-[A-Z][a-z]+)+$" # genera joined by SILVA ("Escherichia-Shigella")
ref_not_epithet <- c(
  "sp", "spp", "cf", "aff", "nr", "bacterium", "archaeon", "endosymbiont", "symbiont",
  "environmental", "uncultured", "unidentified", "clone", "isolate", "x"
)

# Taxid of each path (+ species): the species, when formal; else the deepest
# name of the path that exists in the NCBI (skipping names that are not taxa;
# genera joined by SILVA = the common ancestor of the parts).
ref_map_paths <- function(ix, path, species, is_species, domain) {
  pn <- unlist(path)
  all_names <- unique(c(
    species[is_species], ref_clean_name(pn),
    unlist(strsplit(grep(ref_hyphen, pn, value = TRUE), "-", fixed = TRUE))
  ))
  cand <- ix$lookup(all_names)
  by_name <- split(cand, cand$name)
  one <- function(i) {
    p <- path[[i]]
    dom <- domain[i]
    if (is_species[i]) {
      id <- ix$choose(by_name[[species[i]]], p, dom)
      if (!is.na(id)) return(list(id, "species", species[i]))
    }
    for (nm in rev(p)) {
      if (grepl(ref_placeholder, nm) || nm %in% c("Chloroplast", "Mitochondria")) next
      id <- ix$choose(by_name[[ref_clean_name(nm)]], p, dom)
      if (!is.na(id)) return(list(id, "path", nm))
      if (grepl(ref_hyphen, nm)) {
        ids <- vapply(strsplit(nm, "-", fixed = TRUE)[[1]], function(q) ix$choose(by_name[[q]], p, dom), 1L)
        if (sum(!is.na(ids)) >= 2) return(list(ix$lca(ids[!is.na(ids)]), "path_lca", nm))
      }
    }
    list(NA_integer_, "unmapped", NA_character_)
  }
  km <- lapply(seq_along(path), one)
  data.frame(
    taxid = vapply(km, `[[`, 1L, 1L), rule = vapply(km, `[[`, "", 2L),
    name = vapply(km, function(x) as.character(x[[3]]), ""), stringsAsFactors = FALSE
  )
}

# SILVA header "<accession>.<start>.<end> <path;...;genus;organism of the
# record>"; the rank of each level comes from the taxonomy file of the
# release. The organism of the record is not curated by SILVA: it only counts
# as the species when it starts with the genus of the path.
silva_parse <- function(headers, ranks) {
  sp <- regexpr(" ", headers, fixed = TRUE)
  if (any(sp < 0)) cli::cli_abort(c(`x` = "SILVA header without a classification: {.val {headers[sp < 0][1]}}."))
  id <- substring(headers, 1, sp - 1)
  full <- substring(headers, sp + 1)
  last <- regexpr(";[^;]*$", full)
  path <- substring(full, 1, last)
  organism <- substring(full, last + 1)
  up <- unique(path)
  rank_of <- stats::setNames(ranks$rank, ranks$path)
  taxid_of <- stats::setNames(as.character(ranks$taxid), ranks$path)
  empty <- function(x) is.na(x) | x == "" | grepl("^Incertae Sedis$|--other$", x)
  rows <- lapply(up, function(p) {
    lv <- strsplit(p, ";", fixed = TRUE)[[1]]
    pre <- vapply(seq_along(lv), function(i) paste0(paste(lv[seq_len(i)], collapse = ";"), ";"), "")
    rk <- unname(rank_of[pre])
    named <- lv[!empty(lv)]
    c(
      domain = if (any(rk %in% "domain" & !empty(lv))) lv[rk %in% "domain" & !empty(lv)][1] else NA,
      genus = {
        g <- lv[rk %in% "genus" & !empty(lv)]
        if (length(g)) g[length(g)] else NA
      },
      lineage = paste(named, collapse = "; "), deepest = if (length(named)) named[length(named)] else NA,
      path_taxid = unname(taxid_of[p])
    )
  })
  pt <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  m <- match(path, up)
  genus <- pt$genus[m]
  genus_ok <- !is.na(genus) & startsWith(organism, paste0(genus, " "))
  epithet <- sub(" .*", "", ifelse(genus_ok, substring(organism, nchar(genus) + 2), ""))
  unc <- "ncultur|nvironmental|metagenome|unidentified|unclassified"
  status <- ifelse(
    genus_ok,
    ifelse(grepl("^([a-z][a-z-]+)$", epithet) & !epithet %in% c("sp", "spp", "cf", "aff"), "species", "sp"),
    ifelse(!is.na(genus) & organism == genus, "sp", ifelse(grepl(unc, organism), "uncultured", "other_organism"))
  )
  species <- ifelse(status == "species", paste(genus, epithet), ifelse(status == "sp", paste(genus, "sp."), paste(pt$deepest[m], "sp.")))
  lineage <- ifelse(status == "species", paste(pt$lineage[m], species, sep = "; "), pt$lineage[m])
  data.frame(
    subject = id, organism = organism, key = paste0(pt$path_taxid[m], "|", species), status = status,
    species = species, lineage = lineage, domain = pt$domain[m], genus = genus, stringsAsFactors = FALSE
  )
}

silva_ref_taxids <- function(headers, ranks, ix) {
  s <- silva_parse(headers, ranks)
  k <- s[!duplicated(s$key), ]
  path <- strsplit(k$lineage, "; ", fixed = TRUE)
  km <- ref_map_paths(ix, path, k$species, k$status %in% "species", k$domain)
  m <- match(s$key, k$key)
  res <- data.frame(
    subject = s$subject, source_name = s$organism, ncbi_taxid = km$taxid[m], rule = km$rule[m],
    matched_name = km$name[m], domain = k$domain[m], stringsAsFactors = FALSE
  )
  res$rule[res$rule == "path"] <- "silva_path"
  res$rule[res$rule == "path_lca"] <- "silva_path_lca"
  spath <- path[m]
  # chloroplast and mitochondria: the organism of the record is the owner of the organelle
  org <- vapply(spath, function(p) any(p %in% c("Chloroplast", "Mitochondria")), TRUE)
  if (any(org)) {
    sp <- sub("^(\\S+ \\S+).*", "\\1", res$source_name[org])
    gn <- sub(" .*", "", res$source_name[org])
    oc <- ix$lookup(c(sp, gn))
    ob <- split(oc, oc$name)
    u <- unique(c(sp, gn))
    uid <- vapply(u, function(n) ix$choose(ob[[n]], character(), "Eukaryota"), 1L)
    id_sp <- uid[match(sp, u)]
    id_gn <- uid[match(gn, u)]
    bad <- grepl(ref_placeholder, res$source_name[org])
    i <- which(org)
    res$ncbi_taxid[i] <- ifelse(bad, NA, ifelse(!is.na(id_sp), id_sp, id_gn))
    res$rule[i] <- ifelse(bad | (is.na(id_sp) & is.na(id_gn)), "organelle_unmapped", ifelse(!is.na(id_sp), "organelle_species", "organelle_genus"))
    res$matched_name[i] <- ifelse(!is.na(id_sp), sp, ifelse(!is.na(id_gn), gn, NA))
  }
  # the organism of the record inside the clade of the path: a species with a
  # formal name, inside the clade the path reached and, when the path has a
  # genus, of that genus in the NCBI (renamed genera); a path without a genus
  # only for eukaryotes (the SILVA path stops above the genus in animals and
  # plants). The host or the environment are left out.
  bi <- regmatches(res$source_name, regexec("^([A-Z][a-z]+) ([a-z][a-z-]+)", res$source_name))
  gen <- vapply(bi, function(x) if (length(x) == 3) x[2] else NA_character_, "")
  epi <- vapply(bi, function(x) if (length(x) == 3) x[3] else NA_character_, "")
  sg <- k$genus[m]
  cand <- res$rule %in% c("silva_path", "silva_path_lca") & !is.na(gen) & !epi %in% ref_not_epithet &
    !grepl(ref_placeholder, res$source_name) & !is.na(res$ncbi_taxid) & (!is.na(sg) | k$domain[m] %in% "Eukaryota")
  binom <- paste(gen, epi)
  c2 <- ix$lookup(unique(binom[cand]))
  b2 <- split(c2, c2$name)
  pairs <- unique(data.frame(b = binom[cand], clade = res$ncbi_taxid[cand], sg = sg[cand], stringsAsFactors = FALSE))
  pairs$id <- vapply(seq_len(nrow(pairs)), function(j) {
    cc <- b2[[pairs$b[j]]]
    if (is.null(cc)) return(NA_integer_)
    want <- if (is.na(pairs$sg[j])) NULL else unique(c(ref_clean_name(pairs$sg[j]), strsplit(pairs$sg[j], "-", fixed = TRUE)[[1]]))
    ok <- vapply(cc$id, function(id) {
      kk <- ix$node_of(id)
      if (is.na(kk)) return(FALSE)
      li <- ix$lineage_idx(kk)
      g <- ix$sci_name[li][ix$nodes$rank[li] == "genus"]
      pairs$clade[j] %in% ix$nodes$id[li] && length(g) > 0 && (is.null(want) || any(g %in% want))
    }, TRUE)
    if (!any(ok)) return(NA_integer_)
    cc <- cc[ok, ]
    as.integer(cc$id[order(-cc$scientific, cc$id)][1])
  }, 1L)
  pk <- match(paste(binom, res$ncbi_taxid, sg), paste(pairs$b, pairs$clade, pairs$sg))
  hit <- cand & !is.na(pk) & !is.na(pairs$id[pk])
  res$ncbi_taxid[hit] <- pairs$id[pk[hit]]
  res$rule[hit] <- "organism_in_path"
  res$matched_name[hit] <- binom[hit]
  res
}

# UNITE header "Name|accession|SH|type|k__X;p__X;c__X;o__X;f__X;g__X;s__X"
# (classification curated by UNITE): the species, when formal ("Genus
# epithet" of the genus of the path); else the deepest level in the NCBI.
unite_ref_taxids <- function(headers, ix) {
  f <- strsplit(headers, "|", fixed = TRUE)
  if (any(lengths(f) < 5)) cli::cli_abort(c(`x` = "UNITE header not in the format of the general FASTA release (5 fields separated by {.val |})."))
  acc <- vapply(f, `[`, "", 2L)
  cls <- vapply(f, function(v) v[length(v)], "")
  lv <- strsplit(cls, ";", fixed = TRUE)
  if (any(lengths(lv) != 7)) cli::cli_abort(c(`x` = "UNITE classification without the 7 levels {.val k__}...{.val s__}."))
  clean <- function(x) {
    x <- sub("^[kpcofgs]__", "", x)
    x <- sub("_(kgd|phy|cls|ord|fam|gen)_Incertae_sedis$", "", x) # "X_kgd_Incertae_sedis": unknown kingdom within X
    x[grepl("Incertae_sedis$", x) | x %in% c("", "unidentified")] <- NA
    gsub("_", " ", x)
  }
  uc <- unique(cls)
  rows <- lapply(strsplit(uc, ";", fixed = TRUE), function(v) {
    v <- clean(v)
    g <- v[6]
    s <- v[7]
    ep <- if (!is.na(g) && !is.na(s) && startsWith(s, paste0(g, " "))) sub(" .*", "", substring(s, nchar(g) + 2)) else NA
    formal <- !is.na(ep) && grepl("^[a-z][a-z-]+$", ep) && !ep %in% ref_not_epithet
    named <- v[1:6][!is.na(v[1:6])]
    list(
      path = if (formal) c(named, paste(g, ep)) else named, species = if (formal) paste(g, ep) else NA_character_,
      formal = formal, name = if (!is.na(s)) s else if (length(named)) paste(named[length(named)], "sp.") else NA_character_
    )
  })
  km <- ref_map_paths(
    ix, lapply(rows, `[[`, "path"), vapply(rows, `[[`, "", "species"),
    vapply(rows, `[[`, TRUE, "formal"), rep("Eukaryota", length(rows))
  )
  m <- match(cls, uc)
  data.frame(
    subject = acc, source_name = vapply(rows, `[[`, "", "name")[m], ncbi_taxid = km$taxid[m],
    rule = ifelse(km$rule[m] == "path", "unite_path", ifelse(km$rule[m] == "path_lca", "unite_path_lca", km$rule[m])),
    matched_name = km$name[m], domain = "Eukaryota", stringsAsFactors = FALSE
  )
}
