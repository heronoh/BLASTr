# RE-01 (identity of the best hit, in bands) redone with the species-out filter
# compared query by query (hub 2026-11-28-0104 and -0109--BLASTr): on the 1260
# public references of 10_rank_calibration.R (first 50 subjects per query, as
# the table of hub 2026-11-23-2335), hits ranked as BLASTr does (Similarity
# score, tolerance 0.5, uninformative references aside), ancestor of the tied
# hits by blast_lca() (consensus 0.9). Calls at the species, by bands of the
# identity and of the Similarity score of the best informative hit, with the
# species in the database (right / wrong) and out of it (every hit of the
# query's own species removed; any species called is wrong).
# The subject titles (for the uninformative references) come from the BLAST
# database: BLASTR_CORE_NT_DB=<core_nt prefix>; cached in
# results/rank_calibration/titles.tsv.
# Output: results/re01_identity_bands.tsv. Public data only.
# Run from repo root:
#   BLASTR_CORE_NT_DB=<core_nt prefix> Rscript dev/benchmark/R/32_re01_identity_bands.R
suppressMessages(devtools::load_all(".", quiet = TRUE))
suppressPackageStartupMessages(library(dplyr))
dir <- "dev/benchmark/results/rank_calibration"
tax_db <- path.expand("~/.cache/R/BLASTr/taxonomy/taxonomy_2026-11-12.sqlite")
ref <- readRDS(file.path(dir, "references.rds"))
h <- readRDS(file.path(dir, "hits.rds"))
h <- h[h$hsp %in% 1 & h$hit <= 50, ]
tf <- file.path(dir, "titles.tsv")
if (!file.exists(tf)) {
  db <- Sys.getenv("BLASTR_CORE_NT_DB")
  stopifnot(nzchar(db))
  ids <- tempfile()
  writeLines(unique(h$saccver), ids)
  bin <- blast_bin_path("blastdbcmd")
  out <- system2(bin, c("-db", db, "-entry_batch", ids, "-target_only", "-outfmt", shQuote("%a\t%t")), stdout = TRUE)
  writeLines(out, tf)
}
ti <- read.delim(tf, header = FALSE, col.names = c("saccver", "title"), quote = "", colClasses = "character")
ti <- ti[!duplicated(ti$saccver), ]
h$`subject header` <- ti$title[match(h$saccver, ti$saccver)]
h$staxid <- trimws(sub(";.*", "", as.character(h$staxid)))
tax <- suppressWarnings(get_tax(unique(h$staxid), taxonomy_db = tax_db))
h$species <- tax$species[match(h$staxid, tax$taxid)]
q <- match(h$Sequence, ref$query)
h$true_species <- ref$species[q]
h$query <- h$Sequence
h$identity <- h$pident
h$subject <- h$saccver
h$informative <- is.na(uninformative_category(h$saccver, h$`subject header`, uninformative_references()))

call_species <- function(hh) {
  hh <- hh[order(hh$query, hh$hit), ]
  hh$blast_rank <- stats::ave(seq_len(nrow(hh)), hh$query, FUN = seq_along)
  r <- rank_blast_hits(hh, rank_by = "similarity", tolerance = 0.5)
  x <- tibble::tibble(Sequence = r$query, staxid = r$staxid, at_best = r$at_best, informative = r$informative,
                      rank = r$rank, blast_rank = r$blast_rank)
  l <- suppressWarnings(blast_lca(x, taxonomy = tax))
  best <- r[r$rank %in% 1 & r$informative %in% TRUE, ]
  best <- best[!duplicated(best$query), ]
  data.frame(query = l$Sequence, lca_rank = l$`LCA ranked rank`, lca_name = l$`LCA ranked name`,
             best_id = best$identity[match(l$Sequence, best$query)],
             best_sim = similarity_score(best$identity, best$qcovhsp)[match(l$Sequence, best$query)])
}
band <- function(v) cut(v, c(-Inf, 97, 98, 99, Inf), right = FALSE, labels = c("< 97", "97 a 98", "98 a 99", ">= 99"))
inn <- call_species(h)
out <- call_species(h[!((h$species == h$true_species) %in% TRUE), ])
inn$true <- ref$species[match(inn$query, ref$query)]
sp_in <- inn[inn$lca_rank %in% "species", ]
sp_out <- out[out$lca_rank %in% "species", ]
tab <- bind_rows(
  sp_out |> mutate(set = "species out (all wrong)"),
  sp_in |> filter(lca_name == true) |> mutate(set = "species in, right"),
  sp_in |> filter(lca_name != true) |> mutate(set = "species in, wrong")
)
res <- bind_rows(
  tab |> count(set, band = band(best_id)) |> mutate(by = "identity"),
  tab |> count(set, band = band(best_sim)) |> mutate(by = "Similarity score")
) |> tidyr::pivot_wider(names_from = band, values_from = n, values_fill = 0) |>
  mutate(n = rowSums(across(any_of(c("< 97", "97 a 98", "98 a 99", ">= 99")))))
write.table(res, "dev/benchmark/results/re01_identity_bands.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(as.data.frame(res), row.names = FALSE)
