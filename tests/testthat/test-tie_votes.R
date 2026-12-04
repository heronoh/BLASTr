# One vote per species, open names without genus, the tie key and the
# haplotypes of blast_lca() (hub 2026-12-03-2310, D3a, D3b, D4, D5a), on a
# small taxonomy of cats, dogs and a spider.
felid_db <- function(envir = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = envir)
  dmp <- function(...) paste0(paste(..., sep = "\t|\t"), "\t|")
  nodes <- rbind(
    c(1, 1, "no rank"), c(2759, 1, "superkingdom"), c(33208, 2759, "kingdom"),
    c(7711, 33208, "phylum"), c(40674, 7711, "class"), c(33554, 40674, "order"),
    c(9681, 33554, "family"), c(338152, 9681, "subfamily"), c(338153, 9681, "subfamily"),
    c(146712, 338152, "genus"), c(9696, 146712, "species"), c(1000002, 9696, "subspecies"),
    c(9682, 338152, "genus"), c(9685, 9682, "species"), c(9683, 9682, "species"), c(61379, 9682, "species"),
    c(9688, 338153, "genus"), c(9690, 9688, "species"), c(9694, 9688, "species"), c(9689, 9688, "species"),
    c(9691, 9688, "species"), c(29064, 9688, "species"),
    c(1000003, 9681, "species"),
    c(9608, 33554, "family"), c(9611, 9608, "genus"), c(9612, 9611, "species"), c(1000005, 9611, "species"),
    c(6656, 33208, "phylum"), c(6854, 6656, "class"), c(1000004, 6854, "species")
  )
  names <- c(
    `1` = "root", `2759` = "Eukaryota", `33208` = "Metazoa", `7711` = "Chordata", `40674` = "Mammalia",
    `33554` = "Carnivora", `9681` = "Felidae", `338152` = "Felinae", `338153` = "Pantherinae", `146712` = "Puma",
    `9696` = "Puma concolor", `1000002` = "Puma concolor couguar", `9682` = "Felis", `9685` = "Felis catus",
    `9683` = "Felis silvestris", `61379` = "Felis chaus", `9688` = "Panthera", `9690` = "Panthera onca",
    `9694` = "Panthera tigris", `9689` = "Panthera leo", `9691` = "Panthera pardus", `29064` = "Panthera uncia",
    `1000003` = "Felidae sp. X", `9608` = "Canidae", `9611` = "Canis", `9612` = "Canis lupus",
    `1000005` = "Canis sp. Z", `6656` = "Arthropoda", `6854` = "Arachnida", `1000004` = "Arachnida sp. Y"
  )
  writeLines(apply(nodes, 1L, function(r) dmp(r[1], r[2], r[3])), file.path(dir, "nodes.dmp"))
  writeLines(dmp(names(names), names, "", "scientific name"), file.path(dir, "names.dmp"))
  make_taxonomy_db(file.path(withr::local_tempdir(.local_envir = envir), "tax.sqlite"), taxdump = dir) |>
    suppressMessages()
}
tied_of <- function(seq, staxid, btop = NULL, qstart = 1, qend = NULL) {
  x <- tibble::tibble(
    Sequence = seq, rank = 1L, tie = TRUE, at_best = TRUE, low_qcov = FALSE,
    blast_rank = seq_along(seq), subject = paste0("s", seq_along(seq)), staxid = staxid
  )
  if (!is.null(btop)) {
    x$btop <- btop
    x$`query start` <- qstart
    x$`query end` <- qend
  }
  x
}

testthat::test_that("one vote per species: few references are not hidden by many", {
  db <- felid_db()
  x <- tied_of(rep("A", 88), c(rep("9696", 86), "9690", "9690"))
  res <- blast_lca(x, taxonomy_db = db)
  testthat::expect_equal(res$`LCA name`, "Felidae")
  testthat::expect_equal(res$`LCA support`, 1)
  testthat::expect_equal(res$`N tied`, 88L)
  testthat::expect_equal(res$`N tied taxa`, 2L)
  testthat::expect_equal(res$`Tied taxa`, "Puma concolor (86 refs); Panthera onca (2 refs)")
  # the key: the genera, not the subfamilies (Felinae, Pantherinae)
  testthat::expect_equal(res$`Tie key names`, "Panthera; Puma")
  testthat::expect_equal(res$`Tie key`, cli::hash_md5("9688;146712"))
  # one vote per hit: 86 of 88
  old <- blast_lca(x, taxonomy_db = db, vote = "hit")
  testthat::expect_equal(old$`LCA name`, "Puma concolor")
  testthat::expect_equal(old$`LCA support`, round(86 / 88, 4))
  testthat::expect_equal(old$`Tied taxa`, "Puma concolor (86 refs); Panthera onca (2 refs; outside LCA)")
  testthat::expect_true(is.na(old$`Tie key`))
  # per hit
  th <- attr(res, "tied_hits")
  testthat::expect_equal(nrow(th), 88L)
  testthat::expect_equal(unique(th$Vote), "yes")
  testthat::expect_equal(unique(th$`Tied taxon`), c("Puma concolor", "Panthera onca"))
  testthat::expect_true(all(is.na(th$Haplotype)))
})

testthat::test_that("subspecies vote with their species; a single taxon has no key", {
  db <- felid_db()
  res <- blast_lca(tied_of(c("A", "A", "B"), c("9696", "1000002", "1000002")), taxonomy_db = db)
  testthat::expect_equal(res$`LCA name`, c("Puma concolor", "Puma concolor couguar"))
  testthat::expect_equal(res$`LCA ranked name`, c("Puma concolor", "Puma concolor"))
  testthat::expect_equal(res$`N tied taxa`, c(1L, 1L))
  testthat::expect_equal(res$`Tied taxa`, c("Puma concolor (2 refs)", "Puma concolor (1 ref)"))
  testthat::expect_equal(res$`Tie key`, c(NA_character_, NA_character_))
  testthat::expect_equal(attr(res, "tied_hits")$`Tied taxon taxid`, c("9696", "9696", "9696"))
})

testthat::test_that("open names without genus vote only from another phylum", {
  db <- felid_db()
  x <- tied_of(c("A", "A", "B", "B", "C", "C"), c("9696", "1000003", "9696", "1000004", "9612", "1000005"))
  res <- blast_lca(x, taxonomy_db = db)
  # A: "Felidae sp. X" is of the phylum of Puma concolor: listed, not voting
  testthat::expect_equal(res$`LCA name`[1], "Puma concolor")
  testthat::expect_equal(res$`N tied taxa`[1], 1L)
  testthat::expect_equal(res$`Tied taxa`[1], "Puma concolor (1 ref); Felidae sp. X (1 ref; not voting)")
  testthat::expect_true(is.na(res$`Tie key`[1]))
  # B: "Arachnida sp. Y" is of another phylum: it votes, the ancestor goes above it
  testthat::expect_equal(res$`LCA name`[2], "Metazoa")
  testthat::expect_equal(res$`Tie key names`[2], "Arthropoda; Chordata")
  # C: "Canis sp. Z" is a species of the genus: it votes
  testthat::expect_equal(res$`LCA name`[3], "Canis")
  testthat::expect_equal(res$`Tie key names`[3], "Canis lupus; Canis sp. Z")
  th <- attr(res, "tied_hits")
  testthat::expect_equal(th$Vote, c("yes", "not voting", "yes", "yes", "yes", "yes"))
  # one vote per hit (the rule up to 2026-11): the open name never votes beside a named species
  old <- blast_lca(x, taxonomy_db = db, vote = "hit")
  testthat::expect_equal(old$`LCA name`, c("Puma concolor", "Puma concolor", "Canis"))
  # all vote without named_first
  testthat::expect_equal(blast_lca(x, named_first = FALSE, taxonomy_db = db)$`LCA name`[1], "Felidae")
})

testthat::test_that("voters outside the consensus ancestor are marked and left out of the key", {
  db <- felid_db()
  sp <- c("9696", "9685", "9683", "61379", "9690", "9694", "9689", "9691", "29064", "9612")
  res <- blast_lca(tied_of(rep("A", 11), c(sp, "9696")), taxonomy_db = db)
  testthat::expect_equal(res$`LCA name`, "Felidae")
  testthat::expect_equal(res$`LCA support`, 0.9)
  testthat::expect_equal(res$`N tied taxa`, 10L)
  testthat::expect_equal(res$`Tie key names`, "Felis; Panthera; Puma")
  testthat::expect_match(res$`Tied taxa`, "^Puma concolor \\(2 refs\\); Felis catus \\(1 ref\\); ")
  testthat::expect_match(res$`Tied taxa`, "; Canis lupus \\(1 ref; outside LCA\\)$")
  testthat::expect_equal(attr(res, "tied_hits")$Vote[10], "outside LCA")
  # with 9 voting taxa, the ancestor holds all of them
  testthat::expect_equal(blast_lca(tied_of(rep("A", 9), sp[-1]), taxonomy_db = db)$`LCA name`, "Carnivora")
})

testthat::test_that("haplotypes: references with the same differences; shorter at one end is the same", {
  db <- felid_db()
  x <- tied_of(
    rep("A", 5), c("9696", "9696", "9696", "9696", "9690"),
    btop = c("200", "150", "100AG99", "50AC149", "200"), qstart = c(1, 51, 1, 1, 1), qend = c(200, 200, 200, 200, 200)
  )
  res <- blast_lca(x, taxonomy_db = db)
  testthat::expect_equal(res$`Tied taxa`, "Puma concolor (4 refs; 3 hap); Panthera onca (1 ref; 1 hap)")
  testthat::expect_equal(attr(res, "tied_hits")$Haplotype, c(1L, 1L, 2L, 3L, 1L))
  # the shorter reference without the difference of another one is the variant of the longest
  y <- tied_of(rep("B", 3), c("9696", "9696", "9696"), btop = c("100AG99", "100", "100AG49"), qstart = 1,
               qend = c(200, 100, 150))
  testthat::expect_equal(attr(blast_lca(y, taxonomy_db = db), "tied_hits")$Haplotype, c(1L, 1L, 1L))
  testthat::expect_equal(tie_haplotypes(c("g", "g"), c("10", NA), c(1, 1), c(10, 10)), c(NA_integer_, NA_integer_))
})
